"""Time the genus step on the largest genera of BOLD, beyond the sizes the Iberian run has (#150).

    PYTHONPATH=src python data/compute/large_genera.py BOLD_Public.<date>.parquet genus_sizes.tsv OUT.tsv \
        [--sizes 500,1000,2000,5000] [--max] [--timeout 86400]

For each target size, the genus of ``genus_sizes.tsv`` (from ``genus_sizes.py``) closest to it, and with
``--max`` the largest genus of all, is read from the package: one record per BIN (the longest sequence of the
marker), ten BINs of another genus of its family as a stand-in outgroup. Its sequences are aligned and its tree
built as the COI defaults do (``align: codon``, ``trim: 0.5``, ``tree: auto``: above the ML size limit, K2P and
BioNJ), timed apart, with peak memory. The genera are built side by side, one process each; a build that runs past ``--timeout``
seconds is stopped and recorded as such, a lower bound on its cost. Writes ``genus``, ``n_units``, ``align_seconds``, ``tree_seconds``, ``route``, ``peak_rss_mb``, ``status``.
"""
import argparse
import csv
import multiprocessing as mp
import resource
import sys
import time
from pathlib import Path

import duckdb
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from timegraft.build import align_genus, genus_tree  # noqa: E402


def merge(a, b):
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


CFG = merge(yaml.safe_load(open(ROOT / "config/config.yaml")), yaml.safe_load(open(ROOT / "data/compute/node.yaml")))
MARKER = CFG["markers"]["coi"]


def records(con, package, genus, cols, limit=None):
    marker = f"AND \"{cols['marker']}\" = 'COI-5P'" if cols.get("marker") else ""
    q = (f'SELECT "{cols["bin"]}", "{cols["seq"]}" FROM read_parquet(\'{package}\') '
         f'WHERE "{cols["genus"]}" = ? AND "{cols["bin"]}" IS NOT NULL AND "{cols["seq"]}" IS NOT NULL {marker}')
    best = {}
    for b, s in con.execute(q, [genus]).fetchall():
        s = s.replace("-", "").upper()
        if len(s) > len(best.get(b, "")):
            best[b] = s
    items = sorted(best.items())
    return items[:limit] if limit else items


def build(items, ingroup, queue):
    start = time.perf_counter()
    prepared, how = align_genus(items, MARKER)
    align_s = time.perf_counter() - start
    _, _, _, built = genus_tree("G", items, MARKER, ingroup)
    queue.put({"align_seconds": round(align_s, 1), "tree_seconds": round(float(built["seconds"]), 1),
               "route": built.get("route", built["method"]),
               "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
                                    + resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024)})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("package")
    ap.add_argument("sizes_table")
    ap.add_argument("out")
    ap.add_argument("--sizes", default="500,1000,2000,5000")
    ap.add_argument("--max", action="store_true")
    ap.add_argument("--timeout", type=int, default=86400)
    a = ap.parse_args()
    table = [(r["genus"], int(r["n_units"])) for r in csv.DictReader(open(a.sizes_table), delimiter="\t")]
    targets = [min(table, key=lambda g: abs(g[1] - int(s))) for s in a.sizes.split(",")]
    if a.max:
        targets.append(max(table, key=lambda g: g[1]))
    con = duckdb.connect()
    names = {c.lower(): c for c in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{a.package}')").fetchdf()["column_name"]}
    cols = {"bin": names.get("bin_uri") or names.get("bin"), "seq": names.get("nuc") or names.get("nucleotides"),
            "genus": names["genus"], "family": names.get("family"), "marker": names.get("marker_code") or names.get("markercode")}
    runs = []
    for genus, n in dict.fromkeys(targets):
        ingroup = records(con, a.package, genus, cols)
        fam = con.execute(f'SELECT ANY_VALUE("{cols["family"]}") FROM read_parquet(\'{a.package}\') WHERE "{cols["genus"]}" = ?',
                          [genus]).fetchone()[0]
        other = con.execute(f'SELECT "{cols["genus"]}", COUNT(DISTINCT "{cols["bin"]}") c FROM read_parquet(\'{a.package}\') '
                            f'WHERE "{cols["family"]}" = ? AND "{cols["genus"]}" <> ? GROUP BY 1 ORDER BY 2 DESC LIMIT 1',
                            [fam, genus]).fetchone()
        outgroup = records(con, a.package, other[0], cols, 10) if other else []
        queue = mp.Queue()
        proc = mp.Process(target=build, args=(ingroup + outgroup, {b for b, _ in ingroup}, queue))
        runs.append(({"genus": genus, "n_units": len(ingroup), "n_sequences": len(ingroup) + len(outgroup)}, proc, queue))
    # the genera are built side by side (one core each, as in the pipeline), each with the same time limit
    start = time.time()
    for _, proc, _ in runs:
        proc.start()
    rows = []
    for row, proc, queue in runs:
        proc.join(max(1, a.timeout - (time.time() - start)))
        if proc.is_alive():
            proc.terminate()
            row.update(status=f"stopped after {a.timeout} s")
        else:
            row.update(queue.get() if not queue.empty() else {}, status="done" if proc.exitcode == 0 else f"failed ({proc.exitcode})")
        row["wall_seconds"] = round(time.time() - start, 1)
        rows.append(row)
        print(row, flush=True)
    cols_out = ["genus", "n_units", "n_sequences", "align_seconds", "tree_seconds", "route", "peak_rss_mb", "wall_seconds", "status"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols_out, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
