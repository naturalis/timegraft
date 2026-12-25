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
import os
import resource
import signal
import sys
import time
from pathlib import Path

import duckdb
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bold_sql import columns, present, quote  # noqa: E402
from timegraft.build import genus_tree  # noqa: E402


def merge(a, b):
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


CFG = merge(yaml.safe_load(open(ROOT / "config/config.yaml")), yaml.safe_load(open(ROOT / "data/compute/node.yaml")))
MARKER = CFG["markers"]["coi"]


def records(con, package, genus, cols, limit=None):
    """One record per BIN of the genus (the longest sequence), BOLD's missing values excluded as in
    ``genus_sizes.py``, so the units built are the units counted."""
    where = [f"{quote(cols['genus'])} = ?", present(cols["bin"]), present(cols["seq"])]
    if cols.get("marker"):
        where.append(f"{quote(cols['marker'])} = 'COI-5P'")
    q = (f"SELECT {quote(cols['bin'])}, {quote(cols['seq'])} FROM read_parquet('{package}') "
         f"WHERE {' AND '.join(where)}")
    best = {}
    for b, s in con.execute(q, [genus]).fetchall():
        b, s = b.strip(), s.replace("-", "").strip().upper()
        if len(s) > len(best.get(b, "")):
            best[b] = s
    items = sorted(best.items())
    return items[:limit] if limit else items


def build(items, ingroup, queue):
    """Align and build once, as the pipeline does; its own process group, so a timeout stops MAFFT and IQ-TREE too."""
    os.setsid()
    _, _, _, built = genus_tree("G", items, MARKER, ingroup)
    queue.put({"align_seconds": round(float(built.get("align_seconds") or 0), 1),
               "tree_seconds": round(float(built["seconds"]), 1),
               "route": built.get("route", built["method"]),
               "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
                                    + resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024)})


def stop(proc):
    """Stop a build and everything it started (its process group), then reap it."""
    for sig, wait in ((signal.SIGTERM, 30), (signal.SIGKILL, 10)):
        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            break
        proc.join(wait)
        if not proc.is_alive():
            break
    proc.join()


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
    cols = columns(con, a.package)
    runs = []
    for genus, n in dict.fromkeys(targets):
        ingroup = records(con, a.package, genus, cols)
        g, f, b = quote(cols["genus"]), quote(cols["family"]), quote(cols["bin"])
        fam = con.execute(f"SELECT ANY_VALUE({f}) FROM read_parquet('{a.package}') WHERE {g} = ? AND {present(cols['family'])}",
                          [genus]).fetchone()[0]
        other = con.execute(f"SELECT {g}, COUNT(DISTINCT {b}) FROM read_parquet('{a.package}') "
                            f"WHERE {f} = ? AND {g} <> ? AND {present(cols['genus'])} AND {present(cols['bin'])} "
                            f"GROUP BY 1 ORDER BY 2 DESC LIMIT 1", [fam, genus]).fetchone() if fam else None
        seen = {u for u, _ in ingroup}  # a BIN shared across genera stays in the ingroup only
        outgroup = [r for r in records(con, a.package, other[0], cols) if r[0] not in seen][:10] if other else []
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
            stop(proc)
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
