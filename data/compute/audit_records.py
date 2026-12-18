"""Audit of the COI records before the changes of #210 (step 0): what a barcode-length floor, a cap per BIN
that keeps the longest records, an orientation check, the longest representative and an overlap check would
change, measured on runs that were made with the code as it is.

    PYTHONPATH=src python data/compute/audit_records.py OUT_DIR \\
        --run slice resources/slice/records.tsv results/slice \\
        --run iberia resources/iberia/records.tsv results/compute \\
        [--package BOLD_Public.<date>.parquet] [--genera data/compute/results/slice/genera.txt] \\
        [--align-min-units 90] [--cores 96]

Each ``--run NAME RECORDS RESULTS`` names the record table a run read and its output directory, whose
``units/filtered.tsv``, ``units/rejected.tsv``, ``units/representatives.tsv`` and
``units/screened_representatives.tsv`` are read. Lengths are counted in unambiguous bases (A, C, G, T).

Writes to OUT_DIR:

- ``lengths.tsv``: records per run by unambiguous length, in bins of 50 bases.
- ``floors.tsv``: per run and length floor, the records below it and the BINs left without any record at or
  above it; and the records longer than ``WHOLE_GENE`` (whole-gene records rather than barcodes).
- ``orientation.tsv``: per run, the records rejected as ``stop_codon`` and how many of them have an open frame
  once reverse-complemented (under the record's genetic code).
- ``representatives.tsv``: per run, how often the k-mer medoid (#112) and the longest unambiguous record (by
  length capped at ``CAP``, then fewest ambiguous bases, then record id) differ, and by how much in length;
  ``representative_changes.tsv`` lists the BINs where they differ.
- ``cap.tsv`` (with ``--package``): per marker-compliant BIN of the package (and of the genera of ``--genera``),
  whether it holds a record at or above the floor, and whether its first ``--max-per-unit`` records by record
  id do, as ``timegraft.bcdm`` cuts them now.
- ``alignment.tsv`` and ``no_overlap.tsv``: the genera of each run with at least ``--align-min-units`` units
  aligned again as the genus step aligns them (``build.align_genus``, ingroup only: the outgroups are left
  out), with the alignment length, the smallest pairwise overlap, the pairs without a site in common and the
  units whose median overlap with the others is below each threshold; and those units, with their length and
  where they sit in the alignment.
- ``summary.md``: the figures above in short.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import statistics
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from timegraft import geneticcode  # noqa: E402

FLOORS = (300, 400, 450, 500, 550, 600)
FLOOR = 500          # BOLD's barcode standard
CAP = 700            # length within the barcode: a 658 bp barcode and a whole-gene record count as equal
WHOLE_GENE = 1000
OVERLAPS = (100, 200, 300, 400)
COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def read_tsv(path: str | Path) -> list[dict]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def clean(seq: str) -> str:
    return seq.strip().upper().replace("U", "T").replace("-", "").replace(".", "")


def unambiguous(seq: str) -> int:
    return sum(seq.count(b) for b in "ACGT")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def longest(records: list[dict]) -> dict:
    """The longest unambiguous record: length capped at CAP, then fewest ambiguous bases, then record id."""
    def key(r):
        seq = clean(r["sequence"])
        n = unambiguous(seq)
        return (-min(n, CAP), len(seq) - n, r["record_id"])
    return min(records, key=key)


def pct(values, q):
    return float(np.percentile(values, q)) if len(values) else float("nan")


# ---- lengths, floors, orientation, representatives -------------------------------------------------------

def lengths(name: str, records: list[dict]) -> tuple[list[dict], list[dict], dict]:
    n_of = [unambiguous(clean(r["sequence"])) for r in records]
    hist = Counter(n // 50 * 50 for n in n_of)
    rows = [{"run": name, "from": b, "to": b + 49, "records": hist[b]} for b in sorted(hist)]
    best = defaultdict(int)
    for r, n in zip(records, n_of):
        if r["unit_id"]:
            best[r["unit_id"]] = max(best[r["unit_id"]], n)
    floors = []
    for f in FLOORS:
        below = sum(n < f for n in n_of)
        lost = sum(b < f for b in best.values())
        floors.append({"run": name, "floor": f, "records": len(n_of), "records_below": below,
                       "share_below": f"{below / max(len(n_of), 1):.4f}", "units": len(best),
                       "units_without_record": lost, "share_units_lost": f"{lost / max(len(best), 1):.4f}"})
    extra = {"whole_gene": sum(n > WHOLE_GENE for n in n_of), "median": statistics.median(n_of) if n_of else 0}
    return rows, floors, extra


def orientation(name: str, records: list[dict], rejected: list[dict]) -> dict:
    seq_of = {r["record_id"]: clean(r["sequence"]) for r in records}
    stops = [r for r in rejected if r.get("reason") == "stop_codon"]
    flipped, examples = 0, []
    for r in stops:
        seq = seq_of.get(r["record_id"])
        code = int(r.get("genetic_code") or 5)
        if seq and geneticcode.has_open_frame(revcomp(seq), code):
            flipped += 1
            if len(examples) < 20:
                examples.append(r["record_id"])
    return {"run": name, "rejected": len(rejected), "stop_codon": len(stops), "open_frame_reverse": flipped,
            "share": f"{flipped / max(len(stops), 1):.4f}", "examples": ";".join(examples)}


def representatives(name: str, filtered: list[dict], reps: list[dict], max_records: int = 50):
    by_unit = defaultdict(list)
    for r in filtered:
        if r["unit_id"]:
            by_unit[r["unit_id"]].append(r)
    changes, diffs, short_medoid = [], [], 0
    for rep in reps:
        group = sorted(by_unit.get(rep["unit_id"], []), key=lambda r: r["record_id"])
        pool = [r for r in group if r["genus"] == rep["genus"]][:max_records]
        if not pool:
            continue
        chosen = longest(pool)
        n_med = unambiguous(clean(rep["sequence"]))
        n_long = unambiguous(clean(chosen["sequence"]))
        short_medoid += n_med < FLOOR <= n_long
        if chosen["record_id"] != rep["record_id"]:
            diffs.append(min(n_long, CAP) - min(n_med, CAP))
            changes.append({"run": name, "unit_id": rep["unit_id"], "genus": rep["genus"], "records": len(pool),
                            "medoid": rep["record_id"], "medoid_length": n_med,
                            "longest": chosen["record_id"], "longest_length": n_long})
    summary = {"run": name, "units": len(reps), "differ": len(changes),
               "share": f"{len(changes) / max(len(reps), 1):.4f}",
               "gain_median": pct(diffs, 50), "gain_p90": pct(diffs, 90), "gain_max": max(diffs, default=0),
               "medoid_below_floor_longest_not": short_medoid}
    return summary, changes


# ---- the cap per BIN, on the package ----------------------------------------------------------------------

def cap(package: str, max_per_unit: int, genera: set[str] | None, marker: str = "COI-5P") -> list[dict]:
    import duckdb
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from bold_sql import present, quote

    con = duckdb.connect()
    names = {r[0].lower(): r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{package}')").fetchall()}
    rec, bin_, seq = names["processid"], names.get("bin_uri") or names["bin"], names.get("nuc") or names["nucleotides"]
    mark, genus = names.get("marker_code") or names.get("markercode"), names["genus"]
    where = [present(bin_), present(seq)] + ([f"{quote(mark)} = '{marker}'"] if mark else [])
    n = f"length(regexp_replace(upper({quote(seq)}), '[^ACGT]', '', 'g'))"
    con.execute(f"""CREATE TEMP TABLE r AS SELECT {quote(bin_)} AS unit, {quote(rec)} AS record, {quote(genus)} AS genus,
        {n} AS n, row_number() OVER (PARTITION BY {quote(bin_)} ORDER BY {quote(rec)}) AS rank
        FROM read_parquet('{package}') WHERE {' AND '.join(where)}""")
    if genera:
        con.execute("CREATE TEMP TABLE g (genus VARCHAR)")
        con.executemany("INSERT INTO g VALUES (?)", [(x,) for x in sorted(genera)])
    out = []
    for scope in ("package",) + (("genera",) if genera else ()):
        filt = "WHERE unit IN (SELECT DISTINCT unit FROM r WHERE genus IN (SELECT genus FROM g))" if scope == "genera" else ""
        for f in FLOORS:
            units, any_ok, first_ok, missed = con.execute(f"""
                SELECT count(*), sum(any_ok), sum(first_ok), sum(any_ok AND NOT first_ok) FROM (
                  SELECT unit, bool_or(n >= {f}) AS any_ok, bool_or(n >= {f} AND rank <= {int(max_per_unit)}) AS first_ok
                  FROM r {filt} GROUP BY unit)""").fetchone()
            out.append({"scope": scope, "floor": f, "max_per_unit": max_per_unit, "units": units,
                        "units_with_record_at_floor": int(any_ok or 0), "kept_by_record_id": int(first_ok or 0),
                        "lost_by_record_id": int(missed or 0)})
    return out


# ---- overlap in the genus alignments ------------------------------------------------------------------------

def _align_one(args):
    genus, items, codes, marker_cfg = args
    from timegraft import build
    try:
        aligned, how = build.align_genus(items, marker_cfg, codes)
    except Exception as err:  # a genus that fails to align is reported, not fatal
        return genus, None, f"{type(err).__name__}: {err}"
    return genus, aligned, how


def overlap(aligned: list[tuple[str, str]]) -> dict:
    """Pairwise sites where both sequences have a nucleotide, and each unit's median over the others."""
    names = [n for n, _ in aligned]
    m = np.array([[c in "ACGT" for c in s] for _, s in aligned], dtype=np.int32)
    shared = m @ m.T
    n = len(names)
    off = ~np.eye(n, dtype=bool)
    pairs = shared[np.triu_indices(n, 1)]
    med = np.array([np.median(shared[i][off[i]]) for i in range(n)]) if n > 1 else np.zeros(n)
    disjoint = {names[i] for i, j in zip(*np.nonzero(np.triu(shared == 0, 1)))} | \
               {names[j] for i, j in zip(*np.nonzero(np.triu(shared == 0, 1)))}
    spans = {}
    for (name, s), row in zip(aligned, m):
        idx = np.flatnonzero(row)
        spans[name] = (int(idx[0]) if idx.size else -1, int(idx[-1]) if idx.size else -1, int(row.sum()))
    return {"names": names, "columns": len(aligned[0][1]) if aligned else 0,
            "min_pair": int(pairs.min()) if pairs.size else 0, "disjoint_pairs": int((pairs == 0).sum()),
            "median": dict(zip(names, med.tolist())), "disjoint": disjoint, "spans": spans}


def alignments(name: str, results: Path, filtered: list[dict], min_units: int, cores: int, marker_cfg: dict):
    reps = read_tsv(results / "units" / "screened_representatives.tsv")
    code_of = {r["record_id"]: r.get("genetic_code") for r in filtered}
    by_genus = defaultdict(list)
    for r in reps:
        by_genus[r["genus"]].append(r)
    jobs = []
    for genus, units in sorted(by_genus.items()):
        if len(units) < min_units:
            continue
        items = [(u["unit_id"], clean(u["sequence"])) for u in units]
        codes = {u["unit_id"]: code_of.get(u["record_id"]) for u in units}
        jobs.append((genus, items, codes, marker_cfg))
    rows, flagged = [], []
    with ProcessPoolExecutor(max_workers=cores) as pool:
        for genus, aligned, how in pool.map(_align_one, jobs, chunksize=1):
            if aligned is None:
                rows.append({"run": name, "genus": genus, "align": how})
                continue
            o = overlap(aligned)
            row = {"run": name, "genus": genus, "units": len(aligned), "align": how, "columns": o["columns"],
                   "min_pair_overlap": o["min_pair"], "disjoint_pairs": o["disjoint_pairs"]}
            for t in OVERLAPS:
                row[f"median_below_{t}"] = sum(v < t for v in o["median"].values())
            rows.append(row)
            for unit in o["names"]:
                if unit in o["disjoint"] or o["median"][unit] < max(OVERLAPS):
                    start, end, sites = o["spans"][unit]
                    flagged.append({"run": name, "genus": genus, "unit_id": unit, "sites": sites, "start": start,
                                    "end": end, "columns": o["columns"], "median_overlap": o["median"][unit],
                                    "in_disjoint_pair": "yes" if unit in o["disjoint"] else "no"})
    return rows, flagged


# ---- main ---------------------------------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=Path)
    ap.add_argument("--run", nargs=3, action="append", metavar=("NAME", "RECORDS", "RESULTS"), default=[])
    ap.add_argument("--package")
    ap.add_argument("--genera", type=Path, help="one genus per line: the cap is also counted for these alone")
    ap.add_argument("--max-per-unit", type=int, default=10)
    ap.add_argument("--align-min-units", type=int, default=90)
    ap.add_argument("--cores", type=int, default=1)
    ap.add_argument("--config", type=Path, default=ROOT / "config" / "config.yaml")
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    import yaml
    marker_cfg = yaml.safe_load(open(a.config))["markers"]["coi"]

    hist, floors, orient, reps, changes, aligns, flagged, notes = [], [], [], [], [], [], [], {}
    for name, records_path, results in a.run:
        results = Path(results)
        records = read_tsv(records_path)
        print(f"{name}: {len(records):,} records", flush=True)
        h, f, extra = lengths(name, records)
        hist += h
        floors += f
        notes[name] = extra
        orient.append(orientation(name, records, read_tsv(results / "units" / "rejected.tsv")))
        filtered = read_tsv(results / "units" / "filtered.tsv")
        s, c = representatives(name, filtered, read_tsv(results / "units" / "representatives.tsv"))
        reps.append(s)
        changes += c
        print(f"{name}: aligning genera of {a.align_min_units} units or more", flush=True)
        r, fl = alignments(name, results, filtered, a.align_min_units, a.cores, marker_cfg)
        aligns += r
        flagged += fl
    write_tsv(a.out / "lengths.tsv", hist, ["run", "from", "to", "records"])
    write_tsv(a.out / "floors.tsv", floors, list(floors[0]) if floors else ["run"])
    write_tsv(a.out / "orientation.tsv", orient, ["run", "rejected", "stop_codon", "open_frame_reverse", "share", "examples"])
    write_tsv(a.out / "representatives.tsv", reps, list(reps[0]) if reps else ["run"])
    write_tsv(a.out / "representative_changes.tsv", changes,
              ["run", "unit_id", "genus", "records", "medoid", "medoid_length", "longest", "longest_length"])
    acols = ["run", "genus", "units", "align", "columns", "min_pair_overlap", "disjoint_pairs"] + \
            [f"median_below_{t}" for t in OVERLAPS]
    write_tsv(a.out / "alignment.tsv", aligns, acols)
    write_tsv(a.out / "no_overlap.tsv", flagged,
              ["run", "genus", "unit_id", "sites", "start", "end", "columns", "median_overlap", "in_disjoint_pair"])
    caps = []
    if a.package:
        genera = {line.strip() for line in open(a.genera) if line.strip()} if a.genera else None
        print("the cap per BIN, on the package", flush=True)
        caps = cap(a.package, a.max_per_unit, genera)
        write_tsv(a.out / "cap.tsv", caps, list(caps[0]))

    md = ["# Audit of the COI records (#210, step 0)", ""]
    for f in (r for r in floors if r["floor"] == FLOOR):
        n = notes[f["run"]]
        md.append(f"- **{f['run']}, length:** median {n['median']:.0f} unambiguous bases; {f['records_below']:,} of "
                  f"{f['records']:,} records below {FLOOR} ({float(f['share_below']):.1%}), leaving "
                  f"{f['units_without_record']:,} of {f['units']:,} BINs without a record "
                  f"({float(f['share_units_lost']):.1%}); {n['whole_gene']:,} records above {WHOLE_GENE}.")
    for o in orient:
        md.append(f"- **{o['run']}, orientation:** {o['open_frame_reverse']:,} of {o['stop_codon']:,} records rejected "
                  f"as stop_codon have an open frame reverse-complemented.")
    for r in reps:
        md.append(f"- **{r['run']}, representatives:** the longest unambiguous record differs from the medoid in "
                  f"{r['differ']:,} of {r['units']:,} BINs ({float(r['share']):.1%}); gain in length median "
                  f"{r['gain_median']:.0f}, 90th percentile {r['gain_p90']:.0f}; {r['medoid_below_floor_longest_not']:,} "
                  f"medoids below {FLOOR} where the longest is not.")
    for run in dict.fromkeys(x["run"] for x in aligns):
        rows = [x for x in aligns if x["run"] == run and "columns" in x]
        bad = [x for x in rows if x["disjoint_pairs"]]
        md.append(f"- **{run}, alignments:** {len(rows)} genera of {a.align_min_units}+ units; {len(bad)} with pairs "
                  f"without a site in common ({sum(x['disjoint_pairs'] for x in bad):,} pairs: "
                  f"{', '.join(x['genus'] for x in bad[:12])}); columns median "
                  f"{pct([x['columns'] for x in rows], 50):.0f}, max {max((x['columns'] for x in rows), default=0)}; "
                  f"units with median overlap below 300: {sum(x['median_below_300'] for x in rows):,}.")
    for c in (x for x in caps if x["floor"] == FLOOR):
        md.append(f"- **cap per BIN ({c['scope']}):** {c['lost_by_record_id']:,} of "
                  f"{c['units_with_record_at_floor']:,} BINs with a record of {FLOOR}+ bases have none among their "
                  f"first {c['max_per_unit']} by record id.")
    (a.out / "summary.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
