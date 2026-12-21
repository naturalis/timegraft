"""Exponents of the single-job rules of #150, from the reference run and the slice.

    PYTHONPATH=src python data/compute/slice_scaling.py REF_RUN SLICE_RUN MEMORY.tsv GENUS_SIZES.tsv OUT_DIR
        [--ref-replicates 100] [--slice-replicates 20] [--rules place_units treeset_diversity screen_units]

REF_RUN is the reference run (``results/compute``), SLICE_RUN the slice (``results/slice``), both made from the
same checkout, whose ``.snakemake/metadata`` holds the job records of both. For each rule in ``--rules`` it
takes the job time in both runs (per replicate for the rules of the tree set, since the slice runs fewer
replicates), the units of each run (``provenance.tsv``), and the exponent ``b`` of ``seconds = a * units ** b``
through the two points. ``analyse.py --scaling`` then scales those rules from the reference run to a release
by ``(units / reference units) ** b`` instead of linearly.

Memory comes from the slice alone (``script_memory.py``): the peak of one job of the rule, scaled to the release
linearly with the number of units (the trees and tables a job holds grow with them). One size gives no
exponent for memory, so this is an assumption, and is written as such.

Rules whose time in the slice does not reflect their cost in a release are left out: the backbone rules, whose
time in the slice includes TimeTree and ChecklistBank queries that the reference run answered from its cache.

Writes ``OUT_DIR/rules.tsv`` (every rule of the slice, as ``analyse.py`` writes it for a run) and
``OUT_DIR/scaling.tsv``.
"""
import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyse  # noqa: E402

SCRIPT_OF = {"place_units": "place_units", "treeset_diversity": "treeset_diversity", "screen_units": "screen_units"}


def per_rule(run: Path, workdir: Path) -> dict:
    out = defaultdict(lambda: {"jobs": 0, "job_seconds": 0.0, "longest_job": 0.0})
    for rule, start, end in analyse.jobs(run, workdir):
        r = out[rule]
        r["jobs"] += 1
        r["job_seconds"] += end - start
        r["longest_job"] = max(r["longest_job"], end - start)
    return out


def units_of(run: Path) -> int:
    return sum(int(r["n_units"] or 0) for r in analyse.read_tsv(run / "provenance.tsv"))


def exponent(t0: float, u0: float, t1: float, u1: float) -> float:
    """b of t = a * u ** b through (u0, t0) and (u1, t1)."""
    if min(t0, u0, t1, u1) <= 0 or u0 == u1:
        raise ValueError("two positive, distinct sizes and times are needed")
    return math.log(t1 / t0) / math.log(u1 / u0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref_run", type=Path)
    ap.add_argument("slice_run", type=Path)
    ap.add_argument("memory", type=Path, help="script_memory.py's table for the slice")
    ap.add_argument("genus_sizes", type=Path, help="bold_genus_sizes.tsv: the units of a release")
    ap.add_argument("out", type=Path)
    ap.add_argument("--ref-replicates", type=int, default=100)
    ap.add_argument("--slice-replicates", type=int, default=20)
    ap.add_argument("--rules", nargs="+", default=["place_units", "treeset_diversity", "screen_units"])
    ap.add_argument("--workdir", type=Path, default=analyse.ROOT)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    ref, sl = per_rule(a.ref_run, a.workdir), per_rule(a.slice_run, a.workdir)
    analyse.write_tsv(a.out / "rules.tsv",
                      [{"rule": k, **v} for k, v in sorted(sl.items(), key=lambda kv: -kv[1]["job_seconds"])],
                      ["rule", "jobs", "job_seconds", "longest_job"])
    u0, u1 = units_of(a.ref_run), units_of(a.slice_run)
    release = sum(int(r["n_units"]) for r in analyse.read_tsv(a.genus_sizes))
    memory = {r["name"]: float(r["peak_mb"]) for r in analyse.read_tsv(a.memory)} if a.memory.exists() else {}
    rows = []
    for rule in a.rules:
        if rule not in ref or rule not in sl:
            print(f"{rule}: not in both runs, left out")
            continue
        per_rep = rule in analyse.REPLICATE_RULES
        t0 = ref[rule]["job_seconds"] / (a.ref_replicates if per_rep else 1)
        t1 = sl[rule]["job_seconds"] / (a.slice_replicates if per_rep else 1)
        b = exponent(t0, u0, t1, u1)
        mb = memory.get(SCRIPT_OF.get(rule, rule))
        rows.append({"rule": rule, "per_replicate": "yes" if per_rep else "no", "ref_units": u0, "slice_units": u1,
                     "ref_seconds": t0, "slice_seconds": t1, "exponent": b,
                     "release_units": release, "release_seconds": t1 * (release / u1) ** b,
                     "slice_peak_mb": "" if mb is None else mb,
                     "release_memory_gib": "" if mb is None else mb * release / u1 / 1024})
        print(f"{rule}: {t0:,.0f} s at {u0:,} units, {t1:,.0f} s at {u1:,}"
              f"{' (per replicate)' if per_rep else ''}: exponent {b:.2f}")
    analyse.write_tsv(a.out / "scaling.tsv", rows,
                      ["rule", "per_replicate", "ref_units", "slice_units", "ref_seconds", "slice_seconds", "exponent",
                       "release_units", "release_seconds", "slice_peak_mb", "release_memory_gib"])


if __name__ == "__main__":
    main()
