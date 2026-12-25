"""Gate 1, metrics 2a, 2b and 2c (i): check tree sets of the Iberian run (#147). Fails closed.

Usage, from the repository root:

    python data/gates/gate-1/runs/compare_treesets.py produced RUN --replicates R --shards N
    python data/gates/gate-1/runs/compare_treesets.py same RUN_A RUN_B --replicates R --shards N
    python data/gates/gate-1/runs/compare_treesets.py off RUN_OFF --replicates R --shards N --samples SAMPLES

RUN_* are workflow output folders (``outdir``); R and N are the run's ``replicates.n`` and ``n_shards``.

- ``produced`` (2a): every part of the tree set is there and non-empty: ``replicates/seeds.tsv``, the draw
  tables (``draws/backbone.tsv``, ``draws/shard_<i>.tsv`` for every shard, ``draws/placement.tsv``), the genus
  parts (``genus/shard_<i>.tsv.gz``), the diversity tables, and exactly the replicate backbones and assembled
  trees 1 to R (labels as ``replicates.label``), no more and no fewer. Every interval is a finite number.
- ``same`` (2b): ``produced`` for both runs, then every file under ``replicates/`` exists in both and is
  byte-identical, compressed files included (GATE.md asks for byte-identical outputs). ``logs/`` is not part
  of it.
- ``off`` (2c (i)): ``produced``, then every assembled replicate tree is byte-identical to ``grafted.tre``, and
  every row of ``replicates/diversity/intervals.tsv`` has finite median, lower and upper that are equal, and
  equal to the point value where the row has one; every sample of SAMPLES has a ``faith_pd`` row with a point
  value. Whether the replicate backbones' text equals the point backbone's is printed for information.

Prints one line per check and a verdict; exits 1 unless every check passes, 2 on wrong usage.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

DIVERSITY = ("faith_pd.tsv.gz", "mpd.tsv.gz", "mpd_abundance.tsv.gz", "unifrac_unweighted.tsv.gz",
             "unifrac_weighted.tsv.gz", "phylosor.tsv.gz", "intervals.tsv", "pd_ranks.tsv")
INTERVAL_KEYS = ("metric", "sample", "sample_b", "point", "median", "lower", "upper", "replicates")


def label(r: int, n: int) -> str:
    """As ``timegraft.replicates.label``: zero-padded to the width of n, at least 3 digits."""
    return f"{r:0{max(3, len(str(n)))}d}"


def finite(x: str) -> bool:
    try:
        return math.isfinite(float(x))
    except ValueError:
        return False


def intervals(run: Path) -> list[dict]:
    with open(run / "replicates" / "diversity" / "intervals.tsv", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) != INTERVAL_KEYS:
            raise ValueError(f"intervals.tsv columns {reader.fieldnames}, expected {INTERVAL_KEYS}")
        return list(reader)


def produced(run: Path, n: int, shards: int) -> list[tuple[str, bool, str]]:
    rep = run / "replicates"
    need = ([rep / "seeds.tsv", rep / "draws" / "backbone.tsv", rep / "draws" / "placement.tsv"]
            + [rep / "draws" / f"shard_{i}.tsv" for i in range(shards)]
            + [rep / "genus" / f"shard_{i}.tsv.gz" for i in range(shards)]
            + [rep / "diversity" / d for d in DIVERSITY])
    missing = [str(p.relative_to(run)) for p in need if not p.is_file() or p.stat().st_size == 0]
    checks = [(f"{run.name}: parts present and non-empty", not missing,
               f"{len(need)} files" if not missing else f"{len(missing)} missing or empty, e.g. {missing[:5]}")]
    want = {f"{label(r, n)}.tre" for r in range(1, n + 1)}
    for part in ("backbone", "trees"):
        d = rep / part
        have = {p.name for p in d.glob("*.tre")} if d.is_dir() else set()
        empty = sorted(p.name for p in d.glob("*.tre") if p.stat().st_size == 0) if d.is_dir() else []
        ok = have == want and not empty
        detail = (f"{len(have)} of {n}" if ok else
                  f"missing {sorted(want - have)[:5]}, extra {sorted(have - want)[:5]}, empty {empty[:5]}")
        checks.append((f"{run.name}: replicate {part} 1 to {n}", ok, detail))
    try:
        rows = intervals(run)
        bad = [r for r in rows if not all(finite(r[k]) for k in ("median", "lower", "upper"))
               or (r["point"] != "" and not finite(r["point"])) or r["replicates"] != str(n)]
        checks.append((f"{run.name}: intervals finite, over {n} replicates", bool(rows) and not bad,
                       f"{len(rows)} rows" + (f", {len(bad)} not, e.g. "
                                              f"{[(r['metric'], r['sample']) for r in bad[:3]]}" if bad else "")))
    except (OSError, ValueError, KeyError) as e:
        checks.append((f"{run.name}: intervals readable", False, str(e)))
    return checks


def same(a: Path, b: Path, n: int, shards: int) -> list[tuple[str, bool, str]]:
    checks = produced(a, n, shards) + produced(b, n, shards)
    ra, rb = a / "replicates", b / "replicates"
    fa = {str(p.relative_to(ra)) for p in ra.rglob("*") if p.is_file()} if ra.is_dir() else set()
    fb = {str(p.relative_to(rb)) for p in rb.rglob("*") if p.is_file()} if rb.is_dir() else set()
    checks.append(("same files", bool(fa) and fa == fb, f"{len(fa)} files" if fa == fb
                   else f"only in A: {sorted(fa - fb)[:5]}, only in B: {sorted(fb - fa)[:5]}"))
    differ = sorted(f for f in fa & fb if (ra / f).read_bytes() != (rb / f).read_bytes())
    checks.append(("byte-identical", bool(fa & fb) and not differ, f"{len(fa & fb)} compared" if not differ
                   else f"{len(differ)} differ, e.g. {differ[:5]}"))
    return checks


def equal(x: str, y: str) -> bool:
    return finite(x) and finite(y) and abs(float(x) - float(y)) <= 1e-5 * max(abs(float(x)), abs(float(y)), 1e-12)


def off(run: Path, n: int, shards: int, samples: Path) -> list[tuple[str, bool, str]]:
    checks = produced(run, n, shards)
    point = (run / "grafted.tre").read_bytes() if (run / "grafted.tre").is_file() else b""
    trees = sorted((run / "replicates" / "trees").glob("*.tre"))
    bad = [t.name for t in trees if t.read_bytes() != point]
    checks.append(("replicate trees = grafted.tre", bool(point) and len(trees) == n and not bad,
                   f"{len(trees)} trees" + (f", {len(bad)} differ, e.g. {bad[:5]}" if bad else "")))
    bb = run / "backbone" / "backbone.tre"
    if bb.is_file():
        backs = sorted((run / "replicates" / "backbone").glob("*.tre"))
        diff = sum(t.read_bytes().strip() != bb.read_bytes().strip() for t in backs)
        print(f"info  replicate backbones = backbone.tre (text, not part of the verdict): {len(backs)} backbones, "
              + (f"{diff} differ" if diff else "all identical"))
    try:
        rows = intervals(run)
    except (OSError, ValueError) as e:
        return checks + [("intervals readable", False, str(e))]
    wide = [r for r in rows if not (equal(r["median"], r["lower"]) and equal(r["median"], r["upper"])
                                    and (r["point"] == "" or equal(r["point"], r["median"])))]
    checks.append(("intervals collapse to the point value", bool(rows) and not wide,
                   f"{len(rows)} rows" + (f", {len(wide)} do not, e.g. "
                                          f"{[(r['metric'], r['sample']) for r in wide[:3]]}" if wide else "")))
    with open(samples, newline="") as f:
        wanted = {r["sample"] for r in csv.DictReader(f, delimiter="\t")}
    have = {r["sample"] for r in rows if r["metric"] == "faith_pd" and finite(r["point"])}
    checks.append(("every sample has a faith_pd point value", bool(wanted) and wanted <= have,
                   f"{len(wanted)} samples" + (f", missing {sorted(wanted - have)[:5]}" if wanted - have else "")))
    return checks


def main(argv: list[str]) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("mode", choices=("produced", "same", "off"))
    p.add_argument("runs", nargs="+", type=Path)
    p.add_argument("--replicates", type=int, required=True)
    p.add_argument("--shards", type=int, required=True)
    p.add_argument("--samples", type=Path)
    a = p.parse_args(argv)
    want = {"produced": 1, "same": 2, "off": 1}[a.mode]
    if len(a.runs) != want or a.replicates < 1 or a.shards < 1 or (a.mode == "off") != (a.samples is not None):
        p.error(f"{a.mode} takes {want} run folder(s), R and N at least 1, and --samples only with off")
    if a.mode == "produced":
        checks = produced(a.runs[0], a.replicates, a.shards)
    elif a.mode == "same":
        checks = same(*a.runs, a.replicates, a.shards)
    else:
        checks = off(a.runs[0], a.replicates, a.shards, a.samples)
    for name, ok, detail in checks:
        print(f"{'ok  ' if ok else 'FAIL'}  {name}: {detail}")
    passed = bool(checks) and all(ok for _, ok, _ in checks)
    print("verdict:", "pass" if passed else "fail")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
