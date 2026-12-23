"""Gate 1, metrics 2b and 2c (i): compare tree sets of the Iberian run (#147).

Usage, from the repository root:

    python data/gates/gate-1/runs/compare_treesets.py RUN_A RUN_B      # 2b: same seed, replicates/ identical
    python data/gates/gate-1/runs/compare_treesets.py --off RUN_OFF    # 2c (i): every source off

RUN_* are workflow output folders (``outdir``). 2b: every file under ``replicates/`` exists in both runs and has
the same content (gzipped files are compared decompressed, as the gzip header holds a time stamp); ``logs/`` is
not part of it. 2c (i): every assembled replicate tree ``replicates/trees/*.tre`` is byte-identical to
``grafted.tre`` and every row of
``replicates/diversity/intervals.tsv`` has median, lower and upper equal (and equal to the point value where it
has one). Whether each replicate backbone's text equals the point backbone's is printed for information. Prints one line per check and a verdict; exits 1 unless every check passes.
"""
from __future__ import annotations

import csv
import gzip
import sys
from pathlib import Path


def content(path: Path) -> bytes:
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as f:
            return f.read()
    return path.read_bytes()


def files(root: Path) -> set[str]:
    return {str(p.relative_to(root)) for p in root.rglob("*") if p.is_file()}


def compare(a: Path, b: Path) -> list[tuple[str, bool, str]]:
    ra, rb = a / "replicates", b / "replicates"
    if not ra.is_dir() or not rb.is_dir():
        return [("replicates/ in both runs", False, f"missing in {a if not ra.is_dir() else b}")]
    fa, fb = files(ra), files(rb)
    checks = [("same files", fa == fb, f"{len(fa)} files" if fa == fb
               else f"only in A: {sorted(fa - fb)[:5]}, only in B: {sorted(fb - fa)[:5]}")]
    differ = sorted(f for f in fa & fb if content(ra / f) != content(rb / f))
    checks.append(("identical content", not differ, f"{len(fa & fb)} compared" if not differ
                   else f"{len(differ)} differ, e.g. {differ[:5]}"))
    trees = sorted((ra / "trees").glob("*.tre")) if (ra / "trees").is_dir() else []
    checks.append(("replicate trees assembled", bool(trees), f"{len(trees)} trees"))
    return checks


def close(x: str, y: str) -> bool:
    if x == y:
        return True
    try:
        fx, fy = float(x), float(y)
    except ValueError:
        return False
    return abs(fx - fy) <= 1e-5 * max(abs(fx), abs(fy), 1e-12)


def off(run: Path) -> list[tuple[str, bool, str]]:
    checks = []
    point = (run / "grafted.tre").read_bytes()
    trees = sorted((run / "replicates" / "trees").glob("*.tre"))
    bad = [t.name for t in trees if t.read_bytes() != point]
    checks.append(("replicate trees = grafted.tre", bool(trees) and not bad,
                   f"{len(trees)} trees" + (f", {len(bad)} differ, e.g. {bad[:5]}" if bad else "")))
    bb = (run / "backbone" / "backbone.tre")
    if bb.exists():
        bpoint = bb.read_bytes().strip()
        backs = sorted((run / "replicates" / "backbone").glob("*.tre"))
        bad = [t.name for t in backs if t.read_bytes().strip() != bpoint]
        print(f"info  replicate backbones = backbone.tre (text, not part of the verdict): {len(backs)} backbones"
              + (f", {len(bad)} differ" if bad else ", all identical"))
    rows = list(csv.DictReader(open(run / "replicates" / "diversity" / "intervals.tsv"), delimiter="\t"))
    wide = [r for r in rows if not (close(r["median"], r["lower"]) and close(r["median"], r["upper"])
                                    and (r["point"] == "" or close(r["point"], r["median"])))]
    checks.append(("diversity intervals collapse to the point value", bool(rows) and not wide,
                   f"{len(rows)} rows" + (f", {len(wide)} do not, e.g. "
                                          f"{[(r['metric'], r['sample']) for r in wide[:3]]}" if wide else "")))
    return checks


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[0] == "--off":
        checks = off(Path(argv[1]))
    elif len(argv) == 2:
        checks = compare(Path(argv[0]), Path(argv[1]))
    else:
        print(__doc__, file=sys.stderr)
        return 2
    for name, ok, detail in checks:
        print(f"{'ok  ' if ok else 'FAIL'}  {name}: {detail}")
    passed = all(ok for _, ok, _ in checks)
    print("verdict:", "pass" if passed else "fail")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
