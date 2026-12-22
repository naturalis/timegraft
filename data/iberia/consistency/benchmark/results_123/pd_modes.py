"""Metrics 5f and 6f of the gate (version 3) for modes of ages.node_check, on the same samples (#123).

    python pd_modes.py DOWN OUT.tsv MODE [MODE ...]

DOWN holds, per mode, the downstream runs of ``downstream.py`` (#81) on the clean backbone (``MODE/clean``)
and on the builds with half the genera of seeds 1 and 2 (``MODE/s1``, ``MODE/s2``), each with
``provenance.tsv``, ``timegraft.tre`` and ``units/representatives.tsv``.

- 6f: the rank correlation of Faith's PD between the clean final tree and the final tree with half the genera
  dropped, per design, averaged over the two seeds. As in version 3 of the gate (#104), each seed's samples
  are drawn once (seed 6, 1,000 per design) from the units in every tree compared, and used for every mode,
  so the modes are compared on the same samples. The gate compares with legacy, which is not built here: its
  threshold (legacy minus 0.01) is judged in the gate run.
- 5f: the 90% quantile of the factor by which genus crown ages move between the clean run and the run with
  half the genera dropped, both seeds together.
"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from benchlib import DESIGNS, PDTree, factor, paired_pd, quantile, read  # noqa: E402

SEEDS = (1, 2)


def crowns(folder):
    return {r["genus"]: float(r["crown_age"]) for r in read(folder / "provenance.tsv")
            if r.get("status") == "subtree" and r.get("crown_age")}


def main():
    down, out, *modes = sys.argv[1:]
    down = Path(down)
    unit_genus = {}
    for mode in modes:
        unit_genus.update({r["unit_id"]: r["genus"] for r in read(down / mode / "clean/units/representatives.tsv")})
    clean = {mode: PDTree(down / mode / "clean/timegraft.tre") for mode in modes}
    runs = [{mode: PDTree(down / mode / f"s{s}/timegraft.tre") for mode in modes} for s in SEEDS]
    pd = paired_pd(clean, runs, unit_genus, 6, 1000)
    rows = [{"metric": f"6f {d}", **{m: f"{pd[m][d]:.4f}" for m in modes}} for d in DESIGNS]
    moves = {m: [] for m in modes}
    for mode in modes:
        a = crowns(down / mode / "clean")
        for s in SEEDS:
            b = crowns(down / mode / f"s{s}")
            moves[mode] += [factor(b[g], a[g]) for g in a if g in b and a[g] > 0 and b[g] > 0]
    rows.append({"metric": "5f crown ages, 90% quantile of the factor", **{m: f"{quantile(moves[m], 0.9):.3f}"
                                                                          for m in modes}})
    with open(out, "w", newline="") as handle:
        w = csv.DictWriter(handle, ["metric", *modes], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(open(out).read())


if __name__ == "__main__":
    main()
