"""Rate allowance of the crown plausibility test per class (#83): ``rate_factor`` and ``young_factor``.

    PYTHONPATH=src python data/calibration/rates.py OUT [--max-age 100]

Reads OUT/pairs.tsv and OUT/plateau.tsv from ``saturation.py``. The plausibility test (#54) allows a TimeTree
crown to be up to ``rate_factor`` times the saturation factor older than the barcode age, which assumes a genus
evolves at most ``rate_factor`` times slower than the default rate (``crown_age.rate``, 0.0115 per lineage per
Myr). Here the reference trees stand in for TimeTree, so the rate each node implies can be measured directly.

Per internal node of a reference tree younger than ``--max-age`` (genus crowns and somewhat older; the test is
applied to genera), the pairs of tips it joins give a saturation-corrected distance, D = -P ln(1 - d / P),
with the pairwise plateau P of the node's class (d held at 0.99 P beyond it), and the node's rate is
r = median(D) / (2 T). The slowdown s = rate / r is what ``rate_factor`` has to allow; the speed-up r / rate is
what ``young_factor`` has to allow. Reported per class: quantiles of s, the share of nodes beyond the current
``rate_factor`` (10) and beyond 1 / ``young_factor`` (3), and the smallest factors that cover 95% and 99% of
nodes. Writes OUT/rates.tsv (per node) and OUT/rates_summary.tsv.
"""
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

RATE = 0.0115


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--genera", type=Path, default=Path(__file__).with_name("genera.tsv"))
    ap.add_argument("--max-age", type=float, default=100.0)
    ap.add_argument("--rate", type=float, default=RATE)
    ap.add_argument("--rate-factor", type=float, default=10.0)
    ap.add_argument("--young-factor", type=float, default=3.0)
    args = ap.parse_args(argv)
    cls_of = {r["group"]: r["class"] for r in csv.DictReader(open(args.genera), delimiter="\t")}
    plateau = {r["set"]: float(r["plateau_pairwise"])
               for r in csv.DictReader(open(args.out / "plateau.tsv"), delimiter="\t")}
    nodes = defaultdict(list)  # (group, age) identifies a node within a tree
    for p in csv.DictReader(open(args.out / "pairs.tsv"), delimiter="\t"):
        age, d = float(p["age"]), float(p["k2p"])
        if 0 < age <= args.max_age:
            nodes[(p["group"], age)].append(d)
    rows = []
    for (group, age), ds in sorted(nodes.items()):
        P = plateau.get(cls_of[group], plateau.get(group))
        D = [-P * math.log(1 - min(d, 0.99 * P) / P) for d in ds]
        r = float(np.median(D)) / (2 * age)
        rows.append({"group": group, "class": cls_of[group], "age": age, "pairs": len(ds),
                     "median_k2p": round(float(np.median(ds)), 4), "rate": round(r, 5),
                     "slowdown": round(args.rate / r, 3) if r > 0 else "inf"})
    with open(args.out / "rates.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    summary = []
    by_class = defaultdict(list)
    for r in rows:
        by_class[r["class"]].append(r)
        by_class["all"].append(r)
    for cls, rs in sorted(by_class.items()):
        s = np.array([math.inf if r["slowdown"] == "inf" else r["slowdown"] for r in rs])
        q = np.quantile(s, [0.05, 0.5, 0.95, 0.99])
        summary.append({"class": cls, "nodes": len(rs), "rate_median": round(float(np.median([r["rate"] for r in rs])), 5),
                        "slowdown_q05": round(q[0], 3), "slowdown_median": round(q[1], 3),
                        "slowdown_q95": round(q[2], 2), "slowdown_q99": round(q[3], 2),
                        "beyond_rate_factor": round(float((s > args.rate_factor).mean()), 3),
                        "beyond_young_factor": round(float((s < 1 / args.young_factor).mean()), 3),
                        "speedup_q99": round(1 / float(np.quantile(s, 0.01)), 2)})
    with open(args.out / "rates_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summary)
    for r in summary:
        print("\t".join(f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
