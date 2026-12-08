"""Tables of the tree-set diversity results of the reference run (#146), from ``diversity.py``'s outputs.

Usage: python data/iberia/consistency/tree-sets/summarise.py data/iberia/consistency/tree-sets/results

Per configuration and PD design: the 95% interval of each sample's PD relative to its median (median and 90th
percentile over the samples), the sd of log PD, the median PD across replicates over the point PD, the share of
pairs of samples whose order in PD holds in at least 95% of replicates, and the genera whose stem is younger than
its crown's lower bound allows (median per replicate). Then the share of the variance of log PD per source of
uncertainty, each switched on alone.
"""

import csv
import gzip
import itertools
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

DESIGNS = ("150 units at random", "100 genera, one unit each", "100 genera, five units each")
SINGLE = ("backbone_timetree", "backbone_interpolation", "backbone_polytomies", "genus_crowns", "genus_rate",
          "placement_stems")
ORDER = SINGLE + ("backbone", "backbone_floor", "polytomies_floor", "all", "all_floor")


def quantile(values, q):
    values = sorted(values)
    x = q * (len(values) - 1)
    low = int(x)
    high = min(low + 1, len(values) - 1)
    return values[low] + (values[high] - values[low]) * (x - low)


def read(path):
    with gzip.open(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


folder = Path(sys.argv[1])
point_rows = read(folder / "point.tsv.gz")
point = {r["sample"]: float(r["faith_pd"]) for r in point_rows if r["design"] in DESIGNS}
design_of = {r["sample"]: r["design"] for r in point_rows if r["design"] in DESIGNS}
variance = {}
print("| Sources | Design | 95% interval / median: median (90th pct) | sd of log PD | median / point "
      "| pairs ordered in 95% of replicates | stems squeezed |")
print("| --- | --- | --- | --- | --- | --- | --- |")
for config in ORDER:
    values, squeezed = defaultdict(dict), []
    for r in read(folder / f"{config}.tsv.gz"):
        if r["design"] == "stems":
            squeezed.append(float(r["faith_pd"]))
        else:
            values[r["sample"]][int(r["replicate"])] = float(r["faith_pd"])
    for design in DESIGNS:
        samples = sorted(s for s in values if design_of[s] == design)
        width = [(quantile(list(values[s].values()), 0.975) - quantile(list(values[s].values()), 0.025))
                 / statistics.median(values[s].values()) for s in samples]
        sd = [statistics.pstdev([math.log(v) for v in values[s].values()]) for s in samples]
        variance[(config, design)] = statistics.median(x * x for x in sd)
        shift = [statistics.median(values[s].values()) / point[s] for s in samples]
        stable = pairs = 0
        for a, b in itertools.combinations(samples, 2):
            n = len(values[a])
            # ties support neither order, as in treeset.rank_stability
            above = sum(values[a][r] - values[b][r] > 1e-9 * max(values[a][r], values[b][r]) for r in values[a])
            below = sum(values[b][r] - values[a][r] > 1e-9 * max(values[a][r], values[b][r]) for r in values[a])
            pairs += 1
            stable += above >= 0.95 * n or below >= 0.95 * n
        print(f"| `{config}` | {design} | {100 * statistics.median(width):.1f}% ({100 * quantile(width, 0.9):.1f}%) "
              f"| {statistics.median(sd):.4f} | {statistics.median(shift):.3f} | {100 * stable / pairs:.0f}% "
              f"| {statistics.median(squeezed):.0f} |")
print()
print("| Design | " + " | ".join(f"`{s}`" for s in SINGLE) + " |")
print("| --- |" + " --- |" * len(SINGLE))
for design in DESIGNS:
    total = sum(variance[(s, design)] for s in SINGLE)
    print(f"| {design} | " + " | ".join(f"{100 * variance[(s, design)] / total:.0f}%" for s in SINGLE) + " |")
