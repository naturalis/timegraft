"""Samples for the node run of #150, so that the tree set is costed with its diversity step.

    python data/compute/samples.py RECORDS.tsv SAMPLES.tsv [--n 100] [--seed 6]

Without samples the workflow assembles replicate trees from their parts but never runs ``treeset_diversity``,
which replays the placement of units on every replicate and draws ``placement_stems``. A release is used for
diversity, so the measurement includes it, with the three PD designs of Gate 1 (metric 6a): 150 units at random,
100 genera with one unit each, 100 genera with five units each, ``--n`` samples of each, abundance 1. They are
drawn from the records before the run (units with a BIN; the random design includes units without a genus, so
placed units are in the samples too); units the run screens out are simply not on the trees.
"""
import argparse
import csv
import random
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("records")
ap.add_argument("out")
ap.add_argument("--n", type=int, default=100)
ap.add_argument("--seed", type=int, default=6)
a = ap.parse_args()
genus_of = {}
with open(a.records) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["unit_id"]:
            genus_of.setdefault(r["unit_id"], r["genus"])
units = sorted(genus_of)
by_genus = defaultdict(list)
for u, g in genus_of.items():
    if g:
        by_genus[g].append(u)
names = sorted(by_genus)
many = sorted(g for g, us in by_genus.items() if len(us) >= 5)
r = random.Random(a.seed)
designs = [
    [r.sample(units, min(150, len(units))) for _ in range(a.n)],
    [[r.choice(sorted(by_genus[g])) for g in r.sample(names, min(100, len(names)))] for _ in range(a.n)],
    [[u for g in r.sample(many, min(100, len(many))) for u in r.sample(sorted(by_genus[g]), 5)] for _ in range(a.n)],
]
with open(a.out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "unit_id", "abundance"])
    for k, sets in enumerate(designs):
        for i, sample in enumerate(sets):
            w.writerows([f"d{k + 1}_{i:03d}", u, 1] for u in sample)
print(f"{sum(len(s) for s in designs)} samples from {len(units)} units in {len(names)} genera")
