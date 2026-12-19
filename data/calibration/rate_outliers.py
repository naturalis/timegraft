"""Relative-rate outliers (``screening.rate_outlier_z``) on the calibration genera (#83).

    PYTHONPATH=src python data/calibration/rate_outliers.py SCREENING_OUT OUT

SCREENING_OUT is the output folder of ``data/iberia/consistency/screening/benchmark.py`` run on the calibration
genera (``representatives.py``): its ``screened.tsv.gz`` gives every unit's screening decision and codon flag.
Every genus with at least four kept units is built as the genus stage builds it, without the backbone:
K2P on a MAFFT alignment, BIONJ, rooted by ``root_genus`` (tolerant, MAD fallback) on an outgroup of up to three
kept units of the nearest other genus (by mean k-mer distance) of the same family (of the same order where the family has one genus).
``timegraft.build.rate_outliers`` is then applied at a grid of thresholds.

Per threshold and class: genera assessed and flagged, units flagged, and the share of flagged units that
another diagnostic also marks (``numt_like`` or ``frameshift``) against that share among all assessed units,
which is what #83 asks: whether 3.5 flags mostly confirmed problems or mostly ordinary variation. Writes
OUT/rate_outliers_units.tsv (every assessed unit with its robust z) and OUT/rate_outliers.tsv (the grid).
"""
from __future__ import annotations

import csv
import gzip
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from timegraft import distances
from timegraft.bionj import bionj
from timegraft.build import align_mafft
from timegraft.rooting import root_genus

GRID = (3.5, 5, 7, 10)
CONFIRMING = {"numt_like", "frameshift"}

screen_out, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
with gzip.open(screen_out / "screened.tsv.gz", "rt") as fh:
    screened = list(csv.DictReader(fh, delimiter="\t"))
reps_path = screen_out.parent / "representatives.tsv"
reps = {r["unit_id"]: r for r in csv.DictReader(open(reps_path), delimiter="\t")}
with gzip.open(screen_out.parent / "records.tsv.gz", "rt") as fh:
    taxon = {}
    for r in csv.DictReader(fh, delimiter="\t"):
        taxon.setdefault(r["genus"], r)
kept = [r for r in screened if r["decision"] in ("keep", "kept_whole_genus")]
flag = {r["unit_id"]: r.get("translation", "") for r in screened}
members = defaultdict(list)
for r in kept:
    members[r["genus"]].append(r["unit_id"])


def aligned_k2p(units):
    items = align_mafft([(u, reps[u]["sequence"]) for u in units], threads=4)
    return [n for n, _ in items], distances.matrix([s.upper() for _, s in items], method="k2p")


order_units = sorted(u for us in members.values() for u in us)
position = {u: i for i, u in enumerate(order_units)}
# outgroups are chosen on k-mer distances (alignment-free, one matrix for all units), as the medoid is
kmer = distances.matrix([reps[u]["sequence"] for u in order_units], method="kmer", k=8)


def outgroup_for(genus):
    t = taxon.get(genus, {})
    for rank in ("family", "order"):
        others = [g for g in members if g != genus and taxon.get(g, {}).get(rank) == t.get(rank) and t.get(rank)]
        if others:
            break
    else:
        return []
    mine = [position[u] for u in members[genus]]

    def mean_to(g):
        return float(kmer[np.ix_(mine, [position[u] for u in members[g]])].mean())

    best = min(others, key=mean_to)
    return members[best][:3]


rows = []
for genus in sorted(g for g, us in members.items() if len(us) >= 4):
    outgroup = outgroup_for(genus)
    if not outgroup:
        continue
    names, d = aligned_k2p(members[genus] + outgroup)
    tree, how, _ = root_genus(bionj(names, d), members[genus], outgroup)
    dist = {}
    for leaf in tree.leaf_node_iter():
        if leaf.taxon.label in members[genus]:
            node, path = leaf, 0.0
            while node.parent_node is not None:
                path += node.edge.length or 0.0
                node = node.parent_node
            dist[leaf.taxon.label] = path
    values = list(dist.values())
    median = statistics.median(values)
    mad = statistics.median(abs(v - median) for v in values) * 1.4826
    for unit, v in sorted(dist.items()):
        rows.append({"class": taxon[genus].get("class", ""), "genus": genus, "unit_id": unit, "rooting": how,
                     "root_to_tip": round(v, 5), "z": round((v - median) / mad, 2) if mad > 0 else "",
                     "translation": flag.get(unit, "")})
with open(out / "rate_outliers_units.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

grid = []
classes = sorted({r["class"] for r in rows}) + ["all"]
for cls in classes:
    rs = [r for r in rows if r["z"] != "" and (cls == "all" or r["class"] == cls)]
    genera = {r["genus"] for r in rs}
    base = sum(r["translation"] in CONFIRMING for r in rs) / len(rs) if rs else 0
    for t in GRID:
        f = [r for r in rs if r["z"] > t]
        grid.append({"class": cls, "threshold": t, "genera_assessed": len(genera),
                     "genera_flagged": len({r["genus"] for r in f}),
                     "genera_flagged_share": round(len({r["genus"] for r in f}) / len(genera), 3) if genera else "",
                     "units_assessed": len(rs), "units_flagged": len(f),
                     "flagged_confirmed": sum(r["translation"] in CONFIRMING for r in f),
                     "flagged_confirmed_share": round(sum(r["translation"] in CONFIRMING for r in f) / len(f), 3)
                     if f else "",
                     "confirmed_share_all": round(base, 3)})
with open(out / "rate_outliers.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(grid[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(grid)
for g in grid:
    print("\t".join(str(v) for v in g.values()))
