"""Phylogenetic diversity across tree sets of the reference run, per source of uncertainty (#146).

Usage, from the repository root, with the reference archive unpacked in results/iberia:

    PYTHONPATH=src python data/iberia/consistency/tree-sets/diversity.py results/iberia <out.tsv.gz> \
        <config name> [replicates] [workers]

Builds a tree set of the reference run for one configuration (``CONFIGS`` below: one source of uncertainty
at a time, all of them, and the backbone ones with and without the stem floor), in memory, as the workflow's
replicate steps do: replicate backbones from ``backbone/node_ages.tsv``, genus subtrees from the point shards
(``subtrees/shard_<i>.tsv``), grafted, then the point run's placements replayed on each replicate tree. On each
replicate it computes Faith's PD for the samples of the three PD designs of the gate (metric 6a: 150 units at
random, 100 genera with one unit each, 100 genera with five units each; seed 6, ``SAMPLES`` per design), and
counts the genera whose replicate stem is younger than their crown's lower bound allows (lower bound / 0.9).

The reference archive predates #144, so it has no ``subtrees/roots_<i>.tsv``: ``genus_roots`` cannot be drawn
and crowns are recomputed from the shard's rounded values (within 6e-5). It also lacks the screened
representatives the point placement used; a unit placed on its genus's stem is replayed on the stem of the
units of its genus's subtree, which reproduces the point tree for all but 56 of the 1,774 placed units.

Writes one line per configuration, replicate, design and sample: ``config``, ``replicate``, ``design``,
``sample``, ``faith_pd``; and one per configuration and replicate with ``design`` = ``stems`` and ``faith_pd``
the number of squeezed genera.
"""

import csv
import gzip
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import yaml

from timegraft import replicates as rp
from timegraft import treeset
from timegraft.backbone import read_backbone
from timegraft.calibrate import read_crown_table
from timegraft.seqio import read_tsv

ROOT = Path(__file__).resolve().parents[4]
SAMPLES = 100
BACKBONE = ("backbone_timetree", "backbone_interpolation", "backbone_polytomies")
GENUS = ("genus_crowns", "genus_rate", "placement_stems")
CONFIGS = {
    **{source: ({source: True}, False) for source in BACKBONE + GENUS},
    "backbone": ({s: True for s in BACKBONE}, False),
    "backbone_floor": ({s: True for s in BACKBONE}, True),
    "all": ({s: True for s in BACKBONE + GENUS}, False),
    "all_floor": ({s: True for s in BACKBONE + GENUS}, True),
    "polytomies_floor": ({"backbone_polytomies": True}, True),
}
DESIGNS = ("150 units at random", "100 genera, one unit each", "100 genera, five units each")


def _merge(a, b):
    for k, v in b.items():
        a[k] = _merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


def load(folder):
    global DATA
    folder = Path(folder)
    cfg = _merge(yaml.safe_load(open(ROOT / "config/config.yaml")), yaml.safe_load(open(ROOT / "config/iberia.yaml")))
    marker = cfg["markers"][cfg["marker"]]
    shards = [r for p in sorted((folder / "subtrees").glob("shard_*.tsv")) for r in read_tsv(p)]
    provenance = read_tsv(folder / "provenance.tsv")
    singles = {r["genus"]: r["unit_id"] for r in read_tsv(folder / "genera/singles.tsv")}
    placements = read_tsv(folder / "units_placed.tsv")
    import dendropy
    reps = [{"genus": r["genus"], "unit_id": leaf.taxon.label} for r in shards
            for leaf in dendropy.Tree.get(data=r["newick"], schema="newick", preserve_underscores=True).leaf_node_iter()]
    reps += [{"genus": g, "unit_id": u} for g, u in singles.items()]
    unit_genus = {r["unit_id"]: r["genus"] for r in read_tsv(folder / "units/representatives.tsv")}
    final = read_backbone(folder / "timegraft.tre")
    units = sorted(leaf.taxon.label for leaf in final.leaf_node_iter() if leaf.taxon.label in unit_genus)
    by_genus = {}
    for u in units:
        by_genus.setdefault(unit_genus[u], []).append(u)
    r = random.Random(6)
    names, many = sorted(by_genus), sorted(g for g, us in by_genus.items() if len(us) >= 5)
    designs = {
        DESIGNS[0]: [r.sample(units, 150) for _ in range(SAMPLES)],
        DESIGNS[1]: [[r.choice(by_genus[g]) for g in r.sample(names, 100)] for _ in range(SAMPLES)],
        DESIGNS[2]: [[u for g in r.sample(many, 100) for u in r.sample(by_genus[g], 5)] for _ in range(SAMPLES)],
    }
    samples = {f"d{k + 1}_{i:03d}": {u: 1.0 for u in s}
               for k, (d, sets) in enumerate(designs.items()) for i, s in enumerate(sets)}
    design_of = {f"d{k + 1}_{i:03d}": d for k, (d, sets) in enumerate(designs.items()) for i in range(len(sets))}
    DATA = dict(
        tree=read_backbone(folder / "backbone/backbone.tre"),
        nodes={row["node"]: row for row in read_tsv(folder / "backbone/node_ages.tsv")},
        shards=shards, singles=singles, placements=placements, genus_units=treeset.genus_units_of(reps),
        context=rp.GenusContext(marker["crown_age"], read_crown_table(ROOT / cfg["crown_ages"])),
        cap=marker["crown_age"].get("cap_fraction", 0.9), placement=marker["placement"],
        rate=marker["crown_age"].get("rate"), floors=rp.stem_floors(provenance, marker["crown_age"].get("cap_fraction", 0.9)),
        point_stems={t.taxon.label: float(t.edge.length) for t in read_backbone(folder / "backbone/backbone.tre").leaf_node_iter()},
        samples=samples, design_of=design_of, fit=(cfg.get("backbone_build") or {}).get("ages", {}).get("fit") or {})


def replicate(job):
    name, r, n = job
    sources, floor = CONFIGS[name]
    d = DATA
    settings = rp.Settings.from_config({"n": n, "seed": 1, "sources": sources, "stem_floor": floor})
    backbone, _ = rp.replicate_backbone(settings, r, d["tree"], d["nodes"], {"fit": d["fit"]}, d["floors"])
    stems = {t.taxon.label: float(t.edge.length) for t in backbone.leaf_node_iter()}
    squeezed = sum(1 for g, f in d["floors"].items() if g in stems and stems[g] < f * (1 - 1e-9))
    factor, _ = rp.rate_factor(settings, r)
    subtrees = {}
    for row in d["shards"]:
        out, _ = rp.replicate_genus(settings, r, row["genus"], row["newick"], float(row["crown_age"]), point=row,
                                    stem=stems.get(row["genus"]), factor=factor, context=d["context"])
        subtrees[row["genus"]] = (out["newick"], float(out["crown_age"]))
    tree = rp.assemble_parts(backbone, subtrees, d["singles"], True, d["cap"], d["point_stems"])
    p = d["placement"]
    treeset.place_replicate(tree, d["placements"], d["genus_units"], settings, r, rate=d["rate"], factor=factor,
                            height=p.get("height", "rate"), terminal_fraction=p.get("terminal_fraction", 0.5),
                            stem_fraction=p.get("stem_fraction", 0.5))
    alpha_rows, _, _ = treeset.metrics(tree, d["samples"], pairs=False)
    rows = [{"config": name, "replicate": r, "design": d["design_of"][a["sample"]], "sample": a["sample"],
             "faith_pd": f"{a['faith_pd']:.6g}"} for a in alpha_rows]
    rows.append({"config": name, "replicate": r, "design": "stems", "sample": "squeezed", "faith_pd": squeezed})
    return rows


if __name__ == "__main__":
    folder, out, name = sys.argv[1], sys.argv[2], sys.argv[3]
    n = int(sys.argv[4]) if len(sys.argv) > 4 else 50
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    jobs = [(name, r, n) for r in range(1, n + 1)] if name != "point" else [("point", 1, 1)]
    if name == "point":
        CONFIGS["point"] = ({}, False)
    with ProcessPoolExecutor(workers, initializer=load, initargs=(folder,)) as pool, \
            gzip.open(out, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, ("config", "replicate", "design", "sample", "faith_pd"), delimiter="\t")
        writer.writeheader()
        for rows in pool.map(replicate, jobs):
            writer.writerows(rows)
