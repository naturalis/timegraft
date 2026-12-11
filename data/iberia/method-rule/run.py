"""Genus trees of the reference run by the current method and by the rule of #148, side by side.

    PYTHONPATH=src python data/iberia/method-rule/run.py RESULTS OUT [--jobs 2] [--bootstrap 0]

RESULTS is the unpacked reference run. Every genus of its shards is built twice with the configuration of
``config/config.yaml`` and ``config/iberia.yaml``, the TimeTree crowns of the run and its rate:

- ``current``: as the run was made (MAFFT, K2P, BioNJ, no trimming);
- ``rule``: ``align: codon``, ``trim: 0.5``, ``tree: auto`` with the route of ``config/config.yaml`` but the
  k-mer thresholds as measured (``max_gap_cells`` 0.10, ``max_frame_breaking`` 0.05; COI's defaults have since
  turned that route off), and ``ml.lengths: k2p``. ``--bootstrap`` sets ``ml.bootstrap`` (0 by default: the point tree does not depend on
  it, and it triples the run time).

Writes ``OUT/<variant>.tsv.gz``: the provenance row of each genus with its newick. Resumable.
"""
import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from timegraft.build import build_genus, tree_to_newick  # noqa: E402
from timegraft.calibrate import read_crown_table  # noqa: E402
from timegraft.graft import PROVENANCE_COLUMNS  # noqa: E402
from timegraft.rates import Rates  # noqa: E402


def merge(a, b):
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


CFG = merge(yaml.safe_load(open(ROOT / "config/config.yaml")), yaml.safe_load(open(ROOT / "config/iberia.yaml")))
MARKER = CFG["markers"][CFG["marker"]]


def variants(bootstrap):
    current = {**MARKER, "align": "mafft", "trim": 0, "tree": "bionj"}
    # the thresholds as measured, before the k-mer route was turned off for COI, so that the committed
    # comparison (18 genera on k-mers) can be made again
    rule = {**MARKER, "align": "codon", "trim": 0.5, "tree": "auto",
            "route": {**(MARKER.get("route") or {}), "max_gap_cells": 0.10, "max_frame_breaking": 0.05},
            "ml": {**(MARKER.get("ml") or {}), "bootstrap": bootstrap, "bootstrap_trees": 0, "lengths": "k2p"}}
    return {"current": current, "rule": rule}


def build(args):
    genus, group, name, marker, known, tt, basis, rate = args
    tree, prov = build_genus(genus, group["in"], group["out"], group["stem"], marker, known, tt,
                             rooting=CFG["rooting"], rate=rate, crown_basis=basis, unit_species=group["species"])
    row = {k: v for k, v in prov.items() if not k.startswith("_")}
    row["newick"] = tree_to_newick(tree)
    return name, row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--bootstrap", type=int, default=0)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    known = read_crown_table(ROOT / CFG["crown_ages"])
    tt, basis = {}, {}
    for r in read(a.results / "backbone/crown_ages.tsv"):
        if r.get("crown_age"):
            tt[r["genus"]] = float(r["crown_age"])
            basis[r["genus"]] = r.get("crown_basis") or "global"
    taxonomy = {r["genus"]: r for r in read(a.results / "genera/taxonomy.tsv")}
    cc = MARKER["crown_age"]
    rates = Rates(cc.get("rate"), cc.get("rates"), cc.get("rate_table") or None)
    groups = defaultdict(lambda: {"in": [], "out": [], "stem": None, "species": {}})
    for path in sorted(a.results.glob("genera/shard_*.tsv")):
        for row in read(path):
            g = groups[row["genus"]]
            g[row["role"]].append((row["unit_id"], row["sequence"]))
            g["stem"] = float(row["stem_age"])
            if row["role"] == "in" and row.get("species"):
                g["species"][row["unit_id"]] = row["species"].split(";")
    columns = list(PROVENANCE_COLUMNS) + ["newick"]
    outs, done = {}, {}
    for name in variants(a.bootstrap):
        path = a.out / f"{name}.tsv.gz"
        done[name] = set()
        if path.exists():
            with gzip.open(path, "rt") as f:
                done[name] = {r["genus"] for r in csv.DictReader(f, delimiter="\t")}
        f = gzip.open(path, "at")
        w = csv.DictWriter(f, columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        if not done[name]:
            w.writeheader()
        outs[name] = (f, w)
    jobs = [(g, groups[g], name, marker, known, tt, basis, rates.resolve(taxonomy.get(g)))
            for g in sorted(groups, key=lambda g: len(groups[g]["in"]))
            for name, marker in variants(a.bootstrap).items() if g not in done[name]]
    print(f"{len(jobs)} builds to do", flush=True)
    with ProcessPoolExecutor(a.jobs) as pool:
        futures = [pool.submit(build, j) for j in jobs]
        for i, fut in enumerate(as_completed(futures), 1):
            name, row = fut.result()
            f, w = outs[name]
            w.writerow(row)
            f.flush()
            if i % 50 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} {row['genus']} {name} {row.get('route', '')} {row['tree_seconds']} s",
                      flush=True)
    for f, _ in outs.values():
        f.close()


if __name__ == "__main__":
    main()
