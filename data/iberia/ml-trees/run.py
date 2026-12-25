"""Genus trees of the reference run by BioNJ (K2P) and by maximum likelihood (IQ-TREE), side by side (#149).

Usage, from the repository root, with the reference archive unpacked in RESULTS:

    PYTHONPATH=src python data/iberia/ml-trees/run.py RESULTS OUT [--jobs 2] [--max-units N] [--method both]

Every genus of the reference shards (``genera/shard_<i>.tsv``) is built twice with the configuration of
``config/config.yaml`` and ``config/iberia.yaml``, the TimeTree crowns of the run (``backbone/crown_ages.tsv``)
and its rate: once with ``tree: bionj`` and once with ``tree: ml`` (ModelFinder, 1,000 UFBoot replicates, 100
kept). ``--timetree-only`` restricts the run to genera with a TimeTree crown age below 0.9 of their stem, the
set of the saturation analysis (``docs/science/results/2026-11-dating.md``). Writes ``OUT/<method>.tsv.gz`` (the provenance row of each genus with its newick), and for ML
``OUT/topologies.tsv.gz``. Genera with more than ``--max-units`` units are skipped by both methods. A genus
already in an output file is not built again, so the run can be resumed.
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


def build(args):
    genus, group, method, known, tt, basis, rate = args
    marker = {**MARKER, "tree": method}
    tree, prov = build_genus(genus, group["in"], group["out"], group["stem"], marker, known, tt,
                             rooting=CFG["rooting"], rate=rate, crown_basis=basis, unit_species=group["species"])
    row = {k: v for k, v in prov.items() if not k.startswith("_")}
    row["newick"] = tree_to_newick(tree)
    tops = [{"genus": genus, "tree": t["tree"], "distance": repr(t["distance"]), "crown_age": repr(t["crown_age"]),
             "newick": t["newick"]} for t in prov.get("_topologies") or ()]
    return method, row, tops


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--max-units", type=int, default=None)
    ap.add_argument("--method", choices=("both", "bionj", "ml"), default="both")
    ap.add_argument("--timetree-only", action="store_true",
                    help="only genera with a TimeTree crown age below 0.9 of their stem (the saturation set)")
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
    methods = ("bionj", "ml") if a.method == "both" else (a.method,)
    columns = list(PROVENANCE_COLUMNS) + ["newick"]
    done = {m: set() for m in methods}
    for m in methods:
        path = a.out / f"{m}.tsv.gz"
        if path.exists():
            with gzip.open(path, "rt") as f:
                done[m] = {r["genus"] for r in csv.DictReader(f, delimiter="\t")}
    jobs = [(g, groups[g], m, known, tt, basis, rates.resolve(taxonomy.get(g)))
            for g in sorted(groups, key=lambda g: len(groups[g]["in"]))  # small first: the first results come fast
            if a.max_units is None or len(groups[g]["in"]) <= a.max_units
            if not a.timetree_only or (g in tt and tt[g] < 0.9 * groups[g]["stem"])
            for m in methods if g not in done[m]]
    print(f"{len(jobs)} builds to do", flush=True)
    outs = {}
    for m in methods:
        path = a.out / f"{m}.tsv.gz"
        new = not path.exists()
        f = gzip.open(path, "at")
        w = csv.DictWriter(f, columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        if new:
            w.writeheader()
        outs[m] = (f, w)
    top_path = a.out / "topologies.tsv.gz"
    new = not top_path.exists()
    tf = gzip.open(top_path, "at")
    tw = csv.DictWriter(tf, ["genus", "tree", "distance", "crown_age", "newick"], delimiter="\t", lineterminator="\n")
    if new:
        tw.writeheader()
    with ProcessPoolExecutor(a.jobs) as pool:
        futures = [pool.submit(build, j) for j in jobs]
        for i, fut in enumerate(as_completed(futures), 1):
            method, row, tops = fut.result()
            f, w = outs[method]
            w.writerow(row)
            f.flush()
            for t in tops:
                tw.writerow(t)
            tf.flush()
            if i % 25 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} {row['genus']} {method} {row['n_units']} units {row['tree_seconds']} s",
                      flush=True)
    for f, _ in outs.values():
        f.close()
    tf.close()


if __name__ == "__main__":
    main()
