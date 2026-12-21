"""A stand-in for ../backbone.py in toy_check.sh: the real ``date_topology`` on a toy tree, with a fake TimeTree.

    python toy_backbone.py --repo REPO --units DIR --otol DIR --cache FILE --out DIR [--set key=value ...]
                           [--offline]

The genera are those of ``DIR/representatives.tsv``. They fall in families of four and orders of sixteen;
TimeTree holds every genus's species except those of every seventh genus, which it replaces by the family, so
that sides get enclosing taxa (``timetree_picks``); every eleventh genus has no lineage, which makes such taxa
``indeterminate``. Whole clades (``basis: clade``) count three unsampled genera per family. Answers go into the
real JSON cache, so that the merge and the perturbation of run204.sh act on real cache entries. With
``--offline`` a question that is not in the cache fails the build.
"""
import argparse
import csv
import json
import random
import sys
from pathlib import Path

import dendropy
import yaml


def main():
    ap = argparse.ArgumentParser()
    for a in ("--repo", "--units", "--otol", "--cache", "--out"):
        ap.add_argument(a, required=True)
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args()
    sys.path.insert(0, f"{args.repo}/src")
    from timegraft.backbone_build import REPORT_COLUMNS, age_fit_summary, date_topology
    from timegraft.timetree import TimeTree
    from timegraft.webapi import JsonCache

    nc = {"mode": "report", "probes": 3}
    requery = {}
    for item in args.set:
        key, value = item.split("=", 1)
        if key.startswith("backbone_build.ages.node_check."):
            nc[key.rsplit(".", 1)[1]] = yaml.safe_load(value)
        elif key.startswith("backbone_build.ages.requery."):
            requery[key.rsplit(".", 1)[1]] = yaml.safe_load(value)
    genera = sorted({r["genus"] for r in csv.DictReader(open(Path(args.units) / "representatives.tsv"),
                                                         delimiter="\t")})
    index = {g: int(g[1:]) for g in genera}  # genera are named G0, G1, ...
    gid = {g: 1000 + i for g, i in index.items()}
    sid = {g: 100000 + i for g, i in index.items()}
    fam = {g: 500 + i // 4 for g, i in index.items()}
    order = {g: 300 + i // 16 for g, i in index.items()}
    lineages = {}
    for g in genera:
        if index[g] % 11 == 10:
            continue
        path = ["1", str(order[g]), str(fam[g]), str(gid[g])]
        lineages[str(gid[g])], lineages[str(sid[g])] = path, path + [str(sid[g])]
        lineages[str(fam[g])], lineages[str(order[g])] = path[:3], path[:2]
    lineages["1"] = ["1"]

    def lineage(taxon):
        return lineages.get(str(taxon))

    def depth_age(ids):
        paths = [lineage(i) or ["1"] for i in ids]
        common = 0
        while all(len(p) > common for p in paths) and len({p[common] for p in paths}) == 1:
            common += 1
        anc = paths[0][common - 1]
        base = {1: 200.0, 2: 80.0, 3: 30.0, 4: 10.0}.get(common, 5.0)
        return base * random.Random(f"age:{anc}").uniform(0.8, 1.25), (0 if common == 1 else int(anc))

    def fetch(url, payload=None):
        if args.offline:
            raise RuntimeError(f"offline build asked {url}")
        ids = [int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")]
        if len(ids) == 1:
            i = ids[0]
            g = next((g for g in genera if i in (gid[g], sid[g])), None)
            if g is not None and index[g] % 7 == 6:
                return {"found_ids": [], "remapped_ids": [{"original_id": i, "remapped_id": fam[g]}]}
            return {"found_ids": ids, "precomputed_age": None, "taxon_id": i}
        age, taxon = depth_age(ids)
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon,
                "mrca_ttid": f"tt{taxon or age:.3f}", "time_estimates": "{" + f"{age:.3f}" + "}"}

    # the tree: balanced over the genera in order
    def newick(gs):
        return gs[0] if len(gs) == 1 else f"({newick(gs[:len(gs) // 2])},{newick(gs[len(gs) // 2:])})"

    tree = dendropy.Tree.get(data=newick(genera) + ";", schema="newick", rooting="force-rooted")

    def clade_check(node, ncbi_id):
        clade = {l.taxon.label for l in node.leaf_iter()}
        # whole clades: three unsampled genera per family, inside every taxon that holds the family
        fams = {fam[g] for g in clade}
        members = {g for g in genera if lineage(gid[g]) and str(ncbi_id) in lineage(gid[g])}
        if not members:
            return None
        taxon_fams = {fam[g] for g in members}
        in_clade = len(clade) + 3 * len(fams)
        in_taxon = len(members) + 3 * len(taxon_fams)
        both = len(clade & members) + 3 * len(fams & taxon_fams)
        return {"clade": in_clade, "taxon": in_taxon, "both": both, "missing": (in_clade - both) / in_clade,
                "outside": (in_taxon - both) / in_taxon}

    cache = JsonCache(args.cache)
    ncbi = {g: [gid[g], sid[g]] for g in genera}
    tree, report = date_topology(tree, ncbi, TimeTree(cache, fetch=fetch), per_side=2, node_check=nc,
                              lineage=lineage, clade_check=clade_check, interpolation="even",
                              root_age=300.0, requery=requery or None)
    cache.save()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    tree.write(path=str(out / "backbone.tre"), schema="newick", suppress_rooting=True)
    with open(out / "node_ages.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, REPORT_COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(report)
    (out / "metadata.json").write_text(json.dumps({"ages": age_fit_summary(report)}, indent=1))


if __name__ == "__main__":
    main()
