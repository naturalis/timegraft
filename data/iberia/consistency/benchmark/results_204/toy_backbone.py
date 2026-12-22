"""A stand-in for ../backbone.py in toy_check.sh: the real ``date_topology`` on a toy tree, with a fake TimeTree.

    python toy_backbone.py --repo REPO --units DIR --otol DIR --cache FILE --out DIR [--set key=value ...]

The tree is a balanced tree of 64 genera G0 to G63, pruned to the genera of ``DIR/representatives.tsv``, so a
subsample keeps the topology of the clean build; each node's ``synth_node`` is its clade in the full tree. Genera
fall in families of four and orders of sixteen. TimeTree replaces the species of every seventh genus by the family,
so that sides get enclosing taxa; every eleventh genus has no lineage. Whole clades (``basis: clade``) count three
unsampled genera per family. Answers go into the real JSON cache. As in the pipeline, with TIMEGRAFT_CACHE_ONLY set a
question the cache cannot answer raises ``webapi.CacheMiss``.

For the toy check: with TOY_FAIL_ONCE=DIR the first single-id question about G3's species ever asked (over all
processes; DIR keeps the mark) fails with HTTP 503, a passing error that is not cached. With TOY_CRASH=FILE a build
whose output folder ends in TOY_CRASH_AT stops after writing backbone.tre, once (FILE keeps the mark).
"""
import argparse
import csv
import json
import os
import random
import sys
from pathlib import Path

import dendropy
import yaml

N = 64


def main():
    ap = argparse.ArgumentParser()
    for a in ("--repo", "--units", "--otol", "--cache", "--out"):
        ap.add_argument(a, required=True)
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args()
    sys.path.insert(0, f"{args.repo}/src")
    from timegraft import webapi
    from timegraft.backbone_build import REPORT_COLUMNS, age_fit_summary, date_topology
    from timegraft.timetree import TimeTree
    from timegraft.webapi import JsonCache

    nc, requery = {"mode": "report", "probes": 3}, {}
    for item in args.set:
        key, value = item.split("=", 1)
        if key.startswith("backbone_build.ages.node_check."):
            nc[key.rsplit(".", 1)[1]] = yaml.safe_load(value)
        elif key.startswith("backbone_build.ages.requery."):
            requery[key.rsplit(".", 1)[1]] = yaml.safe_load(value)
    genera = sorted({r["genus"] for r in csv.DictReader(open(Path(args.units) / "representatives.tsv"),
                                                         delimiter="\t")}, key=lambda g: int(g[1:]))
    every = [f"G{i}" for i in range(N)]
    index = {g: int(g[1:]) for g in every}
    gid = {g: 1000 + i for g, i in index.items()}
    sid = {g: 100000 + i for g, i in index.items()}
    fam = {g: 500 + i // 4 for g, i in index.items()}
    order = {g: 300 + i // 16 for g, i in index.items()}
    lineages = {"1": ["1"]}
    for g in every:
        if index[g] % 11 == 10:
            continue
        path = ["1", str(order[g]), str(fam[g]), str(gid[g])]
        lineages[str(gid[g])], lineages[str(sid[g])] = path, path + [str(sid[g])]
        lineages[str(fam[g])], lineages[str(order[g])] = path[:3], path[:2]

    def lineage(taxon):
        return lineages.get(str(taxon))

    def fetch(url, payload=None):
        if os.environ.get(webapi.CACHE_ONLY, "") not in ("", "0"):  # as webapi.request_json does
            raise webapi.CacheMiss(url)
        ids = [int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")]
        if len(ids) == 1:
            i = ids[0]
            mark = os.environ.get("TOY_FAIL_ONCE")
            if mark and i == sid["G3"] and not (Path(mark) / "failed").exists():
                (Path(mark) / "failed").write_text("1")
                raise webapi.ApiError(503, "toy: service unavailable, once")
            g = next((g for g in every if i in (gid[g], sid[g])), None)
            if g is not None and index[g] % 7 == 6:
                return {"found_ids": [], "remapped_ids": [{"original_id": i, "remapped_id": fam[g]}]}
            return {"found_ids": ids, "precomputed_age": None, "taxon_id": i}
        paths = [lineage(i) or ["1"] for i in ids]
        common = 0
        while all(len(p) > common for p in paths) and len({p[common] for p in paths}) == 1:
            common += 1
        anc = paths[0][common - 1]
        age = {1: 200.0, 2: 80.0, 3: 30.0, 4: 10.0}.get(common, 5.0) * random.Random(f"age:{anc}").uniform(0.8, 1.25)
        taxon = 0 if common == 1 else int(anc)
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon,
                "mrca_ttid": f"tt{taxon or age:.3f}", "time_estimates": "{" + f"{age:.3f}" + "}"}

    def newick(gs):
        return gs[0] if len(gs) == 1 else f"({newick(gs[:len(gs) // 2])},{newick(gs[len(gs) // 2:])})"

    tree = dendropy.Tree.get(data=newick(every) + ";", schema="newick", rooting="force-rooted")
    full = [frozenset(l.taxon.label for l in n.leaf_iter()) for n in tree.preorder_internal_node_iter()]
    tree.retain_taxa_with_labels(genera)
    tree.suppress_unifurcations()

    def synth_of(node):
        clade = {l.taxon.label for l in node.leaf_iter()}
        return min((g for g in full if clade <= g), key=len)

    def clade_check(node, ncbi_id):
        clade = set(synth_of(node)) if not node.is_leaf() else {node.taxon.label}
        fams = {fam[g] for g in clade}
        members = {g for g in every if lineage(gid[g]) and str(ncbi_id) in lineage(gid[g])}
        if not members:
            return None
        taxon_fams = {fam[g] for g in members}
        in_clade, in_taxon = len(clade) + 3 * len(fams), len(members) + 3 * len(taxon_fams)
        both = len(clade & members) + 3 * len(fams & taxon_fams)
        return {"clade": in_clade, "taxon": in_taxon, "both": both, "missing": (in_clade - both) / in_clade,
                "outside": (in_taxon - both) / in_taxon}

    def label(node):
        clade = sorted(synth_of(node), key=lambda g: int(g[1:]))
        return f"mrca{clade[0]}_{clade[-1]}_{len(clade)}"

    cache = JsonCache(args.cache)
    info: dict = {}
    synth_nodes = {n: label(n) for n in tree.preorder_internal_node_iter()}
    try:
        tree, report = date_topology(tree, {g: [gid[g], sid[g]] for g in genera}, TimeTree(cache, fetch=fetch),
                                     per_side=2, node_check=nc, lineage=lineage, clade_check=clade_check,
                                     interpolation="even", root_age=300.0, requery=requery or None,
                                     synth_nodes=synth_nodes, diagnostics=info)
    finally:
        cache.save()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    tree.write(path=str(out / "backbone.tre"), schema="newick", suppress_rooting=True)
    crash = os.environ.get("TOY_CRASH")
    if crash and str(out).endswith(os.environ.get("TOY_CRASH_AT", "-")) and not Path(crash).exists():
        Path(crash).write_text("1")
        sys.exit("toy: stopped after backbone.tre")
    with open(out / "node_ages.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, REPORT_COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(report)
    (out / "genera.tsv").write_text("genus\n" + "".join(f"{g}\n" for g in genera))
    (out / "crown_ages.tsv").write_text("genus\tcrown_age\n")
    (out / "metadata.json").write_text(json.dumps({"ages": {**age_fit_summary(report), "node_check": info}},
                                                  indent=1))


if __name__ == "__main__":
    main()
