"""Known-answer test of #199, step 3: are the backbones with the option closer to the uncollapsed one?

    python score_known_199.py --backbone A0/backbone --work WORK --taxonomy taxonomy.tsv [--modes family ...]

Reads the backbones of ``run_known_199.sh`` (``WORK/seed_<s>/off`` and ``WORK/seed_<s>/<mode>``) and judges rule 5 of
``GATE.md`` for each value. Writes ``known_199_seeds.tsv`` and ``known_199.tsv`` in ``WORK`` and exits with 1 if no
value passes.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from statistics import median

import dendropy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "src"))

from timegraft.otol_static import Taxonomy, lineage  # noqa: E402
from timegraft.polytomies import MODES, _usable  # noqa: E402
from timegraft.seqio import read_tsv, write_tsv  # noqa: E402

BETTER, COMPATIBLE = 0.8, 0.9
SEED_COLUMNS = ("mode", "seed", "collapsed", "affected_genera", "genera_new_parent", "error_off", "error_on", "better",
                "created", "compatible", "contradicted", "created_elsewhere", "collapsed_taxa", "recovered")
COLUMNS = ("mode", "seeds", "seeds_better", "created", "compatible", "share_compatible", "contradicted",
           "created_elsewhere", "collapsed", "collapsed_taxa", "recovered", "verdict")


class Backbone:
    """A built backbone: the clade of every node by its name in node_ages.tsv, and stem and parent clade per genus."""

    def __init__(self, folder: Path):
        tree = dendropy.Tree.get(path=folder / "backbone.tre", schema="newick", rooting="force-rooted",
                                 preserve_underscores=True)
        rows = read_tsv(folder / "node_ages.tsv")
        nodes = list(tree.preorder_internal_node_iter())
        if len(rows) != len(nodes):
            raise SystemExit(f"{folder}: {len(rows)} rows for {len(nodes)} nodes")
        below = {n: frozenset(t.taxon.label for t in n.leaf_iter()) for n in nodes}
        name = {n: r["node"] for n, r in zip(nodes, rows)}
        for n, r in zip(nodes, rows):
            if len(below[n]) != int(r["n_genera"]):
                raise SystemExit(f"{folder}: row {r['node']} is not the node at its place in the tree")
        self.clade = {name[n]: below[n] for n in nodes}
        self.parent = {r["node"]: r["parent"] for r in rows}
        self.stem = {t.taxon.label: float(t.edge.length) for t in tree.leaf_node_iter()}
        self.above = {t.taxon.label: name[t.parent_node] for t in tree.leaf_node_iter()}

    def unresolved(self, node: str) -> str:
        """The node of the synthesis that an added node (``t<i>``) resolves."""
        while node.startswith("t"):
            node = self.parent[node]
        return node


def contradicts(clade: frozenset, others) -> bool:
    return any(clade & o and clade - o and o - clade for o in others)


def score(truth: Backbone, off: Backbone, on: Backbone, collapsed: list[dict], taxa: set[frozenset]) -> dict:
    drawn = {r["node"] for r in collapsed}
    affected = sorted(g for g, node in truth.above.items() if node in drawn)
    for arm in (off, on):
        if set(arm.stem) != set(truth.stem):
            raise SystemExit("a genus is missing from a backbone, or new in it")

    def error(arm: Backbone) -> float:
        return median(abs(math.log(arm.stem[g] / truth.stem[g])) for g in affected)

    clades = set(truth.clade.values())
    lost = {truth.clade[n] for n in drawn}
    fell_to = {truth.clade[r["falls_to"]] for r in collapsed}
    added = [n for n in on.clade if n.startswith("t")]
    here = [n for n in added if on.clade[on.unresolved(n)] in fell_to]
    wrong = [n for n in here if contradicts(on.clade[n], clades)]
    off_error, on_error = error(off), error(on)
    return {"collapsed": len(drawn), "affected_genera": len(affected),
            "genera_new_parent": sum(on.above[g].startswith("t") for g in affected), "error_off": off_error,
            "error_on": on_error, "better": int(on_error < off_error), "created": len(here),
            "compatible": len(here) - len(wrong), "contradicted": len(wrong),
            "created_elsewhere": len(added) - len(here), "collapsed_taxa": len(lost & taxa),
            "recovered": len(lost & {on.clade[n] for n in added})}


def taxa_of(taxonomy: Taxonomy, genera, mode: str) -> set[frozenset]:
    """The genera of the run in every taxon the value ``mode`` may group by."""
    held: dict[int, set[str]] = {}
    for genus in genera:
        for uid, _ in lineage(taxonomy, genus):
            if uid in taxonomy.rank_name and _usable(taxonomy.rank_name[uid][0], mode):
                held.setdefault(uid, set()).add(genus)
    return {frozenset(g) for g in held.values()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--backbone", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--taxonomy", type=Path, required=True)
    ap.add_argument("--modes", nargs="+", default=[m for m in MODES if m != "off"])
    ap.add_argument("--seeds", type=int, default=10)
    args = ap.parse_args()
    truth = Backbone(args.backbone)
    settings = json.loads((args.backbone / "metadata.json").read_text())
    taxonomy = Taxonomy(args.taxonomy, set(truth.stem), context=settings.get("context"))
    folders = [args.work / f"seed_{s:02d}" for s in range(1, args.seeds + 1)]
    per_seed, summary = [], []
    for mode in args.modes:
        taxa, found = taxa_of(taxonomy, truth.stem, mode), []
        for seed, folder in enumerate(folders, 1):
            row = score(truth, Backbone(folder / "off"), Backbone(folder / mode), read_tsv(folder / "collapsed.tsv"),
                        taxa)
            found.append({"mode": mode, "seed": seed, **row})
        total = {k: sum(r[k] for r in found) for k in ("better", "created", "compatible", "contradicted",
                                                       "created_elsewhere", "collapsed", "collapsed_taxa", "recovered")}
        share = total["compatible"] / total["created"] if total["created"] else 0.0
        # nothing created is nothing tested, which is no pass (review of #258)
        verdict = "pass" if total["better"] >= math.ceil(BETTER * len(found)) and share >= COMPATIBLE else "fail"
        verdict = verdict if total["created"] else "inconclusive"
        summary.append({**total, "mode": mode, "seeds": len(found), "seeds_better": total["better"],
                        "share_compatible": f"{share:.4f}", "verdict": verdict})
        per_seed += [{**r, "error_off": f"{r['error_off']:.4f}", "error_on": f"{r['error_on']:.4f}"} for r in found]
    write_tsv(args.work / "known_199_seeds.tsv", per_seed, SEED_COLUMNS)
    write_tsv(args.work / "known_199.tsv", summary, COLUMNS)
    for row in summary:
        print("  ".join(f"{k}={row[k]}" for k in COLUMNS))
    return 0 if any(r["verdict"] == "pass" for r in summary) else 1


if __name__ == "__main__":
    sys.exit(main())
