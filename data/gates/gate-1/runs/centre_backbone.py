"""Gate 1, metric 2c (iii): is the point backbone at the centre of the tree set? (#147)

Usage, from the repository root:

    python data/gates/gate-1/runs/centre_backbone.py RUN

For every internal node of the point backbone (``RUN/backbone/backbone.tre``), its age (height above the tips)
is found in each replicate backbone (``RUN/replicates/backbone/*.tre``) as the age of the most recent common
ancestor of the same tips; polytomy resolutions keep every point node, so that ancestor is the node itself. Per
node the median of replicate age over point age is taken, then the median over nodes. Pass: between 0.95 and
1.05. Nodes of age 0 are left out. Prints the count of nodes and replicates, the quartiles of the per-node
ratios and the verdict; exits 1 unless it passes.
"""
from __future__ import annotations

import statistics
import sys
from pathlib import Path

import dendropy


def read(path: Path, taxa: dendropy.TaxonNamespace) -> dendropy.Tree:
    return dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True,
                             rooting="force-rooted", taxon_namespace=taxa)


def heights(tree: dendropy.Tree) -> dict[frozenset, float]:
    """Age of every internal node, keyed by the labels of its tips (tips at the youngest tip's level)."""
    depth = {}
    for node in tree.preorder_node_iter():
        depth[node] = (depth[node.parent_node] if node.parent_node else 0.0) + (node.edge.length or 0.0)
    top = max(depth[leaf] for leaf in tree.leaf_node_iter())
    tips = {}
    for node in tree.postorder_node_iter():
        tips[node] = (frozenset([node.taxon.label]) if node.is_leaf()
                      else frozenset().union(*(tips[c] for c in node.child_node_iter())))
    return {tips[n]: top - depth[n] for n in tree.internal_nodes()}


def mrca_age(rep: dict[frozenset, float], clade: frozenset) -> float:
    """The age of the smallest clade of the replicate that holds every tip of ``clade``."""
    best = None
    for tips, age in rep.items():
        if clade <= tips and (best is None or len(tips) < len(best[0])):
            best = (tips, age)
    return best[1]


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    run = Path(argv[0])
    taxa = dendropy.TaxonNamespace()
    point = heights(read(run / "backbone" / "backbone.tre", taxa))
    reps = [heights(read(p, taxa)) for p in sorted((run / "replicates" / "backbone").glob("*.tre"))]
    if not reps:
        print("FAIL  no replicate backbones")
        return 1
    ratios = []
    for clade, age in point.items():
        if age <= 0:
            continue
        ratios.append(statistics.median((rep[clade] if clade in rep else mrca_age(rep, clade)) / age
                                        for rep in reps))
    med = statistics.median(ratios)
    q = statistics.quantiles(ratios, n=4) if len(ratios) > 1 else [med, med, med]
    ok = 0.95 <= med <= 1.05
    print(f"nodes: {len(ratios)}  replicates: {len(reps)}")
    print(f"per-node median ratio, quartiles: {q[0]:.4f} {q[1]:.4f} {q[2]:.4f}")
    print(f"median over nodes: {med:.4f} (pass 0.95 to 1.05)")
    print("verdict:", "pass" if ok else "fail")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
