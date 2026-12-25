"""Gate 1, metric 2c (iii): is the point backbone at the centre of the tree set? (#147) Fails closed.

Usage, from the repository root:

    python data/gates/gate-1/runs/centre_backbone.py RUN --replicates R

For every internal node of the point backbone (``RUN/backbone/backbone.tre``) with an age above 0, its age
(height above the youngest tip) is read in each of the replicate backbones 1 to R
(``RUN/replicates/backbone/<label>.tre``) at the node with the same set of tips. Polytomy resolutions keep
every point node, so each replicate must hold every point clade; a replicate with another set of tips, a
point clade missing, a non-finite or negative age, or a missing or extra replicate fails the check rather than
being estimated around. Per node the median of replicate age over point age is taken, then the median over
nodes. Pass: between 0.95 and 1.05. Exits 1 unless it passes, 2 on wrong usage.
"""
from __future__ import annotations

import argparse
import math
import statistics
import sys
from pathlib import Path

import dendropy


def label(r: int, n: int) -> str:
    return f"{r:0{max(3, len(str(n)))}d}"


class Invalid(Exception):
    pass


def ages(path: Path) -> tuple[frozenset, dict[frozenset, float]]:
    """The tip labels, and the age of every internal node keyed by the labels of its tips."""
    tree = dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True, rooting="force-rooted")
    depth, tips = {}, {}
    for node in tree.preorder_node_iter():
        length = node.edge.length if node.parent_node is not None else 0.0
        if node.parent_node is not None and (length is None or not math.isfinite(length) or length < 0):
            raise Invalid(f"{path.name}: branch length {length!r}")
        depth[node] = (depth[node.parent_node] if node.parent_node else 0.0) + (length or 0.0)
    for node in tree.postorder_node_iter():
        tips[node] = (frozenset([node.taxon.label]) if node.is_leaf()
                      else frozenset().union(*(tips[c] for c in node.child_node_iter())))
    leaves = tips[tree.seed_node]
    if len(leaves) != sum(1 for _ in tree.leaf_node_iter()):
        raise Invalid(f"{path.name}: repeated tip labels")
    top = max(depth[leaf] for leaf in tree.leaf_node_iter())
    return leaves, {tips[n]: top - depth[n] for n in tree.internal_nodes()}


def main(argv: list[str]) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("run", type=Path)
    p.add_argument("--replicates", type=int, required=True)
    a = p.parse_args(argv)
    if a.replicates < 1:
        p.error("R at least 1")
    try:
        leaves, point = ages(a.run / "backbone" / "backbone.tre")
        nodes = {c: age for c, age in point.items() if age > 0}
        if not nodes:
            raise Invalid("no internal node of the point backbone has an age above 0")
        d = a.run / "replicates" / "backbone"
        want = {f"{label(r, a.replicates)}.tre" for r in range(1, a.replicates + 1)}
        have = {q.name for q in d.glob("*.tre")} if d.is_dir() else set()
        if have != want:
            raise Invalid(f"replicate backbones: missing {sorted(want - have)[:5]}, extra {sorted(have - want)[:5]}")
        per_node = {c: [] for c in nodes}
        for name in sorted(want):
            rep_leaves, rep = ages(d / name)
            if rep_leaves != leaves:
                raise Invalid(f"{name}: other tips than the point backbone "
                              f"({len(rep_leaves ^ leaves)} differ)")
            lost = [c for c in nodes if c not in rep]
            if lost:
                raise Invalid(f"{name}: {len(lost)} point clades missing")
            for c, age in nodes.items():
                per_node[c].append(rep[c] / age)
    except (Invalid, OSError) as e:
        print(f"FAIL  {e}")
        print("verdict: fail")
        return 1
    ratios = [statistics.median(v) for v in per_node.values()]
    med = statistics.median(ratios)
    q = statistics.quantiles(ratios, n=4) if len(ratios) > 1 else [med] * 3
    ok = 0.95 <= med <= 1.05
    print(f"nodes: {len(ratios)}  replicates: {a.replicates}")
    print(f"per-node median ratio, quartiles: {q[0]:.4f} {q[1]:.4f} {q[2]:.4f}")
    print(f"median over nodes: {med:.4f} (pass 0.95 to 1.05)")
    print("verdict:", "pass" if ok else "fail")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
