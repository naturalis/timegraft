"""Dating backbone nodes by matching a dated reference tree, node by node (#118, step 3 of #108).

The backbone is dated from TimeTree's ``mrca`` answers, which come from TimeTree's own tree; #108 checks after
the fact whether an answer dates the node that was asked about. With a copy of a TimeTree tree that check is
not needed: a backbone node is dated by the node of the reference tree that holds the same genera.

The reference is one or two Newick trees with branch lengths in Ma and species (or genus) names as tips, such
as the TimeTree of Life of Hedges et al. (2015): its *unsmoothed* tree holds TimeTree's summary time per node,
its *smoothed* tree the times after smoothing to an ultrametric tree, which correspond to an answer's ``age``
and ``adjusted_age``. Tips are read as genera by the first word of their name.

**Matching.** Only genera of the run that the reference holds count (the *covered* genera), and of those only
the genera that are monophyletic in the reference among the covered genera: a genus scattered over the
reference (a paraphyletic genus, or a homonym in another kingdom) would make every node around it look wrong.
A genus held as a group but far from where the backbone puts it (a homonym that the reference holds only in
the other kingdom, such as the orchid *Liparis* for the snailfish *Liparis*) is left out too, by
:meth:`Reference.screen`.
A backbone node is then

- ``matched`` when the covered genera of at least two of its children are present, and their common ancestor in
  the reference holds no other covered genus: the reference has a node with the same content, up to genera it
  lacks. Its time is the time of that node.
- ``unresolved`` when that common ancestor holds other covered genera, but is a polytomy of which the node's
  genera make up whole children: the reference does not resolve the node.
- ``conflict`` when the common ancestor holds other covered genera otherwise: the trees disagree.
- ``untestable`` when fewer than two children have a covered genus: the reference cannot tell this node from a
  node below it.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import dendropy

OUTCOMES = ("matched", "unresolved", "conflict", "untestable")
MISPLACED_FACTOR = 3.0   # a genus that makes its backbone relatives' common ancestor this much older is left out
MISPLACED_RELATIVES = 3  # usable relatives in the backbone to compare a genus with


def genus_of_label(label: str) -> str:
    """The genus of a tip label: its first word (``Homo_sapiens``, ``'Homo sapiens'``, ``Homo``)."""
    return label.strip().strip("'\"").replace(" ", "_").split("_")[0]


@dataclass
class _Tree:
    """A reference tree reduced to what matching needs: per node its parent, depth, time, and covered genera."""
    parent: list[int]
    depth: list[int]
    time: list[float]
    mask: list[int]                       # covered genera below the node, as bits
    children: list[list[int]]
    genus_node: dict[int, int]            # per monophyletic genus (bit index), the common ancestor of its tips
    scattered: set[int] = field(default_factory=set)
    usable: int = 0                       # the monophyletic genera, as bits
    misplaced: set[int] = field(default_factory=set)

    def lca(self, a: int, b: int) -> int:
        while self.depth[a] > self.depth[b]:
            a = self.parent[a]
        while self.depth[b] > self.depth[a]:
            b = self.parent[b]
        while a != b:
            a, b = self.parent[a], self.parent[b]
        return a


def _reduce(tree: dendropy.Tree, index: dict[str, int]) -> _Tree:
    """The reference tree as arrays, with node times from the tips (branch lengths in Ma; tips at 0)."""
    nodes = list(tree.preorder_node_iter())
    pos = {n: i for i, n in enumerate(nodes)}
    parent = [pos[n.parent_node] if n.parent_node is not None else -1 for n in nodes]
    depth = [0] * len(nodes)
    for i, n in enumerate(nodes):
        if parent[i] >= 0:
            depth[i] = depth[parent[i]] + 1
    children = [[pos[c] for c in n.child_node_iter()] for n in nodes]
    time = [0.0] * len(nodes)
    mask = [0] * len(nodes)
    tips_of: dict[int, list[int]] = {}
    for i in range(len(nodes) - 1, -1, -1):  # children before parents
        n = nodes[i]
        if n.is_leaf():
            g = index.get(genus_of_label(n.taxon.label if n.taxon else n.label or ""))
            if g is not None:
                mask[i] = 1 << g
                tips_of.setdefault(g, []).append(i)
            continue
        # the time of a node is its distance to a tip: with tips at 0 and branch lengths as differences of node
        # times, every path gives the same, even where an unsmoothed tree has negative branch lengths
        c = children[i][0]
        time[i] = time[c] + float(nodes[c].edge.length or 0.0)
        for c in children[i]:
            mask[i] |= mask[c]
    ref = _Tree(parent, depth, time, mask, children, {})
    for g, tips in tips_of.items():
        anc = tips[0]
        for t in tips[1:]:
            anc = ref.lca(anc, t)
        if mask[anc] == 1 << g:
            ref.genus_node[g] = anc
            ref.usable |= 1 << g
        else:
            ref.scattered.add(g)
    return ref


class Reference:
    """A dated reference tree (and optionally its smoothed version) to match backbone nodes against."""

    def __init__(self, genera, raw: dendropy.Tree, adjusted: dendropy.Tree | None = None, name: str = ""):
        self.genera = sorted(set(genera))
        self.index = {g: i for i, g in enumerate(self.genera)}
        self.name = name
        self.raw = _reduce(raw, self.index)
        self.adjusted = _reduce(adjusted, self.index) if adjusted is not None else None

    @classmethod
    def from_files(cls, genera, raw: str | Path, adjusted: str | Path | None = None) -> "Reference":
        read = lambda p: dendropy.Tree.get(path=str(p), schema="newick", preserve_underscores=True,
                                          rooting="force-rooted", suppress_internal_node_taxa=True,
                                          suppress_leaf_node_taxa=True)  # tips repeat in TTOL 2015
        return cls(genera, read(raw), read(adjusted) if adjusted else None, name=Path(raw).name)

    def screen(self, backbone: dendropy.Tree, factor: float = MISPLACED_FACTOR, relatives: int = MISPLACED_RELATIVES):
        """Leave out genera the reference places far from where ``backbone`` (genus tips) puts them.

        For each usable genus, its nearest relatives in the backbone are the usable genera of the smallest
        backbone node that holds at least ``relatives`` of them besides the genus. The genus is *misplaced*
        when, in the reference, adding it to those relatives makes their common ancestor more than ``factor``
        times older: the reference puts it outside their group by far, as for a homonym. A genuine difference
        between the trees moves a genus a few nodes, not that far. Two cases are kept whatever the ages: a
        genus whose backbone node matches the reference by content (the reference's common ancestor of that
        node's usable genera holds no other usable genus), since the genus then sits where the backbone puts
        it, however old the node; and a genus with fewer than ``relatives`` usable relatives in the whole
        backbone, which has nothing to be compared with. Misplaced genera are recorded (:meth:`misplaced`) and
        left out of the matching, in the smoothed tree too.
        """
        tree = self.raw
        covered: dict = {}
        for node in backbone.postorder_node_iter():
            if node.is_leaf():
                i = self.index.get(node.taxon.label)
                covered[node] = {i} if i is not None and i in tree.genus_node else set()
            else:
                covered[node] = set().union(*(covered[c] for c in node.child_node_iter()))

        def lca(genera):
            anc = None
            for g in genera:
                n = tree.genus_node[g]
                anc = n if anc is None else tree.lca(anc, n)
            return anc

        out = set()
        for leaf in backbone.leaf_node_iter():
            i = self.index.get(leaf.taxon.label)
            if i is None or i not in tree.genus_node:
                continue
            node = leaf
            while node.parent_node is not None and len(covered[node] - {i}) < relatives:
                node = node.parent_node
            rel = covered[node] - {i}
            if len(rel) < relatives:
                continue
            whole = 0
            for g in covered[node]:
                whole |= 1 << g
            if tree.mask[lca(covered[node])] & tree.usable == whole:  # where the backbone puts it, by content
                continue
            base = tree.time[lca(rel)]
            if tree.time[lca(rel | {i})] > factor * max(base, 1e-9):
                out.add(i)
        for t in (self.raw, self.adjusted):
            if t is None:
                continue
            for i in out:
                t.genus_node.pop(i, None)
                t.usable &= ~(1 << i)
            t.misplaced = set(out)
        return {self.genera[i] for i in out}

    def misplaced(self) -> set[str]:
        """The genera :meth:`screen` left out."""
        return {self.genera[i] for i in self.raw.misplaced}

    def usable(self, tree: _Tree | None = None) -> set[str]:
        """The genera of the run the reference holds as a monophyletic group."""
        tree = tree or self.raw
        return {self.genera[g] for g in tree.genus_node}

    def scattered(self, tree: _Tree | None = None) -> set[str]:
        """The genera of the run the reference holds, but not as a group: left out of the matching."""
        tree = tree or self.raw
        return {self.genera[g] for g in tree.scattered}

    def match(self, sides: list[set[str]], tree: _Tree | None = None, universe: int | None = None) -> dict:
        """Match a backbone node, given the genera of each of its children.

        ``universe`` is the set of genera (as bits) that count, by default the genera ``tree`` holds as
        groups; :meth:`date` passes the raw tree's to the smoothed tree, so both compare the same genera.
        Returns ``outcome`` (one of :data:`OUTCOMES`), ``time`` (for ``matched``), ``covered`` (the node's
        genera the reference could use) and ``reference_genera`` (the covered genera of the run in the
        reference's common ancestor of them).
        """
        tree = tree or self.raw
        universe = tree.usable if universe is None else universe
        masks = []
        for side in sides:
            m = 0
            for g in side:
                i = self.index.get(g)
                if i is not None and universe >> i & 1:
                    m |= 1 << i
            if m:
                masks.append(m)
        want = 0
        for m in masks:
            want |= m
        covered = bin(want).count("1")
        if len(masks) < 2:
            return {"outcome": "untestable", "time": None, "covered": covered, "reference_genera": ""}
        anc = None
        for i in range(want.bit_length()):
            if want >> i & 1:
                node = tree.genus_node.get(i)
                if node is None:  # counted, but not a group in this tree (the smoothed one): no node to date
                    return {"outcome": "conflict", "time": None, "covered": covered, "reference_genera": ""}
                anc = node if anc is None else tree.lca(anc, node)
        held = tree.mask[anc] & universe
        result = {"time": None, "covered": covered, "reference_genera": bin(held).count("1")}
        if held == want:
            return {**result, "outcome": "matched", "time": tree.time[anc]}
        # a polytomy of which the node's genera make up whole children does not resolve the node
        whole = all(tree.mask[c] & universe & want in (0, tree.mask[c] & universe) for c in tree.children[anc])
        return {**result, "outcome": "unresolved" if len(tree.children[anc]) > 2 and whole else "conflict"}

    def date(self, sides: list[set[str]]) -> dict:
        """:meth:`match` on the raw tree, with the adjusted time of the same node from the smoothed tree where
        that tree is given and matches too (``adjusted_time``). The smoothed tree is compared on the raw tree's
        genera, so that resolving a polytomy cannot change which genera count, and its match has to cover the
        same genera."""
        result = self.match(sides)
        result["adjusted_time"] = None
        if result["outcome"] == "matched" and self.adjusted is not None:
            other = self.match(sides, self.adjusted, universe=self.raw.usable)
            if other["outcome"] == "matched" and other["covered"] == result["covered"]:
                result["adjusted_time"] = other["time"]
        return result
