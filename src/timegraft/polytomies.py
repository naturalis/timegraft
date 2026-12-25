"""Grouping by taxonomy where the synthesis leaves a backbone node unresolved (#199).

The Open Tree synthesis leaves many nodes unresolved, and genera it knows only through an enclosing taxon hang from
whatever node that taxon is. Their stems then have the age of that node, which can be far too old. Where the synthesis
gives no resolution, the taxonomy it is built on is the best topology at hand: here the children of an unresolved node
that belong to one taxon of OTT are joined under a node of their own, before the backbone is dated.

Only nodes with more than two children are touched, and their children are never split, so every clade of the backbone
stays a clade. A child that is a clade itself is grouped only if all its genera in the run belong to the taxon.
"""

from __future__ import annotations

from collections import defaultdict
from typing import NamedTuple

import dendropy
import numpy as np

MODES = ("off", "family", "family_order", "all_ranks")
_RANKS = {"family": ("family",), "family_order": ("family", "order")}


class Group(NamedTuple):
    """The taxon behind a node added to the backbone."""

    rank: str
    ott_id: int
    name: str

    def __str__(self) -> str:
        """As in the column ``synth_node`` of node_ages.tsv, where other nodes have their label in the synthesis."""
        return f"taxonomy_{self.rank}:ott{self.ott_id}:{self.name}"


def normalise_mode(value) -> str:
    """The setting ``backbone_build.polytomies.taxonomy``; YAML 1.1 reads an unquoted ``off`` as False."""
    mode = "off" if value is False or value is None else value
    if mode not in MODES:
        raise ValueError(f"backbone_build.polytomies.taxonomy must be one of {', '.join(MODES)}, not {value!r}")
    return mode


def _usable(rank: str, mode: str) -> bool:
    """Whether taxa of ``rank`` may group genera; ``all_ranks`` takes every rank with a name of its own."""
    return not rank.startswith("no rank") if mode == "all_ranks" else rank in _RANKS[mode]


def group_by_taxonomy(tree: dendropy.Tree, higher: dict[str, list[tuple[int, int | None]]],
                      rank_name: dict[int, tuple[str, str]], mode: str) -> dict[dendropy.Node, Group]:
    """Join the children of every polytomy of ``tree`` that share a taxon, in place; returns the nodes added.

    ``higher`` gives the taxa enclosing each genus, nearest first (as :func:`timegraft.otol_static.lineage` does, or
    :func:`timegraft.reanchor.lineage_from` for a genus that was moved), and ``rank_name`` the rank and name of each.
    A taxon that holds all children of a node adds nothing and gives no node. Where several taxa hold the same
    children, the node is named after the narrowest. Genera without a taxon at the ranks used stay where they are.
    """
    added: dict[dendropy.Node, Group] = {}
    mode = normalise_mode(mode)
    if mode == "off":
        return added
    taxa_of: dict[dendropy.Node, tuple[int, ...]] = {}  # the usable taxa that hold all genera below, nearest first
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            taxa_of[node] = tuple(uid for uid, _ in higher.get(node.taxon.label) or ()
                                  if uid in rank_name and _usable(rank_name[uid][0], mode))
        else:
            first, *rest = node.child_nodes()
            shared = set(taxa_of[first]).intersection(*(taxa_of[c] for c in rest))
            taxa_of[node] = tuple(uid for uid in taxa_of[first] if uid in shared)

    for node in [n for n in tree.preorder_node_iter() if len(n.child_nodes()) > 2]:
        children = node.child_nodes()
        members: dict[int, list[dendropy.Node]] = defaultdict(list)
        for child in children:
            for uid in taxa_of[child]:
                members[uid].append(child)
        depth = {uid: len(taxa_of[c]) - i for c in children for i, uid in enumerate(taxa_of[c])}
        parent = {child: node for child in children}
        # the taxa enclosing one another are nested, so from the widest in, each group moves out of the one before
        seen = set()
        chosen: list[int] = []
        for uid in sorted(members, key=lambda u: (len(members[u]), -depth[u], u)):  # narrowest first
            key = frozenset(members[uid])
            if 1 < len(key) < len(children) and key not in seen:
                seen.add(key)
                chosen.append(uid)
        for uid in sorted(chosen, key=lambda u: (-len(members[u]), u)):
            new = dendropy.Node()
            under = parent[members[uid][0]]
            for child in members[uid]:
                under.remove_child(child)
                new.add_child(child)
                parent[child] = new
            under.add_child(new)
            added[new] = Group(rank_name[uid][0], uid, rank_name[uid][1])
    return added


def node_names(tree: dendropy.Tree, before: dict[dendropy.Node, str]) -> dict[dendropy.Node, str]:
    """Names for the nodes of a grouped ``tree``: those they had ``before`` it, and t<i> for the nodes added.

    A node thus keeps its name, and with it its draws in a tree set, whether or not the option is on.
    """
    out, added = {}, 0
    for node in tree.preorder_node_iter():
        if node in before:
            out[node] = before[node]
        else:
            added += 1
            out[node] = f"t{added}"
    return out


def group_genera(synth, taxonomy, synth_index: dict[dendropy.Node, int], added: dict[dendropy.Node, Group]
                 ) -> dict[dendropy.Node, set[int]]:
    """OTT ids of the genera in the full clade of each added node: what the whole-clade node check (#123) compares
    with TimeTree's taxon, and what :func:`group_richness` counts.

    An added node has no node of the synthesis behind it: the most recent common ancestor of its genera there is the
    unresolved node above it, which holds far more. Its clade is what it joins: the genera in the clades of its
    children, and those of its taxon that hang from the unresolved node outside the clades of any other child. ``synth_index`` maps the nodes of the backbone to those of the synthesis
    (:func:`timegraft.otol_static.synth_nodes`), taken on the tree before or after the grouping.
    """
    if not added:
        return {}
    genus_of, sizes = synth.tip_genera(taxonomy), synth.subtree_sizes()
    out: dict[dendropy.Node, set[int]] = {}
    by_polytomy: dict[dendropy.Node, list[dendropy.Node]] = defaultdict(list)
    for node in added:
        top = node.parent_node
        while top in added:
            top = top.parent_node
        by_polytomy[top].append(node)
    for top, nodes in by_polytomy.items():
        m = synth_index[top]
        stop = m + int(sizes[m])
        owner = np.full(stop - m, -1, dtype=np.int64)  # which child of the unresolved node each tip belongs to
        children = []  # the children as they were before the grouping
        stack = list(top.child_nodes())
        while stack:
            child = stack.pop()
            if child in added:
                stack.extend(child.child_nodes())
                continue
            children.append(child)
            s = synth_index.get(child)
            if s is not None and s != m:
                owner[s - m: s - m + int(sizes[s])] = len(children) - 1
        genera = genus_of[m:stop]
        known = genera >= 0
        pairs = np.unique(np.stack([owner[known], genera[known]]), axis=1)
        inside: dict[int, set[int]] = defaultdict(set)
        for o, g in pairs.T.tolist():
            inside[o].add(g)
        wanted = {added[n].ott_id for n in nodes}
        loose: dict[int, set[int]] = defaultdict(set)  # genera outside every child, by the taxa of the new nodes
        for g in inside.pop(-1, ()):
            uid = int(taxonomy.parent[g])
            while uid >= 0:
                if uid in wanted:
                    loose[uid].add(g)
                uid = int(taxonomy.parent[uid])
        number = {child: i for i, child in enumerate(children)}
        for node in nodes:
            found = set(loose[added[node].ott_id])
            stack = list(node.child_nodes())
            while stack:
                child = stack.pop()
                if child in added:
                    stack.extend(child.child_nodes())
                else:
                    found |= inside.get(number[child], set())
            out[node] = found
    return out


def group_richness(genera: dict[dendropy.Node, set[int]]) -> dict[dendropy.Node, int]:
    """Number of genera in the full clade of each added node (:func:`group_genera`), for the pure-birth
    interpolation (#16); at least the genera of the run below it, some of which the synthesis may not hold.

    It depends on the run: a clade of the synthesis counts whole only where it is a child of the unresolved node in
    the backbone, so where the run samples it.
    """
    return {node: max(len(found), len(node.leaf_nodes())) for node, found in genera.items()}
