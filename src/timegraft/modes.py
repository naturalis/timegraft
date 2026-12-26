"""The same samples measured in several ways, to see what the tree and its weaker parts add (#265).

Used by ``timegraft.sample_pd --modes``. Two choices are crossed, so that ways can be compared on the same taxa and a
difference in what is covered is not taken for one in phylogeny:

- ``taxa``: ``all``, everything of the samples that is in the tree; or ``grafted``, the conservative subset, only what
  is or matches a unit of a genus subtree, without units, and ASVs, that were placed by similarity;
- ``tree``: ``full``, the tree set as it is; ``polytomy``, the same trees with every genus of two units or more turned
  into a polytomy at its own crown age, so that nothing inside a genus is resolved and the tree above is unchanged; or
  ``none``, no tree: the richness of each sample and the Bray-Curtis and Jaccard dissimilarities of each pair.

What was placed inside a genus joins its polytomy, and what was placed on the stem stays there. Bray-Curtis is of shares
of each sample's abundance, as sequencing depth differs, and Jaccard of presence.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations
from typing import Iterable

import dendropy

from timegraft import treeset
from timegraft.subtree import prune

TAXA = ("all", "grafted")
MODE_COLUMNS = ("taxa", "tree", *treeset.INTERVAL_COLUMNS)
Samples = dict[str, dict[str, float]]


def genera_around(names: Iterable[str], anchors: dict[str, list[str]], genus_of: dict[str, str]) -> set[str]:
    """The genera whose subtrees any of the tips ``names`` can be in, on any replicate. A placed tip joins the path from
    its ``anchors`` to the root, and an anchor may be a placed tip itself."""
    found, seen, todo = set(), set(), list(names)
    while todo:
        name = todo.pop()
        if name in seen:
            continue
        seen.add(name)
        if name in genus_of:
            found.add(genus_of[name])
        todo += anchors.get(name, [])
    return found


def flatten(tree: dendropy.Tree, genera: Iterable[list[str]]) -> dendropy.Tree:
    """``tree``, whose tips are equally old, with everything below the common ancestor of each list of units hanging
    from that ancestor directly, in place."""
    leaf_of = {leaf.taxon.label: leaf for leaf in tree.leaf_node_iter()}
    depth: dict[dendropy.Node, float] = {}
    for node in tree.preorder_node_iter():
        depth[node] = depth.get(node.parent_node, 0.0) + (node.edge.length or 0.0)
    for units in genera:
        if len(units) < 2:
            continue
        line = [leaf_of[units[0]]]
        while line[-1].parent_node is not None:
            line.append(line[-1].parent_node)
        above = {node: i for i, node in enumerate(line)}
        top, seen = 0, set()
        for unit in units[1:]:
            node = leaf_of[unit]
            while node not in above and node not in seen:
                seen.add(node)
                node = node.parent_node
            top = max(top, above.get(node, 0))
        crown = line[top]
        below = crown.leaf_nodes()
        for child in crown.child_nodes():
            crown.remove_child(child)
        for leaf in below:
            if leaf.parent_node is not None:
                leaf.parent_node.remove_child(leaf)
            crown.add_child(leaf)
            leaf.edge.length = depth[leaf] - depth[crown]
    return tree


def without_tree(samples: Samples) -> list[dict]:
    """Rows with the richness of every sample and the dissimilarity of every pair, by the tips they have."""
    rows = [("richness", s, "", float(len(units))) for s, units in sorted(samples.items())]
    shares = {s: {u: a / sum(units.values()) for u, a in units.items()} for s, units in samples.items()}
    for a, b in combinations(sorted(samples), 2):
        both = shares[a].keys() & shares[b].keys()
        rows.append(("bray_curtis", a, b, 1.0 - sum(min(shares[a][u], shares[b][u]) for u in both)))
        rows.append(("jaccard", a, b, 1.0 - len(both) / len(shares[a].keys() | shares[b].keys())))
    return [{"metric": m, "sample": a, "sample_b": b, "point": f"{max(value, 0.0):.6g}", "median": "", "lower": "",
             "upper": "", "replicates": ""} for m, a, b, value in sorted(rows)]


class Modes:
    """The measures of ``samples`` (abundance per tip) in every mode, gathered tree by tree. ``grafted`` are the units
    of the genus subtrees and the single units; ``genera`` the grafted units of every genus that the tips can be in."""

    def __init__(self, samples: Samples, grafted: set[str], genera: list[list[str]], measure):
        self.genera = genera
        self.measure = measure                 # (tree, samples) -> metric -> key -> value
        kept = {s: {u: a for u, a in units.items() if u in grafted} for s, units in samples.items()}
        self.samples = {"all": samples, "grafted": {s: units for s, units in kept.items() if units}}
        self.needed = {u for units in genera for u in units} | {u for units in samples.values() for u in units}
        self.point: dict[tuple, dict] = {}
        self.values: dict[tuple, dict] = defaultdict(lambda: defaultdict(list))

    def add(self, tree: dendropy.Tree, point: bool = False) -> None:
        """Measures ``tree``, which holds at least ``needed`` and is left as it is but for being pruned to that."""
        prune(tree, self.needed)
        flat = flatten(tree.clone(depth=1), self.genera)
        for taxa, samples in self.samples.items():
            keep = {u for units in samples.values() for u in units}
            for name, source in (("full", tree), ("polytomy", flat)):
                if not keep:
                    continue
                for metric, by_key in self.measure(prune(source.clone(depth=1), keep), samples).items():
                    if point:
                        self.point[taxa, name, metric] = by_key
                    else:
                        for key, value in by_key.items():
                            self.values[taxa, name, metric][key].append(value)

    def rows(self) -> list[dict]:
        out = []
        for taxa in TAXA:
            for name in ("full", "polytomy"):
                for (t, n, metric), by_key in self.values.items():
                    if (t, n) == (taxa, name):
                        point = {k: v for k, v in self.point[t, n, metric].items() if v == v}
                        out += [{"taxa": taxa, "tree": name, **r} for r in treeset.summarise(metric, by_key, point)]
            out += [{"taxa": taxa, "tree": "none", **r} for r in without_tree(self.samples[taxa])]
        return out


def for_samples(samples: Samples, in_tree: set[str], unit_placements: list[dict], asv_placements: list[dict],
                representatives: list[dict], measure) -> Modes:
    """The :class:`Modes` of ``samples`` on a run, from its tables of placed units and representatives."""
    placed = {r["unit_id"] for r in unit_placements}
    grafted = {r["unit_id"]: r["genus"] for r in representatives
               if r["unit_id"] in in_tree and r["unit_id"] not in placed}
    by_genus: dict[str, list[str]] = defaultdict(list)
    for unit, genus in grafted.items():
        by_genus[genus].append(unit)
    anchors = {r["unit_id"]: [u for u in r["nearest_units"].split(";") if u] for r in unit_placements}
    anchors |= {r["asv_id"]: r["unit_id"].split(";") for r in asv_placements if r["status"] != "matched"}
    keep = {u for units in samples.values() for u in units}
    return Modes(samples, set(grafted), [by_genus[g] for g in sorted(genera_around(keep, anchors, grafted))], measure)


