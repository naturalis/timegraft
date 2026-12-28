"""The same samples measured in several ways, to see what the tree and its weaker parts add (#265).

Used by ``timegraft.sample_pd --modes``. Two choices are crossed, so that ways can be compared on the same taxa and a
difference in what is covered is not taken for one in phylogeny:

- ``taxa``: ``all``, everything of the samples that is in the tree; or ``grafted``, the conservative subset, only what
  is or matches a unit of a genus subtree, without units, and ASVs, that were placed by similarity;
- ``tree``: ``full``, the tree set as it is; ``polytomy``, the same trees with every genus of two units or more turned
  into a polytomy at its own crown age, so that nothing inside a genus is resolved and the tree above is unchanged; or
  ``none``, no tree: the richness of each sample and the Bray-Curtis and Jaccard dissimilarities of each pair.

What was placed inside a genus joins its polytomy, and what was placed on the stem stays there. Bray-Curtis is of shares
of each sample's abundance, as sequencing depth differs, and Jaccard of presence. Without a tree too the samples are of
tips of the tree, as in the other ways: ASVs that match one unit are one tip, and what is not in the tree is left out.
These are therefore not the richness and dissimilarity of the ASV table itself.

Two ways are to be compared replicate by replicate, by the difference between their values on the same one: whether
their 95% intervals overlap does not tell how large that difference is, as both move with the same trees.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from typing import Iterable, Iterator

import dendropy

from timegraft import treeset
from timegraft.replicates import newick, write_rows
from timegraft.subtree import prune

TAXA = ("all", "grafted")
TREES = ("full", "polytomy")
VALUE_COLUMNS = ("metric", "sample", "sample_b", "replicate", "value")
TIP_COLUMNS = ("sample", "unit_id", "abundance")
MODE_COLUMNS = ("taxa", "tree", *treeset.INTERVAL_COLUMNS)
MODE_VALUE_COLUMNS = ("taxa", "tree", *VALUE_COLUMNS)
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


def copied(tree: dendropy.Tree) -> dendropy.Tree:
    """A copy with the same taxa. DendroPy's own makes several nested calls per level, too many for a deep tree."""
    root = tree.seed_node
    new = {root: dendropy.Node(taxon=root.taxon, label=root.label, edge_length=root.edge.length)}
    for node in tree.preorder_node_iter():
        if node is not root:
            new[node] = new[node.parent_node].new_child(taxon=node.taxon, label=node.label, edge_length=node.edge.length)
    out = dendropy.Tree(taxon_namespace=tree.taxon_namespace, seed_node=new[root])
    out.is_rooted = tree.is_rooted
    return out


def tip_rows(samples: Samples) -> list[dict]:
    """The table of the abundance of every tip per sample, with every digit."""
    return [{"sample": s, "unit_id": tip, "abundance": repr(a)} for s, units in sorted(samples.items())
            for tip, a in sorted(units.items())]


def value_rows(metric: str, by_key: dict[tuple, float], replicate: int) -> Iterator[dict]:
    """The rows of a table of values, for one replicate."""
    for key, value in by_key.items():
        yield {"metric": metric, "sample": key[0], "sample_b": "".join(key[1:]), "replicate": replicate, "value": value}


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
    of the genus subtrees and the single units; ``genera`` the grafted units of every genus that the tips can be in.
    ``folder`` gets a folder for every mode with a tree, named like ``grafted_polytomy``, that holds what
    ``timegraft.sample_pd --trees`` writes for other programs: the trees, the tips of the samples and the values."""

    def __init__(self, samples: Samples, grafted: set[str], genera: list[list[str]], measure, folder: Path | None = None):
        self.genera = genera
        self.measure = measure                 # (tree, samples) -> metric -> key -> value
        kept = {s: {u: a for u, a in units.items() if u in grafted} for s, units in samples.items()}
        self.samples = {"all": samples, "grafted": {s: units for s, units in kept.items() if units}}
        self.needed = {u for units in genera for u in units} | {u for units in samples.values() for u in units}
        self.point: dict[tuple, dict] = {}
        self.values: dict[tuple, dict] = defaultdict(lambda: defaultdict(list))
        self.numbers: list[int] = []           # the replicates, in the order of the values
        self.folders = {(t, n): folder / f"{t}_{n}" for t in TAXA if self.samples[t] for n in TREES} if folder else {}
        for (taxa, _), path in self.folders.items():
            write_rows(path / "sample_tips.tsv", tip_rows(self.samples[taxa]), TIP_COLUMNS)

    def add(self, tree: dendropy.Tree, replicate: int | None = None) -> list[dict]:
        """Measures ``tree``, the point tree or a ``replicate``, and gives the rows of the values on a replicate. The
        tree holds at least ``needed`` and is left as it is but for being pruned to that."""
        rows = []
        if replicate is not None:
            self.numbers.append(replicate)
        prune(tree, self.needed)
        flat = flatten(copied(tree), self.genera)
        for taxa, samples in self.samples.items():
            keep = {u for units in samples.values() for u in units}
            for name, source in zip(TREES, (tree, flat)):
                if not keep:
                    continue
                subtree = prune(copied(source), keep)
                if (taxa, name) in self.folders:
                    path = self.folders[taxa, name] / ("point.tre" if replicate is None else "replicates.tre")
                    with open(path, "a") as handle:
                        handle.write(newick(subtree).strip() + "\n")
                for metric, by_key in self.measure(subtree, samples).items():
                    if replicate is None:
                        self.point[taxa, name, metric] = by_key
                    else:
                        for key, value in by_key.items():
                            self.values[taxa, name, metric][key].append(value)
                        rows += [{"taxa": taxa, "tree": name, **r} for r in value_rows(metric, by_key, replicate)]
        return rows

    def summary(self, taxa: str, name: str) -> list[dict]:
        """The rows of one mode with a tree, as in ``diversity.tsv``."""
        out = []
        for (t, n, metric), by_key in self.values.items():
            if (t, n) == (taxa, name):
                point = {k: v for k, v in self.point[t, n, metric].items() if v == v}
                out += treeset.summarise(metric, by_key, point)
        return out

    def write_folders(self) -> None:
        """The tables that go with the trees, once all are measured."""
        for (taxa, name), path in self.folders.items():
            write_rows(path / "diversity.tsv", self.summary(taxa, name), treeset.INTERVAL_COLUMNS)
            write_rows(path / "replicates.tsv.gz",
                       (row for i, r in enumerate(self.numbers) for (t, n, metric), by_key in self.values.items()
                        if (t, n) == (taxa, name)
                        for row in value_rows(metric, {k: v[i] for k, v in by_key.items()}, r)), VALUE_COLUMNS)

    def rows(self) -> list[dict]:
        out = []
        for taxa in TAXA:
            for name in TREES:
                out += [{"taxa": taxa, "tree": name, **r} for r in self.summary(taxa, name)]
            out += [{"taxa": taxa, "tree": "none", **r} for r in without_tree(self.samples[taxa])]
        return out


def for_samples(samples: Samples, in_tree: set[str], unit_placements: list[dict], asv_placements: list[dict],
                representatives: list[dict], measure, folder: Path | None = None) -> Modes:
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
    return Modes(samples, set(grafted), [by_genus[g] for g in sorted(genera_around(keep, anchors, grafted))], measure,
                 folder)


