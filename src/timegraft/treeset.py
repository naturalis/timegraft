"""Diversity across a tree set (#146): placements replayed on each replicate, metrics per replicate, intervals.

A replicate tree, as ``replicates.assemble`` grafts it, holds the units of the genus subtrees and the single-unit
genera. The units placed after grafting on the point tree (without a usable genus, set aside by screening or by
the root) and the ASVs placed for samples are not in it. :func:`place_replicate` replays those placements on a
replicate tree in the order the point run made them, at the age they would get there:

- ``placed``: joined to the path from the nearest unit (or the common ancestor of the nearest units) at
  (1 - identity) / (2 x rate), with this replicate's rate (``genus_rate``); or, for markers placed without a
  rate, at ``terminal_fraction`` of the anchor's edge;
- ``genus_stem``: joined to the stem of its own genus at a fraction of the way from crown to stem. The point
  tree puts it halfway (``stem_fraction``); with the ``placement_stems`` source on, a replicate draws the
  fraction uniformly, as the point placement says nothing about where along the stem the unit branched off;
- ``matched_ambiguous`` (ASVs): joined to the common ancestor of the units they match, at its age.

:func:`summarise` turns per-replicate metrics into a median and a 95% interval, and :func:`rank_stability` gives,
for each pair of samples, the share of replicates in which one has more PD than the other.
"""

from __future__ import annotations

import math
from collections import defaultdict
from typing import Iterable

import dendropy

from timegraft.diversity import alpha, beta, edge_table
from timegraft.replicates import Draws, Settings

ALPHA_METRICS = ("faith_pd", "mpd", "mpd_abundance")
BETA_METRICS = ("unifrac_unweighted", "unifrac_weighted", "phylosor")
METRIC_COLUMNS = {**{m: ("replicate", "sample", "value") for m in ALPHA_METRICS},
                  **{m: ("replicate", "sample_a", "sample_b", "value") for m in BETA_METRICS}}
INTERVAL_COLUMNS = ("metric", "sample", "sample_b", "point", "median", "lower", "upper", "replicates")
RANK_COLUMNS = ("sample_a", "sample_b", "share_a_greater", "share_b_greater", "replicates")


class _Index:
    """Leaves by label and node ages, kept current as tips are attached (``find_node_with_taxon_label`` scans
    the whole tree each time)."""

    def __init__(self, tree: dendropy.Tree):
        self.tree = tree
        self.leaf = {leaf.taxon.label: leaf for leaf in tree.leaf_node_iter()}

    def age(self, node: dendropy.Node) -> float:
        age = 0.0
        while not node.is_leaf():
            node = node.child_nodes()[0]
            age += node.edge.length or 0.0
        return age

    def mrca(self, labels: list[str]) -> dendropy.Node | None:
        nodes = [self.leaf[label] for label in labels if label in self.leaf]
        if not nodes:
            return None
        if len(nodes) == 1:
            return nodes[0]
        path = []
        node = nodes[0]
        while node is not None:
            path.append(node)
            node = node.parent_node
        rank = {id(n): i for i, n in enumerate(path)}
        deepest = 0
        for node in nodes[1:]:
            while id(node) not in rank:
                node = node.parent_node
            deepest = max(deepest, rank[id(node)])
        return path[deepest]

    def attach(self, label: str, anchor: dendropy.Node, age: float) -> float:
        """As :func:`timegraft.placement.attach`, without its label lookup in the namespace (linear per tip)."""
        taxon = dendropy.Taxon(label=label)
        self.tree.taxon_namespace.add_taxon(taxon)
        tip = dendropy.Node(taxon=taxon)
        self.leaf[label] = tip
        node, node_age = anchor, self.age(anchor)
        if age <= node_age:
            node.add_child(tip)
            tip.edge.length = node_age
            return node_age
        while node.parent_node is not None:
            parent_age = node_age + (node.edge.length or 0.0)
            if age < parent_age:
                parent = node.parent_node
                joint = dendropy.Node()
                parent.remove_child(node)
                parent.add_child(joint)
                joint.edge.length = parent_age - age
                joint.add_child(node)
                node.edge.length = age - node_age
                joint.add_child(tip)
                tip.edge.length = age
                return age
            node, node_age = node.parent_node, parent_age
        node.add_child(tip)
        tip.edge.length = node_age
        return node_age


def genus_units_of(representatives: Iterable[dict]) -> dict[str, list[str]]:
    """The units of each genus, from the representatives the point placement used (``unit_id``, ``genus``):
    a unit placed on its genus's stem joins the stem of all of them that are in the tree by then."""
    out = defaultdict(list)
    for row in representatives:
        out[row["genus"]].append(row["unit_id"])
    return dict(out)


def place_replicate(tree: dendropy.Tree, placements: Iterable[dict], genus_units: dict[str, list[str]],
                    settings: Settings, replicate: int, rate: float | None = None, factor: float = 1.0,
                    height: str = "rate", terminal_fraction: float = 0.5, stem_fraction: float = 0.5,
                    ) -> tuple[list[dict], dict[str, int]]:
    """Replay the point run's placements on one replicate tree, in place (see the module docstring).

    ``placements`` are rows of ``units_placed.tsv`` (``unit_id``, ``status``, ``nearest_units``) or of
    ``placement/placements.tsv`` (``asv_id``, ``status``, ``tip``, ``unit_id``), in the order the point run placed
    them (units by similarity, then units for a genus's stem, then ASVs, as the point run does); ``genus_units`` comes from
:func:`genus_units_of`; ``factor`` is the replicate's rate factor. Returns the draws made and a count per outcome; a placement
    whose anchor is not in the tree is skipped and counted as ``no_anchor``.
    """
    draws = Draws(settings, replicate, "placement")
    index = _Index(tree)
    counts: dict[str, int] = defaultdict(int)
    placements = list(placements)
    # as the point run did: the units, placed by similarity and then on their genus's stem, and only then the
    # ASVs, which may be anchored to any unit placed before them
    units = [r for r in placements if "asv_id" not in r]
    ordered = [r for r in units if r.get("status") != "genus_stem"]
    ordered += [r for r in units if r.get("status") == "genus_stem"]
    ordered += [r for r in placements if "asv_id" in r]
    for row in ordered:
        status = row.get("status")
        if "asv_id" in row:
            label, anchors = row.get("tip") or row["asv_id"], (row.get("unit_id") or "").split(";")
        else:
            label, anchors = row["unit_id"], (row.get("nearest_units") or "").split(";")
        anchors = [a for a in anchors if a]
        if status == "matched" or label in index.leaf:
            continue
        if status == "genus_stem":
            crown = index.mrca(genus_units.get(row.get("genus", ""), []))
            if crown is None or crown.parent_node is None:
                counts["no_anchor"] += 1
                continue
            crown_age = index.age(crown)
            stem_age = crown_age + (crown.edge.length or 0.0)
            fraction = draws.draw("placement_stems", f"{label}:stem", stem_fraction, lambda rng: rng.random())
            index.attach(label, crown, crown_age + fraction * (stem_age - crown_age))
        elif status in ("placed", "matched_ambiguous"):
            anchor = index.mrca(anchors)
            if anchor is None:
                counts["no_anchor"] += 1
                continue
            if status == "matched_ambiguous":
                age = 0.0
            elif height == "rate":
                if not rate:
                    raise ValueError("placement height 'rate' needs a rate")
                age = (1.0 - float(row["identity"])) / (2.0 * rate * factor)
            else:
                age = index.age(anchor) + terminal_fraction * (anchor.edge.length or 0.0)
            index.attach(label, anchor, age)
        else:
            continue
        counts[status] += 1
    return draws.rows, dict(counts)


def metrics(tree: dendropy.Tree, samples: dict[str, dict[str, float]], pairs: bool = True
            ) -> tuple[list[dict], list[dict], dict]:
    """Alpha and (with ``pairs``) beta diversity of ``samples`` on ``tree``, and the units of each sample not in
    it."""
    table, missing = edge_table(tree, samples)
    return alpha(table), beta(table) if pairs else [], missing


def quantile(values: list[float], q: float) -> float:
    """The ``q`` quantile of ``values``, by linear interpolation between order statistics (as numpy's default)."""
    values = sorted(values)
    if not values:
        return math.nan
    position = q * (len(values) - 1)
    low = int(math.floor(position))
    high = min(low + 1, len(values) - 1)
    return values[low] + (values[high] - values[low]) * (position - low)


def summarise(metric: str, by_key: dict[tuple, list[float]], point: dict[tuple, float] | None = None,
              level: float = 0.95) -> list[dict]:
    """Median and central ``level`` interval of each key's values across replicates (NaN values left out)."""
    rows = []
    tail = (1.0 - level) / 2.0
    for key in sorted(by_key):
        values = [v for v in by_key[key] if not math.isnan(v)]
        rows.append({"metric": metric, "sample": key[0], "sample_b": key[1] if len(key) > 1 else "",
                     "point": "" if not point or key not in point else f"{point[key]:.6g}",
                     "median": f"{quantile(values, 0.5):.6g}", "lower": f"{quantile(values, tail):.6g}",
                     "upper": f"{quantile(values, 1.0 - tail):.6g}", "replicates": len(values)})
    return rows


def rank_stability(pd_by_sample: dict[str, dict[int, float]]) -> list[dict]:
    """For each pair of samples, the share of replicates in which each has more PD than the other; values within
    1e-9 relative of each other (rounding in the edge sums) count as ties, in neither share."""
    names = sorted(pd_by_sample)
    rows = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            shared = sorted(set(pd_by_sample[a]) & set(pd_by_sample[b]))
            n = len(shared)
            def tol(r):
                return 1e-9 * max(abs(pd_by_sample[a][r]), abs(pd_by_sample[b][r]))
            greater = sum(pd_by_sample[a][r] - pd_by_sample[b][r] > tol(r) for r in shared)
            smaller = sum(pd_by_sample[b][r] - pd_by_sample[a][r] > tol(r) for r in shared)
            rows.append({"sample_a": a, "sample_b": b,
                         "share_a_greater": f"{greater / n:.4f}" if n else "",
                         "share_b_greater": f"{smaller / n:.4f}" if n else "", "replicates": n})
    return rows
