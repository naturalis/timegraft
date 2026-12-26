"""Shared helpers of the benchmark of #56: tables, backbone trees, Faith's PD, rank correlation."""

import csv
import gzip
import math
import random
from pathlib import Path

import dendropy

csv.field_size_limit(10**9)


def read(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, columns=None):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    columns = columns or (list(rows[0]) if rows else [])
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def quantile(values, q):
    values = sorted(values)
    if not values:
        return math.nan
    pos = q * (len(values) - 1)
    lo, hi = math.floor(pos), math.ceil(pos)
    return values[lo] + (values[hi] - values[lo]) * (pos - lo)


def factor(a, b):
    """How far apart two positive numbers are, as a factor of at least 1."""
    return max(a / b, b / a)


class Backbone:
    """A dated tree: the age and the tips of every internal node, and the stem node of every tip."""

    def __init__(self, path):
        self.tree = dendropy.Tree.get(path=str(path), schema="newick", rooting="force-rooted",
                                      preserve_underscores=True)
        self.age, self.tips, self.parent = {}, {}, {}
        self.negative = 0
        for node in self.tree.postorder_node_iter():
            if node.is_leaf():
                self.age[node], self.tips[node] = 0.0, frozenset([node.taxon.label])
            else:
                children = node.child_nodes()
                self.age[node] = max(self.age[c] + (c.edge.length or 0.0) for c in children)
                self.tips[node] = frozenset().union(*(self.tips[c] for c in children))
                self.negative += sum(1 for c in children if (c.edge.length or 0.0) < -1e-9)
            for child in node.child_nodes():
                self.parent[child] = node
        self.leaf = {n.taxon.label: n for n in self.tree.leaf_node_iter()}
        self.by_tips = {self.tips[n]: n for n in self.tree.preorder_internal_node_iter()}

    def stem_age(self, label):
        return self.age[self.parent[self.leaf[label]]]

    def node_ages(self):
        """Age per clade (as its set of tips), internal nodes only."""
        return {tips: self.age[node] for tips, node in self.by_tips.items()}

    def mrca_age(self, labels):
        """Age of the smallest clade that holds all the labels (they must all be in the tree)."""
        labels = set(labels)
        node = self.leaf[next(iter(labels))]
        while not labels <= self.tips[node]:
            node = self.parent[node]
        return self.age[node]

    def smallest_clade_with_company(self, label):
        """The other tips of the smallest clade that holds the tip and at least one other."""
        node = self.parent[self.leaf[label]]
        return self.tips[node] - {label}

    def path_to_root(self, label):
        node = self.parent[self.leaf[label]]
        while node is not None:
            yield node
            node = self.parent.get(node)


def refuse_graft_units(names, what):
    """Stop where a genus is divided into graft units (#151): the analyses of single issues pair genera by name, so they
    would compare a part of the genus with the whole and leave the other parts out. ``evaluate.py`` does not."""
    parts = sorted(n for n in names if "~" in n)
    if parts:
        raise SystemExit(f"{what} has {len(parts)} graft units of divided genera ({', '.join(parts[:3])}), which this "
                         f"analysis cannot compare (#257)")


def rows_by_node(tree, rows):
    """The row of node_ages.tsv (a list, as :func:`read` gives it) of every internal node of its backbone."""
    from timegraft.backbone import names_in_table  # only here: the other parts are used without timegraft installed

    by_name = {r["node"]: r for r in rows}
    out = {n: by_name[name] for n, name in names_in_table(tree, by_name).items() if not n.is_leaf()}
    if len(out) != len(rows):
        raise ValueError(f"node_ages.tsv has {len(rows)} nodes and the backbone {len(out)}")
    return out


def fit_departs(bb, row_of, genus):
    """Whether the fit moved a dated node above ``genus`` from the age of the precedence rule by more than 1%:
    on any node on the path to the root, and at the nearest one TimeTree dated (None without one)."""
    fitted, nearest = False, None
    for node in bb.path_to_root(genus):
        row = row_of.get(node)
        if not row or not row.get("precedence_age") or not row.get("age"):
            continue
        before = float(row["precedence_age"])
        departs = factor(float(row["age"]), before) > 1.01 if before > 0 else False
        if nearest is None and row.get("timetree_age"):
            nearest = departs
        fitted = fitted or departs
    return fitted, nearest


class PDTree:
    """Faith's PD (with the path to the root) of sets of tips, on a tree read once."""

    def __init__(self, path):
        tree = dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True,
                                 rooting="force-rooted")
        self.parent, self.length, self.tip = {}, {}, {}
        for i, node in enumerate(tree.preorder_node_iter()):
            node._i = i
        for node in tree.preorder_node_iter():
            if node.parent_node is not None:
                self.parent[node._i] = node.parent_node._i
                self.length[node._i] = node.edge.length or 0.0
            if node.is_leaf():
                self.tip[node.taxon.label] = node._i
        self.total = sum(self.length.values())

    def pd(self, labels):
        seen, total = set(), 0.0
        for label in labels:
            i = self.tip[label]
            while i in self.parent and i not in seen:
                seen.add(i)
                total += self.length[i]
                i = self.parent[i]
        return total


def spearman(x, y):
    def rank(values):
        order = sorted(range(len(values)), key=values.__getitem__)
        ranks = [0.0] * len(values)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
                j += 1
            for k in range(i, j + 1):
                ranks[order[k]] = (i + j) / 2
            i = j + 1
        return ranks

    a, b = rank(x), rank(y)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    cov = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    va, vb = sum((p - ma) ** 2 for p in a), sum((q - mb) ** 2 for q in b)
    return cov / math.sqrt(va * vb) if va and vb else math.nan


DESIGNS = ("150 units at random", "100 genera, one unit each", "100 genera, five units each")


def draw_designs(units, unit_genus, seed, draws=200):
    """The samples of the three PD designs of metric 6a: ``draws`` samples each, drawn with ``seed`` from
    ``units`` (sorted first, so that the draw does not depend on their order), grouped by ``unit_genus``."""
    units = sorted(units)
    by_genus = {}
    for u in units:
        if u in unit_genus:
            by_genus.setdefault(unit_genus[u], []).append(u)
    r = random.Random(seed)
    names, many = sorted(by_genus), sorted(g for g, us in by_genus.items() if len(us) >= 5)
    return {
        DESIGNS[0]: [r.sample(units, 150) for _ in range(draws)],
        DESIGNS[1]: [[r.choice(by_genus[g]) for g in r.sample(names, 100)] for _ in range(draws)],
        DESIGNS[2]: [[u for g in r.sample(many, 100) for u in r.sample(by_genus[g], 5)] for _ in range(draws)],
    }


def paired_pd(clean, runs, unit_genus, seed, draws):
    """Version 3 of the PD metrics (#104): per design and setting, the mean over replicates of the rank
    correlation of PD between the clean final tree and the final tree of each replicate.

    ``clean`` maps a setting to its clean ``PDTree``; ``runs`` is a list of replicates, each mapping a setting
    to the ``PDTree`` of that replicate. Each replicate's samples are drawn once, from the units in all of
    its trees and in both clean trees, and used for both settings, so that the settings are compared on the
    same samples."""
    out = {arm: {d: [] for d in DESIGNS} for arm in clean}
    for replicate in runs:
        common = set.intersection(*(set(t.tip) for t in list(clean.values()) + list(replicate.values())))
        samples = draw_designs(common, unit_genus, seed, draws)
        for arm, tree in replicate.items():
            for design, sets in samples.items():
                out[arm][design].append(spearman([clean[arm].pd(s) for s in sets], [tree.pd(s) for s in sets]))
    return {arm: {d: sum(v) / len(v) for d, v in per.items()} for arm, per in out.items()}
