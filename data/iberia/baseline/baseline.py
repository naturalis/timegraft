"""Polytomy comparison (#135): what genus-level subtrees add over simpler trees built from the same run.

Builds, from the backbone and the genus subtrees of a run, a ladder of trees that differ only inside genera:

- ``timegraft``: the backbone with each genus's barcode subtree, as in ``timegraft.tre``;
- ``B0``: one tip per genus, at the present, on the genus's stem (the genus list alone);
- ``B1``: the genus's units as a star at the genus crown age (crown depth, no barcode structure);
- ``B2``: random pure-birth topologies at the same crown age, a set of ``--replicates`` trees;
- ``B1h``, beyond the ladder of the issue: the star at half the stem age, with no crown age from barcodes or
  TimeTree at all, as megatree tools attach a genus without a known crown (V.PhyloMaker's scenario 2 puts
  added species at half the genus's branch).

Single-unit genera are a tip on their stem in every tree. The trees hold the units of genus subtrees and
single-unit genera; units set aside by screening or in the genus stage, and units without a genus, are left
out, because a genus-level tree has no place for them (see README.md).

On the same samples for every tree (the designs of gate version 3, #104, and the extra designs below) it
reports:

1. the share of Faith's PD inside genus crowns, by units per genus (``crown_share.tsv``);
2. rank correlations of Faith's PD, MPD, unweighted and weighted UniFrac and PhyloSor between timegraft and
   B0, B1, B1h and B2 (``correlations.tsv``);
3. the same within single congener-rich genera (``within_genus.tsv``, ``within_genus_summary.tsv``).

Usage, from the repository root:

    python data/iberia/baseline/baseline.py data/iberia/iberia-reference.tar.gz data/iberia/baseline/results

RUN is a run archive (``.tar.gz``) or an unpacked output folder. ``--check`` also compares the rebuilt
timegraft tree with the run's ``timegraft.tre`` and the vectorised metrics with ``timegraft.diversity``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import random
import sys
import tarfile
import time
from pathlib import Path

import dendropy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "consistency" / "benchmark"))
from benchlib import DESIGNS, draw_designs  # noqa: E402  (gate version 3 designs, #104)

csv.field_size_limit(10**9)

SEED = 6                 # the seed of the downstream PD metrics of the gate (evaluate.py)
ALPHA_DRAWS = 1000       # samples per design for alpha metrics, as gate version 3
BETA_DRAWS = 200         # of those, the first 200 for pairwise metrics (19,900 pairs)
WITHIN_MIN_UNITS = 50    # genera this large for the within-genus design
WITHIN_SIZE = 10         # units per within-genus sample
WITHIN_DRAWS = 100       # samples per genus (beta on the first 50)
WITHIN_BETA = 50

EXTRA = ("100 genera, two units each", "100 genera, twenty units each")
BY_UNITS = {  # design per number of units per genus, for the crown share
    1: DESIGNS[1], 2: EXTRA[0], 5: DESIGNS[2], 20: EXTRA[1],
}
ALPHA = ("faith_pd", "mpd")
BETA = ("unifrac_unweighted", "unifrac_weighted", "phylosor")


# ---------------------------------------------------------------------------------------------- inputs


class Run:
    """The files of a run, from an archive or a folder."""

    def __init__(self, path: Path):
        self.path = path
        if path.is_dir():
            self._files = None
        else:
            with tarfile.open(path) as tar:
                self._files = {m.name.lstrip("./"): tar.extractfile(m).read()
                               for m in tar.getmembers() if m.isfile()}

    def text(self, name: str) -> str:
        if self._files is None:
            return (self.path / name).read_text()
        return self._files[name].decode()

    def names(self, prefix: str) -> list[str]:
        if self._files is None:
            return sorted(str(p.relative_to(self.path)) for p in (self.path / prefix).parent.glob(
                Path(prefix).name + "*"))
        return sorted(n for n in self._files if n.startswith(prefix))

    def table(self, name: str) -> list[dict]:
        return list(csv.DictReader(io.StringIO(self.text(name)), delimiter="\t"))


def read_tree(newick: str) -> dendropy.Tree:
    return dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-rooted")


def local_from_newick(newick: str):
    """A genus subtree as a list of (parent, length, units) in an order where parents come first."""
    tree = read_tree(newick)
    index, nodes = {}, []
    for node in tree.preorder_node_iter():
        index[node] = len(nodes)
        parent = index[node.parent_node] if node.parent_node is not None else -1
        units = [node.taxon.label] if node.is_leaf() else []
        nodes.append((parent, (node.edge.length or 0.0) if parent >= 0 else 0.0, units))
    return nodes


def local_height(nodes) -> float:
    depth = [0.0] * len(nodes)
    for i, (p, length, _) in enumerate(nodes):
        if p >= 0:
            depth[i] = depth[p] + length
    return max(depth)


def local_star(units, height):
    return [(-1, 0.0, [])] + [(0, height, [u]) for u in units]


def local_yule(units, height, rng: np.random.Generator):
    """A pure-birth tree on ``units`` with its root at ``height``: a Yule process with rate 1 from two
    lineages until there are as many as units, run on for one more waiting time (so that terminal branches
    are not zero), scaled to ``height``; units assigned to tips at random."""
    n = len(units)
    parent, end = [-1, 0, 0], [0.0, None, None]
    active, t = [1, 2], 0.0
    while len(active) < n:
        t += rng.exponential(1 / len(active))
        node = active.pop(int(rng.integers(len(active))))
        end[node] = t
        for _ in range(2):
            parent.append(node)
            end.append(None)
            active.append(len(parent) - 1)
    t += rng.exponential(1 / n)
    scale = height / t
    order = [units[i] for i in rng.permutation(n)]
    leaf_of = {node: order[k] for k, node in enumerate(active)}
    nodes = []
    for i, p in enumerate(parent):
        e = end[i] if end[i] is not None else t
        nodes.append((p, (e - end[p]) * scale if p >= 0 else 0.0, [leaf_of[i]] if i in leaf_of else []))
    return nodes


# ------------------------------------------------------------------------------------------------ trees


class Tree:
    """A rooted tree as arrays, parents before children. ``crown`` marks edges strictly inside a genus crown
    (below the crown node); ``leaf`` maps a unit to its tip (in B0 several units share one)."""

    def __init__(self, name):
        self.name = name
        self.parent, self.length, self.crown, self.units, self.label = [], [], [], [], {}
        self.leaf: dict[str, int] = {}

    def add(self, parent, length, crown, units=()):
        i = len(self.parent)
        self.parent.append(parent)
        self.length.append(length)
        self.crown.append(crown)
        self.units.append(list(units))
        for u in units:
            self.leaf[u] = i
        return i

    def attach(self, parent, stem_length, nodes, in_crown, genus=None):
        """Attach a local tree whose root sits ``local_height`` above the tips, on a stem that leaves
        ``parent`` ``stem_length`` above the tips. A tip with several units (B0) is labelled ``genus``."""
        h = local_height(nodes)
        index = []
        for p, length, units in nodes:
            if p < 0:
                index.append(self.add(parent, stem_length - h, False, units))
            else:
                index.append(self.add(index[p], length, in_crown, units))
            if units and (len(units) > 1 or self.name == "B0"):
                self.label[index[-1]] = genus

    def finish(self):
        self.parent = np.array(self.parent)
        self.length = np.array(self.length, dtype=float)
        self.crown = np.array(self.crown, dtype=bool)
        depth = np.zeros(len(self.parent), dtype=int)
        for i in range(1, len(depth)):
            depth[i] = depth[self.parent[i]] + 1
        self.levels = [np.flatnonzero(depth == d) for d in range(depth.max(), 0, -1)]
        return self

    def newick(self) -> str:
        children = [[] for _ in self.parent]
        for i in range(1, len(self.parent)):
            children[self.parent[i]].append(i)

        out = []
        stack = [(0, False)]
        # iterative post-order writer
        while stack:
            i, done = stack.pop()
            if not children[i] or done:
                if children[i]:
                    k = len(children[i])
                    parts = out[-k:]
                    del out[-k:]
                    s = "(" + ",".join(parts) + ")"
                else:   # a unit, or in B0 the genus
                    s = "'" + self.label.get(i, self.units[i][0]) + "'"
                out.append(s + (f":{self.length[i]:.6f}" if i else ""))
            else:
                stack.append((i, True))
                for c in reversed(children[i]):
                    stack.append((c, False))
        return out[0] + ";"


class Inputs:
    """Backbone, genus subtrees, crown ages and units of a run."""

    def __init__(self, run: Run):
        self.backbone = read_tree(run.text("backbone/backbone.tre"))
        self.subtree, self.crown_age, self.stem_age = {}, {}, {}
        for name in run.names("subtrees/shard_"):
            for row in run.table(name):
                if row["status"] == "subtree":
                    self.subtree[row["genus"]] = local_from_newick(row["newick"])
                    self.crown_age[row["genus"]] = float(row["crown_age"])
                    self.stem_age[row["genus"]] = float(row["stem_age"])
        self.single = {r["genus"]: r["unit_id"] for r in run.table("genera/singles.tsv")}
        self.units = {g: [u for _, _, us in nodes for u in us] for g, nodes in self.subtree.items()}
        self.units.update({g: [u] for g, u in self.single.items()})
        self.unit_genus = {u: g for g, us in self.units.items() for u in us}
        self.stem = {leaf.taxon.label: leaf.edge.length for leaf in self.backbone.leaf_node_iter()}
        tips = set(self.stem)
        missing = set(self.units) - tips
        if missing:
            raise SystemExit(f"genera not in the backbone: {sorted(missing)[:5]}")

    def build(self, name, content) -> Tree:
        """Copy the backbone and put ``content(genus)`` (a local tree, and whether its inside is crown) at each
        genus tip."""
        tree = Tree(name)
        index = {}
        kept = self.kept_nodes()
        for node in self.backbone.preorder_node_iter():
            if node not in kept:             # a clade without units in the trees, left out whole
                continue
            p = index[node.parent_node] if node.parent_node is not None else -1
            length = (node.edge.length or 0.0) if p >= 0 else 0.0
            if node.is_leaf():
                g = node.taxon.label
                nodes, in_crown = content(g)
                tree.attach(p, length, nodes, in_crown, g)
            else:
                index[node] = tree.add(p, length, False)
        return tree.finish()

    def kept_nodes(self):
        """Backbone nodes with at least one genus with units below them: genus tips without units, and
        clades holding only such tips, are left out, as the graft leaves out empty clades."""
        kept = set()
        for leaf in self.backbone.leaf_node_iter():
            if leaf.taxon.label in self.units:
                node = leaf
                while node is not None and node not in kept:
                    kept.add(node)
                    node = node.parent_node
        return kept

    def timegraft(self):
        return self.build("timegraft", lambda g: (self.subtree[g], True) if g in self.subtree
                          else ([(-1, 0.0, [self.single[g]])], False))

    def b0(self):
        return self.build("B0", lambda g: ([(-1, 0.0, self.units[g])], False))

    def b1(self):
        return self.build("B1", lambda g: (local_star(self.units[g], local_height(self.subtree[g])), True)
                          if g in self.subtree else ([(-1, 0.0, [self.single[g]])], False))

    def b1h(self):
        return self.build("B1h", lambda g: (local_star(self.units[g], 0.5 * self.stem[g]), True)
                          if g in self.subtree else ([(-1, 0.0, [self.single[g]])], False))

    def b2(self, rng, k):
        return self.build(f"B2.{k}", lambda g: (local_yule(self.units[g], local_height(self.subtree[g]), rng),
                                                True) if g in self.subtree else ([(-1, 0.0, [self.single[g]])],
                                                                                 False))

    def genus_tree(self, name, g, nodes):
        """One genus on its own: the local tree on a stem from a root at the height of the backbone root, so
        that within-genus samples see the same path to the root as on the whole tree."""
        tree = Tree(name)
        r = tree.add(-1, 0.0, False)
        tree.attach(r, self.root_height(), nodes, True)
        return tree.finish()

    def root_height(self):
        if not hasattr(self, "_root_height"):
            self._root_height = max(n.distance_from_root() for n in self.backbone.leaf_node_iter())
        return self._root_height


# ---------------------------------------------------------------------------------------------- metrics


def counts(tree: Tree, samples) -> np.ndarray:
    """Nodes x samples: units of each sample below each node (the node's edge included)."""
    c = np.zeros((len(tree.parent), len(samples)), dtype=np.int32)
    rows = np.fromiter((tree.leaf[u] for s in samples for u in s), dtype=int)
    cols = np.repeat(np.arange(len(samples)), [len(s) for s in samples])
    np.add.at(c, (rows, cols), 1)
    for level in tree.levels:
        np.add.at(c, tree.parent[level], c[level])
    c[0] = 0   # the root has no edge
    return c


def alpha(tree: Tree, samples, batch=250):
    """Faith's PD (with the path to the root), PD inside genus crowns and MPD per sample."""
    pd, inside, mpd = [], [], []
    for start in range(0, len(samples), batch):
        part = samples[start:start + batch]
        c = counts(tree, part)
        k = np.array([len(s) for s in part], dtype=float)
        covered = c > 0
        pd.append(tree.length @ covered)
        inside.append((tree.length * tree.crown) @ covered)
        sep = tree.length @ (c * (k[None, :] - c))
        mpd.append(sep / (k * (k - 1) / 2))
    return np.concatenate(pd), np.concatenate(inside), np.concatenate(mpd)


def beta(tree: Tree, samples):
    """Upper-triangle vectors of unweighted UniFrac, weighted UniFrac (equal abundances; Lozupone et al.
    2007, normalised) and PhyloSor, in the definitions of ``timegraft.diversity``."""
    c = counts(tree, samples)
    used = c.any(axis=1)
    c, length = c[used], tree.length[used]
    k = np.array([len(s) for s in samples], dtype=float)
    covered = (c > 0).astype(float)
    bl = length @ covered
    shared = covered.T @ (length[:, None] * covered)
    union = bl[:, None] + bl[None, :] - shared
    w = c / k[None, :]
    # tip depth: the same for every unit of an ultrametric tree, but computed, as timegraft.diversity does
    depth_sum = np.array([sum(tree_depth(tree, u) for u in s) for s in samples]) / k
    n = len(samples)
    weighted = np.zeros((n, n))
    for i in range(n):
        weighted[i] = length @ np.abs(w - w[:, [i]])
    iu = np.triu_indices(n, 1)
    unweighted = (union - shared) / union
    weighted = weighted / (depth_sum[:, None] + depth_sum[None, :])
    phylosor = shared / (0.5 * (bl[:, None] + bl[None, :]))
    return {"unifrac_unweighted": unweighted[iu], "unifrac_weighted": weighted[iu], "phylosor": phylosor[iu]}


def tree_depth(tree: Tree, unit: str) -> float:
    if not hasattr(tree, "_depth"):
        d = np.zeros(len(tree.parent))
        for i in range(1, len(d)):
            d[i] = d[tree.parent[i]] + tree.length[i]
        tree._depth = d
    return tree._depth[tree.leaf[unit]]


TIE = 1e-9   # values closer than this, relative to the largest, are ties: sums in a different order differ by
             # rounding, so mathematically tied values (pairs sharing the same units on a star) must not be split


def rank(x: np.ndarray) -> np.ndarray:
    """Ranks with ties averaged, values within rounding of their neighbour counting as tied."""
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x))
    xs = x[order]
    tol = TIE * max(1.0, float(np.abs(xs).max())) if len(xs) else 0.0
    boundaries = np.flatnonzero(np.diff(xs) > tol) + 1
    starts = np.concatenate([[0], boundaries])
    ends = np.concatenate([boundaries, [len(x)]])
    for s, e in zip(starts, ends):
        ranks[order[s:e]] = (s + e - 1) / 2
    return ranks


def constant(x) -> bool:
    """No spread beyond rounding (a star gives the same PD to every sample of a genus, up to 1e-12)."""
    x = np.asarray(x, dtype=float)
    return bool(np.ptp(x) <= TIE * max(1.0, float(np.abs(x).max())))


def spearman(x, y) -> float:
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 3 or constant(x) or constant(y):
        return math.nan
    a, b = rank(x), rank(y)
    a, b = a - a.mean(), b - b.mean()
    return float((a @ b) / math.sqrt((a @ a) * (b @ b)))


def measure(tree: Tree, designs):
    out = {}
    for design, samples in designs.items():
        pd, inside, mpd = alpha(tree, samples)
        out[design] = {"faith_pd": pd, "inside": inside, "mpd": mpd, **beta(tree, samples[:BETA_DRAWS])}
    return out


# ------------------------------------------------------------------------------------------------ draws


def draw_all(units, unit_genus):
    """The three designs of gate version 3 (drawn exactly as ``benchlib.draw_designs`` draws them, seed 6,
    1,000 samples) and two more with two and twenty units from each of 100 genera."""
    designs = draw_designs(units, unit_genus, SEED, ALPHA_DRAWS)
    by_genus = {}
    for u in sorted(units):
        by_genus.setdefault(unit_genus[u], []).append(u)
    r = random.Random(SEED + 1)
    for m, name in ((2, EXTRA[0]), (20, EXTRA[1])):
        pool = sorted(g for g, us in by_genus.items() if len(us) >= m)
        designs[name] = [[u for g in r.sample(pool, 100) for u in r.sample(by_genus[g], m)]
                         for _ in range(ALPHA_DRAWS)]
    return designs


def draw_within(units_of):
    r = random.Random(SEED + 2)
    return {g: [r.sample(sorted(us), WITHIN_SIZE) for _ in range(WITHIN_DRAWS)]
            for g, us in sorted(units_of.items()) if len(us) >= WITHIN_MIN_UNITS}


# ------------------------------------------------------------------------------------------------ main


def summarise(values):
    v = np.asarray([x for x in values if np.isfinite(x)])
    if not len(v):
        return {"mean": "", "q025": "", "q975": "", "n": 0}
    return {"mean": f"{v.mean():.4f}", "q025": f"{np.quantile(v, 0.025):.4f}",
            "q975": f"{np.quantile(v, 0.975):.4f}", "n": len(v)}


def write(path, rows):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check(run: Run, inputs: Inputs, tree: Tree, designs):
    """The rebuilt timegraft tree gives the PD of the run's timegraft.tre, and the vectorised metrics those
    of timegraft.diversity."""
    from timegraft import diversity

    full = read_tree(run.text("timegraft.tre"))
    some = {f"s{i}": {u: 1.0 for u in s} for i, s in enumerate(designs[DESIGNS[2]][:30])}
    table, missing = diversity.edge_table(full, some)
    assert not any(missing.values()), "units of the samples missing from timegraft.tre"
    ref_alpha = {r["sample"]: r for r in diversity.alpha(table)}
    ref_beta = {(r["sample_a"], r["sample_b"]): r for r in diversity.beta(table)}
    samples = [list(some[k]) for k in sorted(some)]
    pd, _, mpd = alpha(tree, samples)
    b = beta(tree, samples)
    names = sorted(some)
    worst = {"faith_pd": 0.0, "mpd": 0.0, "unifrac_unweighted": 0.0, "unifrac_weighted": 0.0, "phylosor": 0.0}
    for i, name in enumerate(names):
        worst["faith_pd"] = max(worst["faith_pd"], abs(pd[i] - ref_alpha[name]["faith_pd"]) / pd[i])
        worst["mpd"] = max(worst["mpd"], abs(mpd[i] - ref_alpha[name]["mpd"]) / mpd[i])
    iu = list(zip(*np.triu_indices(len(names), 1)))
    for k, (i, j) in enumerate(iu):
        ref = ref_beta[(names[i], names[j])]
        for m in BETA:
            worst[m] = max(worst[m], abs(b[m][k] - ref[m]))
    print("check against timegraft.tre and timegraft.diversity (largest difference; relative for PD and MPD):",
          {k: f"{v:.2e}" for k, v in worst.items()}, file=sys.stderr)
    assert all(v < 1e-6 for v in worst.values()), worst
    return worst


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--replicates", type=int, default=100, help="B2 trees (default 100)")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--write-b2", action="store_true", help="also write the B2 trees (large)")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    run = Run(args.run)
    inputs = Inputs(run)
    universe = sorted(inputs.unit_genus)
    designs = draw_all(universe, inputs.unit_genus)
    within = draw_within({g: us for g, us in inputs.units.items() if g in inputs.subtree})
    print(f"{len(universe)} units in {len(inputs.units)} genera ({len(inputs.subtree)} subtrees); "
          f"{len(within)} genera with at least {WITHIN_MIN_UNITS} units", file=sys.stderr)

    trees = {"timegraft": inputs.timegraft(), "B0": inputs.b0(), "B1": inputs.b1(), "B1h": inputs.b1h()}
    worst = check(run, inputs, trees["timegraft"], designs) if args.check else None
    for name in ("B0", "B1", "B1h"):
        with gzip.open(args.out / f"{name}.tre.gz", "wt") as handle:
            handle.write(trees[name].newick() + "\n")

    results = {name: measure(tree, designs) for name, tree in trees.items()}
    rng = np.random.default_rng(SEED)
    b2 = []
    b2_handle = gzip.open(args.out / "B2.tre.gz", "wt") if args.write_b2 else None
    for k in range(args.replicates):
        tree = inputs.b2(rng, k)
        if b2_handle:
            b2_handle.write(tree.newick() + "\n")
        b2.append(measure(tree, designs))
        print(f"B2 {k + 1}/{args.replicates}, {time.time() - t0:.0f} s", file=sys.stderr)
    if b2_handle:
        b2_handle.close()

    # 1. share of PD inside genus crowns
    share_rows = []
    for m, design in BY_UNITS.items():
        for name in ("timegraft", "B1", "B1h", "B2"):
            if name == "B2":
                per_tree = [float(np.mean(r[design]["inside"] / r[design]["faith_pd"])) for r in b2]
                s = summarise(per_tree)
                share = {"share_mean": s["mean"], "share_q025": s["q025"], "share_q975": s["q975"],
                         "basis": f"mean over samples, then 2.5 and 97.5% over {len(b2)} trees"}
            else:
                v = results[name][design]["inside"] / results[name][design]["faith_pd"]
                share = {"share_mean": f"{v.mean():.4f}", "share_q025": f"{np.quantile(v, 0.025):.4f}",
                         "share_q975": f"{np.quantile(v, 0.975):.4f}", "basis": "over samples"}
            share_rows.append({"units_per_genus": m, "design": design, "tree": name, **share})
    write(args.out / "crown_share.tsv", share_rows)

    # 2. rank correlations with timegraft
    corr_rows = []
    ref = results["timegraft"]
    for design in designs:
        for metric in ALPHA + BETA:
            for name in ("B0", "B1", "B1h"):
                rho = spearman(ref[design][metric], results[name][design][metric])
                corr_rows.append({"design": design, "metric": metric, "baseline": name,
                                  "rho": "" if math.isnan(rho) else f"{rho:.4f}", "rho_q025": "",
                                  "rho_q975": "", "n_trees": 1})
            s = summarise([spearman(ref[design][metric], r[design][metric]) for r in b2])
            corr_rows.append({"design": design, "metric": metric, "baseline": "B2", "rho": s["mean"],
                              "rho_q025": s["q025"], "rho_q975": s["q975"], "n_trees": s["n"]})
    write(args.out / "correlations.tsv", corr_rows)

    # 3. within single congener-rich genera
    within_rows = []
    rng_within = np.random.default_rng(SEED + 2)
    for g, samples in within.items():
        sub = {"timegraft": inputs.subtree[g],
               "B1": local_star(inputs.units[g], local_height(inputs.subtree[g]))}
        res = {}
        for name, nodes in sub.items():
            res[name] = measure_one(inputs.genus_tree(name, g, nodes), samples)
        b2g = [measure_one(inputs.genus_tree("B2", g, local_yule(inputs.units[g], local_height(inputs.subtree[g]),
                                                                  rng_within)), samples)
               for _ in range(args.replicates)]
        for metric in ALPHA + BETA:
            rho_b1 = spearman(res["timegraft"][metric], res["B1"][metric])
            s = summarise([spearman(res["timegraft"][metric], r[metric]) for r in b2g])
            within_rows.append({"genus": g, "n_units": len(inputs.units[g]),
                                "crown_age": f"{inputs.crown_age[g]:.4f}", "metric": metric,
                                "B1_constant": int(constant(res["B1"][metric])),
                                "rho_B1": "" if math.isnan(rho_b1) else f"{rho_b1:.4f}",
                                "rho_B2": s["mean"], "rho_B2_q025": s["q025"], "rho_B2_q975": s["q975"],
                                "cv_timegraft": f"{np.std(res['timegraft'][metric]) / np.mean(res['timegraft'][metric]):.4f}"})
    write(args.out / "within_genus.tsv", within_rows)
    summary = []
    for metric in ALPHA + BETA:
        rows = [r for r in within_rows if r["metric"] == metric]
        b1 = [float(r["rho_B1"]) for r in rows if r["rho_B1"]]
        b2v = [float(r["rho_B2"]) for r in rows if r["rho_B2"]]
        summary.append({"metric": metric, "genera": len(rows),
                        "B1_constant": sum(r["B1_constant"] for r in rows),
                        "rho_B1_median": f"{np.median(b1):.4f}" if b1 else "",
                        "rho_B2_median": f"{np.median(b2v):.4f}" if b2v else "",
                        "rho_B2_q25": f"{np.quantile(b2v, 0.25):.4f}" if b2v else "",
                        "rho_B2_q75": f"{np.quantile(b2v, 0.75):.4f}" if b2v else ""})
    write(args.out / "within_genus_summary.tsv", summary)

    meta = {"run": str(args.run), "seed": SEED, "alpha_draws": ALPHA_DRAWS, "beta_draws": BETA_DRAWS,
            "b2_replicates": args.replicates, "within": {"min_units": WITHIN_MIN_UNITS, "size": WITHIN_SIZE,
                                                         "draws": WITHIN_DRAWS, "beta_draws": WITHIN_BETA,
                                                         "genera": len(within)},
            "units": len(universe), "genera": len(inputs.units), "subtrees": len(inputs.subtree),
            "seconds": round(time.time() - t0)}
    if worst:
        meta["check"] = {k: float(v) for k, v in worst.items()}
    (args.out / "run.json").write_text(json.dumps(meta, indent=2) + "\n")


def measure_one(tree: Tree, samples):
    pd, _, mpd = alpha(tree, samples)
    return {"faith_pd": pd, "mpd": mpd, **beta(tree, samples[:WITHIN_BETA])}


if __name__ == "__main__":
    main()
