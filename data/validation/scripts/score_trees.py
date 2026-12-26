"""Score a run against dated trees from outside its sources: topology, ages, intervals and genus trees (#157 to #159).

    PYTHONPATH=src python data/validation/scripts/score_trees.py OUTDIR --out FOLDER
        (--manifest manifest.json | --configfile config/config.yaml ...)
        [--trees data/validation/scoring.tsv] [--set calibration|test] [--only ID ...]
        [--replicates all|none|1,2,5-10] [--legacy FOLDER]

Computes G2.1 to G2.3 as ``data/gates/gate-1/GATE.md`` declares them. Reads the run's folder and never writes to it, and
asks no web service. The test set is scored only with ``--set test``, once per release (#161).

Shared species. A tip of a dated tree is a species, matched to units through ``mappings/<id>.tsv`` (#24); outgroups are
left out. Each species is represented by one unit, the one with most records among its units in ``grafted.tre``: units
placed after grafting are not scored, as their ages are not those of the backbone or of a genus tree. A unit that two
species of a tree map to stands for neither. Several tips of one species count as one if they form a clade, and are left
out otherwise.

Nodes. A node of the dated tree is compared with the most recent common ancestor of the same species in the run. It
matches when that ancestor has no other shared species below it. G2.1 and G2.2 are taken over the nodes that match in
the point tree; the same figures over all nodes are given next to them, where a difference in topology counts as one in
age. ``pinned`` marks nodes whose calibration in the dated tree agrees with TimeTree, which are weaker evidence.

Sources of an age: ``timetree`` and ``interpolated`` for nodes of the backbone, and for nodes in a genus tree that of
the crown it is scaled to: ``timetree_crown`` or ``barcode_crown`` (and ``other_crown`` for the few crown ages set by
hand in the literature table, which G2.2 does not name; they are in ``summary.tsv``). The error factor of a node is
the larger of the two ages over the smaller.

Genera (G2.3). A quartet counts as different when the two trees do not have the same of its four states (three splits,
or unresolved), so a star differs in every quartet the dated tree resolves. Edges of length 0 resolve nothing. A genus
that the run divided into graft units (#151) is one genus here, as ``data/gates/gate-1b/GATE.md`` fixes it: the tree
compared is that of all its units in ``grafted.tre``, wherever they are, its crown is their most recent common ancestor
(``crown_source`` is then ``common_ancestor``), and the random trees hold all those units.

Writes ``nodes.tsv``, ``genera.tsv``, ``trees.tsv``, ``summary.tsv`` (ages and intervals per group of nodes) and
``verdict.tsv``. ``--legacy`` is the folder this script wrote for the legacy pipeline, which G2.2 compares with.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import math
import re
import sys
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import dendropy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "iberia/baseline")]
from baseline import local_yule  # noqa: E402  (B2 of #135)
from map_tips import read_tree  # noqa: E402

from timegraft.backbone import names_in_table, read_backbone  # noqa: E402
from timegraft.graftunits import MARK, genus_name  # noqa: E402
from timegraft.placement import TreeIndex  # noqa: E402
from timegraft.quality import Incomplete, rows  # noqa: E402
from timegraft.replicates import write_rows  # noqa: E402
from timegraft.seqio import read_tsv  # noqa: E402
from timegraft.subtree import Run, add_run_arguments, prune, publish, tips  # noqa: E402
from timegraft.treeset import quantile  # noqa: E402
from timegraft.validation import spearman  # noqa: E402

MIN_SPECIES = 5          # of a genus, to be eligible (G2.3)
MIN_GENERA = 10
B2_TREES = 100
COVERAGE = (0.85, 0.98)  # G2.1
ZERO = 1e-6              # Myr; ages are stored to 6 decimals
SOURCES = ("timetree", "interpolated", "timetree_crown", "barcode_crown")
AGE_CLASSES = ((5, "below 5 Ma"), (20, "5 to 20 Ma"), (100, "20 to 100 Ma"), (math.inf, "100 Ma and older"))

NODE_COLUMNS = ("tree", "part", "node", "phylum", "n_species", "species", "age", "run_age", "error_factor", "source",
                "genus", "matches", "pinned", "median", "lower", "upper", "replicates", "covered")
GENUS_COLUMNS = ("genus", "tree", "part", "n_species", "n_units", "crown_age", "crown_source", "quartet_distance", "b1",
                 "b2_median", "b2_lower", "b2_upper", "closer_than_random", "patristic",
                 "b2_patristic_median", "counts")
TREE_COLUMNS = ("tree", "part", "tips", "mapped", "shared_species", "not_in_run", "shared_unit", "not_a_clade", "nodes",
                "matching", "clade_distance", "genera", "genus_clade_distance", "patristic")
SUMMARY_COLUMNS = ("nodes", "group", "value", "n", "median_error_factor", "median_ratio", "with_interval", "covered",
                   "coverage")
VERDICT_COLUMNS = ("metric", "value", "criterion", "verdict")


# ----------------------------------------------------------------------------------------------- trees


def leaves_below(tree: dendropy.Tree) -> dict[dendropy.Node, frozenset[str]]:
    below: dict = {}
    for node in tree.postorder_node_iter():
        below[node] = frozenset([node.taxon.label]) if node.is_leaf() else frozenset().union(
            *(below[c] for c in node.child_node_iter()))
    return below


def load_dated(path: Path, schema: str, unit: float) -> dendropy.Tree:
    """A dated tree with, on every node, its ``number`` in preorder, its ``age_ma`` and its ``n_tips``. The age is
    counted from the youngest tip, so that tips that are fossils do not matter."""
    if schema == "nexus" and re.search(r"\bUTREE\b", path.read_text(errors="replace")):
        schema = "nexus-utree"
    tree = read_tree(path, schema)
    tree.is_rooted = True
    depth = {}
    for node in tree.preorder_node_iter():
        depth[node] = 0.0 if node.parent_node is None else depth[node.parent_node] + (node.edge.length or 0.0) * unit
    present = max(depth[leaf] for leaf in tree.leaf_node_iter())
    below = leaves_below(tree)
    for number, node in enumerate(tree.preorder_node_iter()):
        node.number, node.age_ma, node.n_tips = number, present - depth[node], len(below[node])
    return tree


def levels(tree: dendropy.Tree, labels: list[str]) -> np.ndarray:
    """For every pair of ``labels`` the number of edges longer than ``ZERO`` between the root and their common
    ancestor."""
    at = {label: i for i, label in enumerate(labels)}
    level, below = {}, {}
    out = np.zeros((len(labels), len(labels)), int)
    for node in tree.preorder_node_iter():
        up = node.parent_node
        level[node] = 0 if up is None else level[up] + (not node.is_leaf() and (node.edge.length or 0.0) > ZERO)
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            below[node] = [at[node.taxon.label]] if node.taxon.label in at else []
            continue
        parts = [below.pop(c) for c in node.child_node_iter()]
        for a, b in itertools.combinations([p for p in parts if p], 2):
            out[np.ix_(a, b)] = out[np.ix_(b, a)] = level[node]
        below[node] = [i for p in parts for i in p]
    return out


def quartet_states(level: np.ndarray) -> np.ndarray:
    """The unrooted state of every quartet: 0, 1 or 2 for its split, or 3 if it is unresolved."""
    a, b, c, d = np.array(list(itertools.combinations(range(len(level)), 4))).T
    sums = np.stack([level[a, b] + level[c, d], level[a, c] + level[b, d], level[a, d] + level[b, c]])
    best = sums.max(axis=0)
    return np.where((sums == best).sum(axis=0) == 1, sums.argmax(axis=0), 3)


def patristic(tree: dendropy.Tree, labels: list[str]) -> np.ndarray:
    """Distances between ``labels``, pair by pair in the order of ``itertools.combinations``."""
    depth = {}
    for node in tree.preorder_node_iter():
        depth[node] = 0.0 if node.parent_node is None else depth[node.parent_node] + (node.edge.length or 0.0)
    at = {label: i for i, label in enumerate(labels)}
    out, below = np.zeros((len(labels), len(labels))), {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            below[node] = [(at[node.taxon.label], depth[node])] if node.taxon.label in at else []
            continue
        parts = [below.pop(c) for c in node.child_node_iter()]
        for one, other in itertools.combinations([p for p in parts if p], 2):
            for i, x in one:
                for j, y in other:
                    out[i, j] = out[j, i] = x + y - 2 * depth[node]
        below[node] = [i for p in parts for i in p]
    return out[np.triu_indices(len(labels), 1)]


def clades(tree: dendropy.Tree) -> set[frozenset[str]]:
    """The clades with at least two tips, without that of all tips and without those on an edge of length 0."""
    below = leaves_below(tree)
    return {s for node, s in below.items() if len(s) > 1 and node.parent_node is not None
            and (node.edge.length or 0.0) > ZERO}


def clade_distance(one: dendropy.Tree, other: dendropy.Tree) -> float:
    """The normalised Robinson-Foulds distance of two rooted trees; NaN if neither resolves anything."""
    a, b = clades(one), clades(other)
    return len(a ^ b) / (len(a) + len(b)) if a or b else math.nan


def copy_of(tree: dendropy.Tree, keep: set[str]) -> dendropy.Tree:
    return prune(tree.clone(depth=1), keep)


def tree_of(nodes: list[tuple[int, float, list[str]]]) -> dendropy.Tree:
    """A tree from ``baseline.local_yule``'s (parent, length, units)."""
    space = dendropy.TaxonNamespace()
    made = []
    for parent, length, units in nodes:
        node = dendropy.Node(taxon=dendropy.Taxon(units[0]) if units else None, edge_length=length)
        if units:
            space.add_taxon(node.taxon)
        if parent >= 0:
            made[parent].add_child(node)
        made.append(node)
    return dendropy.Tree(seed_node=made[0], taxon_namespace=space)


# --------------------------------------------------------------------------------------------- matching


def shared_species(tree: dendropy.Tree, mapping: Path, in_run: set[str]) -> tuple[dict[str, str], Counter]:
    """tip -> unit for the species of a dated tree that the run has, and how many species were left out and why."""
    labels = tips(tree)
    of_species: dict[str, list[dict]] = defaultdict(list)
    for r in read_tsv(mapping):
        if r["tip"] in labels and r["mapped"] == "yes" and r["ingroup"] != "no":
            of_species[r["col_id"] or r["name"]].append(r)
    left_out: Counter = Counter(mapped=len(of_species))
    units: dict[str, dict[str, int]] = {}
    for species, rows in of_species.items():
        units[species] = {u: int(n) for u, n in re.findall(r"([^;()]+)\((\d+)\)", rows[0]["units"])}
    claimed = Counter(u for found in units.values() for u in found)
    below = leaves_below(tree)
    clade = {s for s in below.values()}
    out = {}
    for species, rows in sorted(of_species.items()):
        present = {u: n for u, n in units[species].items() if u in in_run}
        own = {u: n for u, n in present.items() if claimed[u] == 1}
        named = sorted(r["tip"] for r in rows)
        if not present:
            left_out["not_in_run"] += 1
        elif not own:
            left_out["shared_unit"] += 1
        elif len(named) > 1 and frozenset(named) not in clade:
            left_out["not_a_clade"] += 1
        else:
            out[named[0]] = min(own, key=lambda u: (-own[u], u))
    return out, left_out


def relabel(tree: dendropy.Tree, unit_of: dict[str, str]) -> dendropy.Tree:
    """The dated tree cut down to the shared species, its tips named after their units. Nodes stay the same objects."""
    prune(tree, set(unit_of))
    for leaf in tree.leaf_node_iter():
        leaf.taxon = dendropy.Taxon(unit_of[leaf.taxon.label])
    tree.taxon_namespace = dendropy.TaxonNamespace([leaf.taxon for leaf in tree.leaf_node_iter()])
    return tree


def pinned_nodes(tree: dendropy.Tree, calibrations: Path) -> set[int]:
    """The nodes whose calibration has TimeTree's age in its window (``calibration_overlap.py``), found by their age and
    number of tips."""
    if not calibrations.exists():
        return set()
    rows = [(float(r["tree_age"]), int(r["n_tips"])) for r in read_tsv(calibrations)
            if r["tt_in_window"] == "yes" and r["tree_age"] and r["n_tips"]]
    return {node.number for node in tree.preorder_internal_node_iter()
            if any(n == node.n_tips and abs(a - node.age_ma) <= 0.02 for a, n in rows)}


class Sources:
    """Where the age of a node of the run comes from."""

    def __init__(self, run: Run, genus_of: dict[str, str]):
        self.genus_of = genus_of
        self.crown = {r["genus"]: r["crown_source"]
                      for r in rows(run.out / "provenance.tsv", ("genus", "crown_source"))}
        table = run.out / "backbone/node_ages.tsv"
        self.rows = {r["node"]: r for r in read_tsv(table)} if table.exists() else {}
        backbone = read_backbone(run.backbone)
        self.names = names_in_table(backbone, self.rows)
        self.index = TreeIndex(backbone)

    def of(self, units: frozenset[str]) -> tuple[str, str]:
        genera = {self.genus_of[u] for u in units}
        if len(genera) == 1:
            genus = genera.pop()
            source = self.crown.get(genus, "")
            if source.startswith("timetree"):
                return "timetree_crown", genus
            return ("barcode_crown" if source.startswith(("midpoint", "rate")) else "other_crown"), genus
        node = self.index.mrca(sorted(genera))
        source = self.rows.get(self.names[node], {}).get("source", "")
        if source.startswith("timetree"):
            return "timetree", ""
        return ("interpolated" if source.startswith(("interpolated", "dropped")) else "other_backbone"), ""


# --------------------------------------------------------------------------------------------- scoring


def error_factor(a: float, b: float) -> float:
    return math.inf if min(a, b) <= 0 else max(a, b) / min(a, b)


def score_nodes(row: dict, dated: dendropy.Tree, point: dendropy.Tree, sources: Sources, pinned: set[int]
                ) -> list[dict]:
    index = TreeIndex(point)
    out, below, in_point = [], leaves_below(dated), leaves_below(point)
    for node in dated.preorder_internal_node_iter():
        if node.age_ma <= 0:
            continue
        units = below[node]
        same = index.mrca(sorted(units))
        source, genus = sources.of(units)
        age = index.age(same)
        out.append({"tree": row["id"], "part": row["part"], "node": node.number, "phylum": row["phylum"],
                    "n_species": len(units), "species": ";".join(sorted(units)), "age": node.age_ma, "run_age": age,
                    "error_factor": error_factor(age, node.age_ma), "source": source, "genus": genus,
                    "matches": in_point[same] == units, "pinned": node.number in pinned, "ages": []})
    return out


def genus_scores(row: dict, dated: dendropy.Tree, point: dendropy.Tree, sources: Sources,
                 units_of: dict[str, list[str]], crown_age: dict[str, str], crown_source: dict[str, str]
                 ) -> list[dict]:
    """One row per genus with enough shared species; ``units_of`` and the crowns are by genus, not by graft unit."""
    shared = defaultdict(list)
    for unit in sorted(tips(dated)):
        shared[genus_name(sources.genus_of[unit])].append(unit)
    out = []
    for genus, units in sorted(shared.items()):
        if len(units) < MIN_SPECIES:
            continue
        truth, ours = copy_of(dated, set(units)), copy_of(point, set(units))
        states, far = quartet_states(levels(truth, units)), patristic(truth, units)

        def distance(tree: dendropy.Tree) -> float:
            return float((quartet_states(levels(tree, units)) != states).mean())

        rng = np.random.default_rng([159, zlib.crc32(genus.encode())])
        random_trees = [prune(tree_of(local_yule(units_of[genus], 1.0, rng)), set(units)) for _ in range(B2_TREES)]
        b2 = [distance(tree) for tree in random_trees]
        alike = [spearman(patristic(tree, units), far) for tree in random_trees]
        ours_distance, median = distance(ours), quantile(b2, 0.5)
        out.append({"genus": genus, "tree": row["id"], "part": row["part"], "n_species": len(units),
                    "n_units": len(units_of[genus]), "crown_age": crown_age.get(genus, ""),
                    "crown_source": crown_source.get(genus, ""), "quartet_distance": ours_distance,
                    "b1": float((states != 3).mean()), "b2_median": median, "b2_lower": quantile(b2, 0.025),
                    "b2_upper": quantile(b2, 0.975),
                    "closer_than_random": "tie" if math.isclose(ours_distance, median, abs_tol=1e-12)
                    else "yes" if ours_distance < median else "no",
                    "patristic": spearman(patristic(ours, units), far),
                    "b2_patristic_median": float(np.nanmedian(alike)) if not np.all(np.isnan(alike)) else math.nan})
    return out


def one_per_genus(genera: list[dict]) -> None:
    """Marks, for a genus that several dated trees hold, the one with most species, or the first of those."""
    best: dict[str, dict] = {}
    for g in genera:
        if g["genus"] not in best or g["n_species"] > best[g["genus"]]["n_species"]:
            best[g["genus"]] = g
    for g in genera:
        g["counts"] = best[g["genus"]] is g


def sign_test(closer: int, farther: int) -> float:
    """The one-sided probability of at least ``closer`` successes in ``closer + farther`` fair draws."""
    n = closer + farther
    return sum(math.comb(n, k) for k in range(closer, n + 1)) / 2 ** n


def summarise(nodes: list[dict]) -> list[dict]:
    def age_class(node: dict) -> str:
        return next(name for limit, name in AGE_CLASSES if node["age"] < limit)

    out = []
    for which, chosen in (("matching", [n for n in nodes if n["matches"]]), ("all", nodes)):
        groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
        for n in chosen:
            for group, value in (("all", ""), ("source", n["source"]), ("phylum", n["phylum"]),
                                 ("age_class", age_class(n)), ("tree", n["tree"]),
                                 ("pinned", "yes" if n["pinned"] else "no")):
                groups[group, value].append(n)
        for (group, value), found in sorted(groups.items()):
            judged = [n for n in found if n["ages"]]
            covered = sum(n["covered"] for n in judged)
            out.append({"nodes": which, "group": group, "value": value, "n": len(found),
                        "median_error_factor": quantile([n["error_factor"] for n in found], 0.5),
                        "median_ratio": quantile([n["run_age"] / n["age"] for n in found], 0.5),
                        "with_interval": len(judged), "covered": covered,
                        "coverage": covered / len(judged) if judged else ""})
    return out


def verdicts(nodes: list[dict], genera: list[dict], legacy: Path | None) -> list[dict]:
    matching = [n for n in nodes if n["matches"]]
    out = []

    def add(metric: str, value: str, criterion: str, verdict: str) -> None:
        out.append({"metric": metric, "value": value, "criterion": criterion, "verdict": verdict})

    judged = [n for n in matching if n["ages"]]
    if judged:
        share = sum(n["covered"] for n in judged) / len(judged)
        add("G2.1", f"{share:.1%} of {len(judged)} nodes", f"{COVERAGE[0]:.0%} to {COVERAGE[1]:.0%}",
            "pass" if COVERAGE[0] <= share <= COVERAGE[1] else "fail")
    else:
        add("G2.1", "no node with an interval", f"{COVERAGE[0]:.0%} to {COVERAGE[1]:.0%}", "not computed")
    old = {} if legacy is None else {
        (r["tree"], r["part"], r["node"]): float(r["error_factor"]) for r in read_tsv(legacy / "nodes.tsv")
        if r["matches"] == "yes"}
    for source in SOURCES:
        found = [n for n in matching if n["source"] == source]
        value = f"{quantile([n['error_factor'] for n in found], 0.5):.3g} ({len(found)} nodes)" if found else "no nodes"
        both = [(n["error_factor"], old[key]) for n in found
                if (key := (n["tree"], n["part"], str(n["node"]))) in old]
        if not both:
            add(f"G2.2 {source}", value, "median error factor not above the legacy pipeline's",
                "no nodes" if not found else "not compared")
            continue
        ours, theirs = (quantile([pair[i] for pair in both], 0.5) for i in (0, 1))
        add(f"G2.2 {source}", f"{value}; {ours:.3g} against {theirs:.3g} on {len(both)} nodes in both",
            "median error factor not above the legacy pipeline's", "pass" if ours <= theirs else "fail")
    counted = Counter(g["closer_than_random"] for g in genera if g["counts"])
    p = sign_test(counted["yes"], counted["no"])
    add("G2.3", f"{counted['yes']} genera closer than random, {counted['no']} farther, {counted['tie']} ties; "
        f"p = {p:.2g}",
        f"p < 0.05 with at least {MIN_GENERA} eligible genera",
        "inconclusive" if counted.total() < MIN_GENERA else "pass" if p < 0.05 else "fail")
    return out


def score(args: argparse.Namespace, out: Path) -> None:
    """What the command line ``args`` asks for, written in ``out``."""
    chosen = [r for r in read_tsv(args.trees) if r["set"] == args.chosen and (not args.only or r["id"] in args.only)]
    if not chosen:
        raise ValueError(f"no {args.chosen} trees chosen from {args.trees}")
    base = args.trees.resolve().parent
    run = Run.of(args)
    numbers = run.numbers(args.replicates)
    point = dendropy.Tree.get(path=str(run.out / "grafted.tre"), schema="newick", preserve_underscores=True,
                              rooting="force-rooted")
    in_run = tips(point)
    genus_of = {r["unit_id"]: r["genus"] for r in rows(run.out / "units/representatives.tsv", ("unit_id", "genus"))
                if r["unit_id"] in in_run}
    units_of = defaultdict(list)
    for unit, genus in sorted(genus_of.items()):
        units_of[genus_name(genus)].append(unit)
    crown_age = {r["genus"]: r["crown_age"] for r in rows(run.out / "provenance.tsv", ("genus", "crown_age"))}
    sources = Sources(run, genus_of)
    crown_source = dict(sources.crown)
    index = TreeIndex(point)
    for genus in {genus_name(g) for g in genus_of.values() if MARK in g}:  # divided: no subtree of its own
        crown_age[genus], crown_source[genus] = index.age(index.mrca(units_of[genus])), "common_ancestor"

    loaded, tree_rows = [], []
    for row in chosen:
        dated = load_dated(base / row["file"], row["schema"], float(row["unit_ma"]))
        pinned = pinned_nodes(dated, base / f"calibrations/{row['id']}.tsv")
        n_tips = len(tips(dated))
        unit_of, left_out = shared_species(dated, base / f"mappings/{row['id']}.tsv", in_run)
        tree_rows.append({"tree": row["id"], "part": row["part"], "tips": n_tips, "shared_species": len(unit_of),
                          **{c: left_out[c] for c in ("mapped", "not_in_run", "shared_unit", "not_a_clade")}})
        if len(unit_of) >= 2:
            loaded.append((row, relabel(dated, unit_of), pinned, tree_rows[-1]))
    wanted = {unit for _, dated, _, _ in loaded for unit in tips(dated)}
    if not wanted:
        raise ValueError("no dated tree shares two species with the run")
    prune(point, wanted)

    nodes, genera = [], []
    for row, dated, pinned, about in loaded:
        units = tips(dated)
        ours = copy_of(point, units)
        found = score_nodes(row, dated, ours, sources, pinned)
        nodes += found
        genera += genus_scores(row, dated, ours, sources, units_of, crown_age, crown_source)
        # above the genera: one species for each, the first by name
        first = {}
        for unit in sorted(units):
            first.setdefault(genus_name(genus_of[unit]), unit)
        order = sorted(units)
        about.update(nodes=len(found), matching=sum(n["matches"] for n in found),
                     clade_distance=clade_distance(dated, ours), genera=len(first),
                     genus_clade_distance=clade_distance(*(copy_of(t, set(first.values())) for t in (dated, ours)))
                     if len(first) > 2 else math.nan,
                     patristic=spearman(patristic(dated, order), patristic(ours, order)))
    one_per_genus(genera)
    if numbers:
        with TemporaryDirectory() as folder:
            for r, tree in run.replicates(numbers, Path(folder), wanted):
                lost = wanted - tips(tree)
                if lost:
                    raise ValueError(f"replicate {r} lacks {len(lost)} units of the point tree: "
                                     f"{', '.join(sorted(lost)[:5])}")
                index = TreeIndex(prune(tree, wanted))
                for n in nodes:
                    n["ages"].append(index.age(index.mrca(n["species"].split(";"))))
    for n in nodes:
        n["replicates"] = len(n["ages"])
        if n["ages"]:
            n["median"], n["lower"], n["upper"] = (quantile(n["ages"], q) for q in (0.5, 0.025, 0.975))
            n["covered"] = n["lower"] <= n["age"] <= n["upper"]

    def plain(table: list[dict], columns: tuple[str, ...]) -> list[dict]:
        return [{c: {True: "yes", False: "no"}[v] if isinstance(v := r.get(c, ""), bool) else v for c in columns}
                for r in table]

    judged = verdicts(nodes, genera, args.legacy)
    for name, table, columns in (("nodes", nodes, NODE_COLUMNS), ("genera", genera, GENUS_COLUMNS),
                                 ("trees", tree_rows, TREE_COLUMNS), ("summary", summarise(nodes), SUMMARY_COLUMNS),
                                 ("verdict", judged, VERDICT_COLUMNS)):
        write_rows(out / f"{name}.tsv", plain(table, columns), columns)
    for v in judged:
        print(f"{v['metric']}\t{v['value']}\t{v['verdict']}")
    if args.chosen != "test":
        print("These are calibration trees: the verdicts show that the script works and judge nothing.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Score a run against independent dated trees (#157 to #159).")
    add_run_arguments(parser)
    parser.set_defaults(records=None)
    parser.add_argument("--out", type=Path, required=True, help="folder for the results, outside outdir")
    parser.add_argument("--trees", type=Path, default=HERE.parent / "scoring.tsv", help="the table of dated trees")
    parser.add_argument("--set", choices=("calibration", "test"), default="calibration", dest="chosen",
                        help="which trees; the test set only for a release")
    parser.add_argument("--only", nargs="+", help="ids of trees")
    parser.add_argument("--replicates", default="all", help="all (default), none, or numbers such as 1,2,5-10")
    parser.add_argument("--legacy", type=Path, help="results of this script for the legacy pipeline (G2.2)")
    args = parser.parse_args(argv)
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    try:
        with publish(args.out, [f"{name}.tsv" for name in ("verdict", "summary", "nodes", "genera", "trees")]) as out:
            score(args, out)
    except (Incomplete, ValueError, OSError, csv.Error) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
