"""Score a run against dated trees from outside its sources: topology, ages, intervals and genus trees (#157 to #159).

    PYTHONPATH=src python data/validation/scripts/score_trees.py OUTDIR --out FOLDER
        (--manifest manifest.json | --configfile config/config.yaml ...)
        [--trees data/validation/scoring.tsv] [--set calibration|test] [--only ID ...]
        [--replicates all|none|1,2,5-10] [--placed] [--run-files run_files.json]
        [--shared-with OTHER_OUTDIR] [--legacy FOLDER]

Computes G2.1 to G2.3 as ``data/gates/gate-1/GATE.md`` declares them. Reads the run's folder and never writes to it, and
asks no web service. The test set is scored only with ``--set test``, once per release (#161).

Shared species. A tip of a dated tree is a species, matched to units through ``mappings/<id>.tsv`` (#24); outgroups are
left out. Each species is represented by one unit in ``grafted.tre``, of those in which more than half of the records
with a species name have its name (``bin_names.tsv``) the one with most of its records, by the same count. A unit that
two species of a tree map to stands for neither. Several tips of one species count as one if they form a clade, and are
left out otherwise.

Placed units. The verdicts are on ``grafted.tre``, without the units placed after grafting: their ages are not those of
the backbone or of a genus tree. But many were placed because they did not fit their genus, and the genera that remain
are clades by construction, so leaving them out can flatter the run. ``--placed`` scores ``timegraft.tre`` with them, as
a report next to the verdicts (nodes that hold one have the source ``placed``; G2.3 is not computed), and ``trees.tsv``
always gives the species that only placed units have (``only_placed``) and the genera, by the species' names, that are
not clades in the dated tree and in the run.

Nodes. A node of the dated tree is compared with the most recent common ancestor of the same species in the run. It
matches when that ancestor has no other shared species below it. G2.1 and G2.2 are taken over the nodes that match in
the point tree; the same figures over all nodes are given next to them, where a difference in topology counts as one in
age. ``pinned`` marks nodes whose calibration in the dated tree agrees with TimeTree, which are weaker evidence.

Sources of an age: ``timetree`` and ``interpolated`` for nodes of the backbone, and for nodes in a genus tree that of
the crown it is scaled to: ``timetree_crown`` or ``barcode_crown`` (and ``other_crown`` for the few crown ages set by
hand in the literature table, which G2.2 does not name; they are in ``summary.tsv``). The error factor of a node is
the larger of the two ages over the smaller.

Genera (G2.3). The quartet distance is taken over the quartets that the dated tree resolves. One with another split
costs 1; one that the tree compared leaves unresolved contradicts nothing and costs 2/3, what a guess among the three
splits costs on average, so that a tree gains nothing by resolving less or by guessing. A star has a distance of 2/3.
Edges of length 0 resolve nothing. If the dated tree resolves no quartet of a genus, the genus is a tie. A genus
that the run divided into graft units (#151) is one genus here, as ``data/gates/gate-1b/GATE.md`` fixes it: the tree
compared is that of all its units in ``grafted.tre``, wherever they are, its crown is their most recent common ancestor
(``crown_source`` is then ``common_ancestor``), and the random trees hold all those units.

The random trees have their root at the age of that common ancestor, also for a genus that is not divided. A genus whose
crown is at 0 is a star in the run and in every random tree, so it ties.

The legacy pipeline (G2.2). Both runs are scored over the units that both have: each with ``--shared-with`` the other's
output folder, first the legacy run and then this one with ``--legacy`` and the folder of the first scores. A node is
compared only if it has the same species, represented by the same units, in both scores and matches in both;
``pairs.tsv`` counts per source what is lost and why. Scores from other reference trees, mappings or units of time are
refused. G2.1 and G2.3 come from a scoring without ``--shared-with``, over all units of the run.

What counts for Gate 2. ``standing`` in ``verdict.tsv`` is ``official`` only for the whole declared test set of this
repository, with ``inventory.tsv`` and the tables it lists as they are in the commit that is checked out; with mappings
that ``mappings/summary.tsv`` ties to the BOLD package of ``bin_names.json`` and of the run's manifest; for a run
known by its manifest, whose files are those of a committed ``--run-files``; and for all its replicates. Anything else
is ``diagnostic``, with the reasons, also if it is consistent in itself. ``scoring.json`` records the inputs with their
checksums, the run, the settings and the replicates.

Writes ``nodes.tsv``, ``genera.tsv``, ``trees.tsv``, ``species.tsv`` (the unit that stands for each species),
``summary.tsv`` (ages and intervals per group of nodes), ``pairs.tsv``, ``scoring.json`` and ``verdict.tsv``.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import re
import subprocess
import sys
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import dendropy
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "iberia/baseline")]
from baseline import local_yule  # noqa: E402  (B2 of #135)
from bin_names import about_mappings, shares, table_of  # noqa: E402
from map_tips import read_tree  # noqa: E402
from run_files import run_files  # noqa: E402
from scoring_inventory import inventory, reference, sha256  # noqa: E402

from timegraft.backbone import names_in_table, read_backbone  # noqa: E402
from timegraft.graftunits import MARK, genus_name  # noqa: E402
from timegraft.placement import TreeIndex  # noqa: E402
from timegraft.quality import Incomplete, records_sha256, rows  # noqa: E402
from timegraft.replicates import write_rows  # noqa: E402
from timegraft.seqio import read_tsv  # noqa: E402
from timegraft.subtree import Run, add_run_arguments, prune, publish, tips  # noqa: E402
from timegraft.treeset import quantile  # noqa: E402
from timegraft.validation import spearman  # noqa: E402

MIN_SPECIES = 5          # of a genus, to be eligible (G2.3)
MIN_GENERA = 10
B2_TREES = 100
COVERAGE = (0.85, 0.98)  # G2.1
GUESS = 2 / 3            # cost of an unresolved quartet
ZERO = 1e-6              # Myr; ages are stored to 6 decimals
SOURCES = ("timetree", "interpolated", "timetree_crown", "barcode_crown")
LEGACY = HERE.parents[1] / "iberia/consistency/benchmark/legacy.yaml"
AGE_CLASSES = ((5, "below 5 Ma"), (20, "5 to 20 Ma"), (100, "20 to 100 Ma"), (math.inf, "100 Ma and older"))

NODE_COLUMNS = ("tree", "part", "node", "phylum", "n_species", "species", "units", "age", "run_age", "error_factor",
                "source", "genus", "matches", "pinned", "median", "lower", "upper", "replicates", "covered")
GENUS_COLUMNS = ("genus", "tree", "part", "n_species", "n_units", "crown_age", "crown_source", "quartet_distance", "b1",
                 "b2_median", "b2_lower", "b2_upper", "closer_than_random", "patristic",
                 "b2_patristic_median", "counts")
TREE_COLUMNS = ("tree", "part", "tips", "mapped", "shared_species", "not_in_run", "only_placed", "shared_unit",
                "mixed_unit", "not_a_clade", "nodes", "matching", "clade_distance", "genera", "genus_clade_distance",
                "patristic", "genera_with_two", "not_clades_in_dated", "not_clades_in_run", "not_clades_in_both")
SUMMARY_COLUMNS = ("nodes", "group", "value", "n", "median_error_factor", "median_ratio", "with_interval", "covered",
                   "coverage")
SPECIES_COLUMNS = ("tree", "part", "species", "tip", "unit")
PAIR_COLUMNS = ("source", "matching", "not_in_legacy", "other_species", "not_matching_in_legacy", "paired",
                "median_error_factor", "legacy_median_error_factor", "matching_in_legacy_only")
VERDICT_COLUMNS = ("metric", "value", "criterion", "verdict", "standing")
PRODUCTS = ("verdict.tsv", "scoring.json", "summary.tsv", "pairs.tsv", "nodes.tsv", "genera.tsv", "trees.tsv",
            "species.tsv")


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


def quartet_distance(states: np.ndarray, truth: np.ndarray) -> float:
    """The mean cost over the quartets that ``truth`` resolves: 1 for another split, ``GUESS`` for none; NaN if it
    resolves none."""
    counts = truth != 3
    if not counts.any():
        return math.nan
    found, truth = states[counts], truth[counts]
    return float(np.where(found == 3, GUESS, found != truth).mean())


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


def shared_species(tree: dendropy.Tree, mapping: Path, in_run: set[str], placed: set[str],
                   named: dict[str, dict] | None) -> tuple[dict[str, str], dict[str, tuple[str, str]], Counter]:
    """tip -> unit and unit -> (species, its genus) for the species of a dated tree that the run has, and how many
    species were left out and why. ``placed`` are the units that are only in ``timegraft.tre``, and ``named`` the
    names in each unit (``bin_names.tsv``; None: not known, and then not looked at)."""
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
    out, species_of = {}, {}
    for species, rows in sorted(of_species.items()):
        share = {} if named is None else shares(rows[0], named)
        present = {u: n for u, n in units[species].items() if u in in_run}
        own = {u: n for u, n in present.items() if claimed[u] == 1}
        pure = {u: n for u, n in own.items() if named is None or 2 * share[u][0] > share[u][1]}
        labels_of = sorted(r["tip"] for r in rows)
        if not present:
            left_out["only_placed" if placed & units[species].keys() else "not_in_run"] += 1
        elif not own:
            left_out["shared_unit"] += 1
        elif not pure:
            left_out["mixed_unit"] += 1
        elif len(labels_of) > 1 and frozenset(labels_of) not in clade:
            left_out["not_a_clade"] += 1
        else:
            unit = out[labels_of[0]] = min(pure, key=lambda u: (-(share[u][0] if share else pure[u]), u))
            species_of[unit] = species, (rows[0].get("col_name") or rows[0]["name"]).split()[0]
    return out, species_of, left_out


def not_clades(tree: dendropy.Tree, members: dict[str, set[str]]) -> set[str]:
    """The groups that the tree contradicts: some node has part of the group and others below it, and another part of
    the group outside. An unresolved node contradicts nothing, nor does an edge of length 0."""
    solid = clades(tree)
    return {name for name, group in members.items()
            if any(c & group and c - group and group - c for c in solid)}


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
        if not units <= self.genus_of.keys():
            return "placed", ""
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


def median(values: list[float]) -> float:
    """The median; unlike by interpolation, a value that is infinite counts as one that is larger than the others."""
    values = sorted(values)
    if not values:
        return math.nan
    low, high = values[(len(values) - 1) // 2], values[len(values) // 2]
    return low if low == high else (low + high) / 2


def error_factor(a: float, b: float) -> float:
    return math.inf if min(a, b) <= 0 else max(a, b) / min(a, b)


def score_nodes(row: dict, dated: dendropy.Tree, point: dendropy.Tree, sources: Sources, pinned: set[int],
                species_of: dict[str, tuple[str, str]]) -> list[dict]:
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
                    "n_species": len(units), "species": ";".join(sorted(species_of[u][0] for u in units)),
                    "units": ";".join(sorted(units)), "age": node.age_ma, "run_age": age,
                    "error_factor": error_factor(age, node.age_ma), "source": source, "genus": genus,
                    "matches": in_point[same] == units, "pinned": node.number in pinned, "ages": []})
    return out


def genus_scores(row: dict, dated: dendropy.Tree, point: dendropy.Tree, sources: Sources,
                 units_of: dict[str, list[str]], crown_age: dict[str, float], crown_source: dict[str, str]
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
            return quartet_distance(quartet_states(levels(tree, units)), states)

        crown = crown_age[genus]
        star = tree_of([(-1, 0.0, []), *((0, crown, [u]) for u in units)])
        rng = np.random.default_rng([159, zlib.crc32(genus.encode())])
        random_trees = [prune(tree_of(local_yule(units_of[genus], crown, rng)), set(units)) for _ in range(B2_TREES)]
        b2 = [distance(tree) for tree in random_trees]
        alike = [spearman(patristic(tree, units), far) for tree in random_trees]
        ours_distance, middle = distance(ours), median(b2)
        out.append({"genus": genus, "tree": row["id"], "part": row["part"], "n_species": len(units),
                    "n_units": len(units_of[genus]), "crown_age": crown,
                    "crown_source": crown_source.get(genus, ""), "quartet_distance": ours_distance,
                    "b1": distance(star), "b2_median": middle, "b2_lower": quantile(b2, 0.025),
                    "b2_upper": quantile(b2, 0.975),
                    "closer_than_random": "tie" if math.isnan(ours_distance)
                    or math.isclose(ours_distance, middle, abs_tol=1e-12)
                    else "yes" if ours_distance < middle else "no",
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
                        "median_error_factor": median([n["error_factor"] for n in found]),
                        "median_ratio": median([n["run_age"] / n["age"] for n in found]),
                        "with_interval": len(judged), "covered": covered,
                        "coverage": covered / len(judged) if judged else ""})
    return out


def pair_up(nodes: list[dict], legacy: list[dict[str, str]]) -> dict[str, dict]:
    """Per source of an age (that in this run), the nodes that match in both runs with the same species and units, and
    how many others there are and why. ``legacy`` is the ``nodes.tsv`` of the other scores."""
    old = {(r["tree"], r["part"], r["node"]): r for r in legacy}
    out = {source: {"source": source, **dict.fromkeys(PAIR_COLUMNS[1:], 0), "pairs": []} for source in SOURCES}
    here = set()
    for n in nodes:
        if not n["matches"]:
            continue
        key = (n["tree"], n["part"], str(n["node"]))
        here.add(key)
        if n["source"] not in out:
            continue
        about, other = out[n["source"]], old.get(key)
        about["matching"] += 1
        if other is None:
            about["not_in_legacy"] += 1
        elif (other["species"], other["units"]) != (n["species"], n["units"]):
            about["other_species"] += 1
        elif other["matches"] != "yes":
            about["not_matching_in_legacy"] += 1
        else:
            if not math.isclose(float(other["age"]), n["age"], abs_tol=2 * ZERO, rel_tol=0):
                raise ValueError(f"node {key} is {n['age']} Ma here and {other['age']} in the legacy scores")
            about["pairs"].append((round(n["error_factor"], 6), float(other["error_factor"])))   # as in the table
    for key, other in old.items():
        if other["matches"] == "yes" and key not in here and other["source"] in out:
            out[other["source"]]["matching_in_legacy_only"] += 1
    for about in out.values():
        pairs = about["pairs"]
        about["paired"] = len(pairs)
        about["median_error_factor"], about["legacy_median_error_factor"] = (
            median([p[i] for p in pairs]) for i in (0, 1))
    return out


def verdicts(nodes: list[dict], genera: list[dict], pairs: dict[str, dict] | None) -> list[dict]:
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
    for source in SOURCES:
        found = [n["error_factor"] for n in matching if n["source"] == source]
        value = f"{median(found):.3g} ({len(found)} nodes)" if found else "no nodes"
        about = pairs[source] if pairs else {"paired": 0}
        if not about["paired"]:
            add(f"G2.2 {source}", value, "median error factor not above the legacy pipeline's",
                "no nodes" if not found else "not compared")
            continue
        ours, theirs = about["median_error_factor"], about["legacy_median_error_factor"]
        add(f"G2.2 {source}", f"{value}; {ours:.3g} against {theirs:.3g} on the {about['paired']} nodes in both",
            "median error factor not above the legacy pipeline's", "pass" if ours <= theirs else "fail")
    counted = Counter(g["closer_than_random"] for g in genera if g["counts"])
    p = sign_test(counted["yes"], counted["no"])
    add("G2.3", f"{counted['yes']} genera closer than random, {counted['no']} farther, {counted['tie']} ties; "
        f"p = {p:.2g}",
        f"p < 0.05 with at least {MIN_GENERA} eligible genera",
        "inconclusive" if counted.total() < MIN_GENERA else "pass" if p < 0.05 else "fail")
    return out


# ------------------------------------------------------------------------------------ what was scored


def git(*args: str) -> bytes | None:
    done = subprocess.run(["git", "-C", str(REPO), *args], capture_output=True)
    return done.stdout if done.returncode == 0 else None


def commit() -> str:
    """The commit of this repository, with ``-dirty`` if tracked files differ from it; empty if there is none."""
    return (git("describe", "--always", "--dirty", "--abbrev=40", "--exclude=*") or b"").decode().strip()


def committed(path: Path) -> bool:
    """Whether the file is in this repository's commit with this content; being in the working tree is not enough."""
    path = path.resolve()
    return (path.is_file() and path.is_relative_to(REPO)
            and git("show", f"HEAD:{path.relative_to(REPO).as_posix()}") == path.read_bytes())


def about_reference(base: Path, trees: Path) -> list[str]:
    """Why the dated trees are not the declared set, as this repository has it at its commit; empty if they are."""
    if trees.resolve() != REPO / "data/validation/scoring.tsv":
        return ["not the dated trees of this repository"]
    out = [f"{name} is not committed" for name in ("scoring.tsv", "split.tsv", "inventory.tsv", "bin_names.tsv",
                                                   "bin_names.json", "mappings/summary.tsv")
           if not committed(base / name)]
    if not out and read_tsv(base / "inventory.tsv") != inventory(base):
        out.append("inventory.tsv is not up to date")
    if not out:
        about = json.loads((base / "bin_names.json").read_text())
        if about["bin_names_sha256"] != sha256(base / "bin_names.tsv"):
            out.append("bin_names.json is of another bin_names.tsv")
        out += [f"mappings: {why}" for why in about_mappings(base, about.get("package_sha256", ""))]
    return out


def about_scoring(args: argparse.Namespace, run: Run, numbers: list[int], chosen: list[dict], universe: set[str]
                  ) -> dict:
    """What ``scoring.json`` holds: the reference trees, the run, the settings, and why the scores are not those that
    Gate 2 judges, if they are not."""
    base = args.trees.resolve().parent
    used = [reference(base, row) for row in chosen]
    not_official, missing = about_reference(base, args.trees), []
    if (base / "inventory.tsv").is_file():
        listed = read_tsv(base / "inventory.tsv")
        for row in used:
            if row not in listed:
                raise ValueError(f"{' '.join(filter(None, (row['id'], row['part'])))}: its tree, mapping, calibrations "
                                 f"or settings are not those of {base / 'inventory.tsv'}")
        missing = [r["id"] for r in listed if r["scored"] == "no" and r["set"] == args.chosen]
        if [r for r in listed if r["scored"] == "yes" and r["set"] == args.chosen and r not in used]:
            not_official.append("not all trees of the set")
    if args.chosen != "test":
        not_official.append("calibration trees")
    if not (base / "bin_names.tsv").is_file():
        not_official.append("BINs of mostly another species were not left out")
    if args.placed:
        not_official.append("with placed units")
    if not args.manifest:            # that it is of this run is for --run-files to show, below
        not_official.append("the run is not known by its manifest")
    if not (code := commit()) or code.endswith("-dirty"):
        not_official.append("the scripts are not those of a commit")
    manifest = json.loads(args.manifest.read_text()) if args.manifest else {}
    package = ((manifest.get("inputs") or {}).get("bold_package") or {}).get("sha256") or ""
    if (base / "bin_names.json").is_file() and args.manifest:
        names_from = json.loads((base / "bin_names.json").read_text()).get("package_sha256")
        if not package or package != names_from:
            not_official.append("the run is not known to be of the BOLD package that the BINs were taken from")
    if args.run_files:
        found, listed_files = run_files(run.out, args.manifest, run.backbone), json.loads(args.run_files.read_text())
        wrong = sorted(name for name in found["files"].keys() | listed_files["files"].keys()
                       if found["files"].get(name) != listed_files["files"].get(name))
        if found["manifest_sha256"] != listed_files["manifest_sha256"] or wrong:
            raise ValueError(f"{args.run_files} is of another run than {run.out} with {args.manifest}: "
                             f"{', '.join(wrong[:5]) or 'the manifest'}")
        if not committed(args.run_files):
            not_official.append(f"{args.run_files.name} is not committed")
    else:
        not_official.append("nothing ties the files of the run to its manifest (--run-files)")
    names = ("grafted.tre", "timegraft.tre", "units_placed.tsv", "provenance.tsv", "units/representatives.tsv",
             "backbone/node_ages.tsv", "replicates/seeds.tsv")
    return {
        "commit": code,
        "scripts": {name: sha256(path) for name, path in (
            *((name, HERE / name) for name in ("score_trees.py", "map_tips.py", "bin_names.py", "run_files.py",
                                               "scoring_inventory.py")),
            ("baseline.py", HERE.parents[1] / "iberia/baseline/baseline.py"))},
        "settings": {"set": args.chosen, "only": args.only or [], "min_species": MIN_SPECIES, "min_genera": MIN_GENERA,
                     "b2_trees": B2_TREES, "coverage": COVERAGE, "zero": ZERO, "unresolved_quartet": GUESS,
                     "placed": args.placed},
        "reference": used,
        "declared_but_not_scored": missing,
        "run": {"outdir": str(run.out.resolve()), "manifest_sha256": sha256(args.manifest) if args.manifest else "",
                "commit": manifest.get("code", {}).get("commit", ""),
                "records_sha256": records_sha256(manifest), "bold_package_sha256": package,
                "configuration": manifest.get("configuration", {}).get("effective", {}),
                "files": {name: sha256(run.out / name) for name in names},
                "run_files_sha256": sha256(args.run_files) if args.run_files else ""},
        "replicates": {"scored": numbers, "in_run": run.settings.n},
        "shared_with": {"outdir": str(args.shared_with.resolve()),
                        "grafted_sha256": sha256(args.shared_with / "grafted.tre")} if args.shared_with else None,
        "units": {"n": len(universe), "sha256": hashlib.sha256("\n".join(sorted(universe)).encode()).hexdigest()},
        "not_official": not_official}


def has_settings(cfg: dict, wanted: dict) -> bool:
    """Whether every setting of the overlay ``wanted`` has that value in ``cfg``."""
    return all(key in cfg and (has_settings(cfg[key], value) if isinstance(value, dict) and isinstance(cfg[key], dict)
                               else cfg[key] == value) for key, value in wanted.items())


def read_legacy(folder: Path, ours: dict) -> tuple[list[dict[str, str]], list[str]]:
    """The nodes of the legacy scores, and why a comparison with them is not the one that Gate 2 judges. Scores from
    other reference trees are refused."""
    path = folder / "scoring.json"
    if not path.is_file():
        raise ValueError(f"no {path}: it does not say what these legacy scores were made from")
    theirs = json.loads(path.read_text())
    if theirs["reference"] != ours["reference"]:
        raise ValueError(f"the scores in {folder} are of other dated trees, mappings, calibrations or units of time")
    # through JSON, as the other side came
    if (theirs["settings"], theirs["scripts"]) != tuple(json.loads(json.dumps([ours["settings"], ours["scripts"]]))):
        raise ValueError(f"the scores in {folder} were made with another version or other settings of the scripts")
    # another run may well have given the same tree, so the tree does not tell
    if theirs["run"]["outdir"] == ours["run"]["outdir"] or (
            ours["run"]["manifest_sha256"] and theirs["run"]["manifest_sha256"] == ours["run"]["manifest_sha256"]):
        raise ValueError(f"the scores in {folder} are of this same run")
    reasons = [f"legacy scores: {why}" for why in theirs["not_official"]]
    if not (ours["shared_with"] and theirs["shared_with"]
            and ours["shared_with"]["grafted_sha256"] == theirs["run"]["files"]["grafted.tre"]
            and theirs["shared_with"]["grafted_sha256"] == ours["run"]["files"]["grafted.tre"]):
        reasons.append("the two runs were not scored over the units they share")
    if not has_settings(theirs["run"]["configuration"], yaml.safe_load(LEGACY.read_text())):
        reasons.append(f"the other run is not known to have the settings of {LEGACY.name}")
    if not (theirs["run"]["records_sha256"] and ours["run"]["records_sha256"]):
        reasons.append("the records of the two runs are not both known")
    elif theirs["run"]["records_sha256"] != ours["run"]["records_sha256"]:
        reasons.append("the two runs have other records")
    return read_tsv(folder / "nodes.tsv"), reasons


def standing(metric: str, about: dict, legacy_reasons: list[str] | None) -> str:
    """``official`` if a verdict is the one that Gate 2 judges, and otherwise why it is not."""
    reasons = list(about["not_official"])
    if len(about["replicates"]["scored"]) != about["replicates"]["in_run"] or not about["replicates"]["scored"]:
        reasons.append("not all replicates")
    if metric.startswith("G2.2"):
        reasons += ["no legacy scores"] if legacy_reasons is None else legacy_reasons
    elif about["shared_with"]:
        reasons.append("only units shared with another run")
    return f"diagnostic: {'; '.join(reasons)}" if reasons else "official"


def score(args: argparse.Namespace, out: Path) -> None:
    """What the command line ``args`` asks for, written in ``out``."""
    chosen = [r for r in read_tsv(args.trees) if r["set"] == args.chosen and (not args.only or r["id"] in args.only)]
    if not chosen:
        raise ValueError(f"no {args.chosen} trees chosen from {args.trees}")
    base = args.trees.resolve().parent
    run = Run.of(args)
    numbers = run.numbers(args.replicates)
    tree_file = "timegraft.tre" if args.placed else "grafted.tre"
    point = dendropy.Tree.get(path=str(run.out / tree_file), schema="newick",
                              preserve_underscores=True, rooting="force-rooted")
    in_run = tips(point)
    placed = {r["unit_id"] for r in read_tsv(run.out / "units_placed.tsv")
              if r["status"] in ("placed", "genus_stem")}
    named = table_of(base / "bin_names.tsv") if (base / "bin_names.tsv").is_file() else None
    if args.shared_with:
        other = dendropy.Tree.get(path=str(args.shared_with / tree_file), schema="newick",
                                  preserve_underscores=True, rooting="force-rooted")
        universe = in_run & tips(other)
    else:
        universe = in_run
    about_run = about_scoring(args, run, numbers, chosen, universe)
    legacy, legacy_reasons = read_legacy(args.legacy, about_run) if args.legacy else (None, None)
    genus_of = {r["unit_id"]: r["genus"] for r in rows(run.out / "units/representatives.tsv", ("unit_id", "genus"))
                if r["unit_id"] in in_run - placed}     # a unit set aside is still in the table, with its old genus
    units_of = defaultdict(list)
    for unit, genus in sorted(genus_of.items()):
        units_of[genus_name(genus)].append(unit)
    sources = Sources(run, genus_of)
    crown_source = dict(sources.crown)
    crown_source.update({genus_name(g): "common_ancestor" for g in genus_of.values() if MARK in g})  # divided
    index = TreeIndex(point)
    crown_age = {genus: index.age(index.mrca(units)) for genus, units in units_of.items() if len(units) >= MIN_SPECIES}

    loaded, tree_rows, species = [], [], []
    for row in chosen:
        dated = load_dated(base / row["file"], row["schema"], float(row["unit_ma"]))
        pinned = pinned_nodes(dated, base / f"calibrations/{row['id']}.tsv")
        n_tips = len(tips(dated))
        unit_of, species_of, left_out = shared_species(dated, base / f"mappings/{row['id']}.tsv", universe,
                                                       placed - in_run, named)
        species += [{"tree": row["id"], "part": row["part"], "species": species_of[unit][0], "tip": tip, "unit": unit}
                    for tip, unit in unit_of.items()]
        reasons = ("mapped", "not_in_run", "only_placed", "shared_unit", "mixed_unit", "not_a_clade")
        tree_rows.append({"tree": row["id"], "part": row["part"], "tips": n_tips, "shared_species": len(unit_of),
                          **{c: left_out[c] for c in reasons}})
        if len(unit_of) >= 2:
            loaded.append((row, relabel(dated, unit_of), pinned, species_of, tree_rows[-1]))
    wanted = {unit for _, dated, *_ in loaded for unit in tips(dated)}
    if not wanted:
        raise ValueError("no dated tree shares two species with the run")
    prune(point, wanted)

    nodes, genera = [], []
    for row, dated, pinned, species_of, about in loaded:
        units = tips(dated)
        ours = copy_of(point, units)
        found = score_nodes(row, dated, ours, sources, pinned, species_of)
        nodes += found
        if not args.placed:
            genera += genus_scores(row, dated, ours, sources, units_of, crown_age, crown_source)
        # above the genera: one species for each, the first by name
        first, members = {}, defaultdict(set)
        for unit in sorted(units):
            first.setdefault(genus_name(genus_of[unit]) if unit in genus_of else species_of[unit][1], unit)
            members[species_of[unit][1]].add(unit)
        members = {genus: group for genus, group in members.items() if len(group) > 1}
        broken, ours_broken = not_clades(dated, members), not_clades(ours, members)
        order = sorted(units)
        about.update(nodes=len(found), matching=sum(n["matches"] for n in found),
                     clade_distance=clade_distance(dated, ours), genera=len(first),
                     genus_clade_distance=clade_distance(*(copy_of(t, set(first.values())) for t in (dated, ours)))
                     if len(first) > 2 else math.nan,
                     patristic=spearman(patristic(dated, order), patristic(ours, order)),
                     genera_with_two=len(members), not_clades_in_dated=len(broken), not_clades_in_run=len(ours_broken),
                     not_clades_in_both=len(broken & ours_broken))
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
                    n["ages"].append(index.age(index.mrca(n["units"].split(";"))))
    for n in nodes:
        n["replicates"] = len(n["ages"])
        if n["ages"]:
            n["median"], n["lower"], n["upper"] = (quantile(n["ages"], q) for q in (0.5, 0.025, 0.975))
            n["covered"] = n["lower"] <= n["age"] <= n["upper"]

    def plain(table: list[dict], columns: tuple[str, ...]) -> list[dict]:
        return [{c: {True: "yes", False: "no"}[v] if isinstance(v := r.get(c, ""), bool) else v for c in columns}
                for r in table]

    pairs = None if legacy is None else pair_up(nodes, legacy)
    judged = verdicts(nodes, genera, pairs)
    if args.placed:
        judged = [v for v in judged if v["metric"] != "G2.3"]
    for v in judged:
        v["standing"] = standing(v["metric"], about_run, legacy_reasons)
    for name, table, columns in (("nodes", nodes, NODE_COLUMNS), ("genera", genera, GENUS_COLUMNS),
                                 ("trees", tree_rows, TREE_COLUMNS), ("species", species, SPECIES_COLUMNS),
                                 ("summary", summarise(nodes), SUMMARY_COLUMNS),
                                 ("pairs", list((pairs or {}).values()), PAIR_COLUMNS),
                                 ("verdict", judged, VERDICT_COLUMNS)):
        write_rows(out / f"{name}.tsv", plain(table, columns), columns)
    (out / "scoring.json").write_text(json.dumps(about_run, indent=2) + "\n")
    for v in judged:
        print(f"{v['metric']}\t{v['value']}\t{v['verdict']}\t{v['standing']}")
    if not any(v["standing"] == "official" for v in judged):
        print("None of these verdicts is one of Gate 2: they are diagnostic and judge nothing.")
    if about_run["declared_but_not_scored"]:
        print("Declared for this set, without a dated tree to score:",
              ", ".join(about_run["declared_but_not_scored"]))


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
    parser.add_argument("--run-files", type=Path, help="run_files.json of the build, from run_files.py: needed for an "
                        "official verdict; every file of the run is then checked")
    parser.add_argument("--placed", action="store_true",
                        help="score timegraft.tre, with the units placed after grafting: a report, not a verdict")
    parser.add_argument("--shared-with", type=Path, metavar="OTHER_OUTDIR",
                        help="score only units that are also in grafted.tre of this other run (for G2.2)")
    parser.add_argument("--legacy", type=Path, help="results of this script for the legacy pipeline (G2.2)")
    args = parser.parse_args(argv)
    if args.run_files and not args.manifest:
        parser.error("--run-files goes with --manifest")
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    try:
        with publish(args.out, PRODUCTS) as out:
            score(args, out)
    except (Incomplete, ValueError, OSError, csv.Error) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
