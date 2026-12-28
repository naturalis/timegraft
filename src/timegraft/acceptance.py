"""Checks of whole trees, before a finished build is handed over (#265).

    python -m timegraft.acceptance OUTDIR (--manifest manifest.json | --configfile config.yaml ...) --out checks.tsv
        [--replicates 1,50,100] [--taxa 100] [--seed 265]

The quality report (``timegraft.quality``, #153) checks the parts that a tree set is stored in. This assembles some
replicates whole, one at a time, with the placed units on them, and checks the trees themselves, and the point tree:

- ``newick``: written out and read again they are one well-formed tree, every edge has a length that is finite and not
  negative (that of the root may be left out), and all tips are equally far from the root;
- ``tips``: no tip twice, and exactly the units of the genus subtrees, the genera of one unit and the placed units;
- ``genus_crowns``: the common ancestor of the units of every genus subtree has the crown age that is stored next to it,
  or, where that does not fit under the genus's stem in this replicate, the age it is scaled down to;
- ``stored_crowns``: that crown age is the depth of the stored subtree;
- ``backbone_ages``: every node of the backbone has the same age in the tree, down from the start of the root edge;
- ``backbone_clades``: the tree groups the genera as the backbone does, and in no other way. Edges shorter than the
  tolerance do not count: they are how a polytomy may be written;
- ``subtrees``: ``timegraft.subtree`` gives the same tree for a random set of units, up to ``--taxa`` each of the genus
  subtrees, of those placed by similarity and of those placed on the stem of their genus, as pruning the whole one.
  Both are first checked as under ``newick`` and ``tips``;
- ``run_identity``: the settings are those of the ``manifest.json`` in OUTDIR. If not, the status is ``not verified``:
  the other checks still say whether the trees fit their parts, but this is then no validation of a release;
- ``build_unchanged``: nothing in OUTDIR was written, by name, size and time of modification.

Ages are compared within ``TOLERANCE`` of the height of the tree. Where a placed unit belongs is not checked, only that
the whole tree and the subtree agree on it. The trees are measured by the code here and in ``timegraft.quality``, not by
the code that assembles them. Exit status 0 if none fails, 1 if a check fails, 2 if something
cannot be read or a check had nothing to compare.
"""

from __future__ import annotations

import argparse
import hashlib
import logging
import math
import random
import sys
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Iterable, Iterator

import dendropy
from dendropy.utility.error import DataParseError

from timegraft.backbone import read_backbone
from timegraft.deep import deep_trees
from timegraft.quality import IN_TREE, NOT_PLACED, Incomplete, clades, rows, tip_labels
from timegraft.replicates import newick, write_rows
from timegraft.seqio import read_tsv
from timegraft.subtree import Run, add_run_arguments, prune

log = logging.getLogger(__name__)

COLUMNS = ("tree", "check", "status", "compared", "detail")
TOLERANCE = 1e-6          # of the height of the tree: ages in the stored parts are rounded


class Flat:
    """A tree as arrays in preorder, for the ages of common ancestors."""

    def __init__(self, tree: dendropy.Tree):
        self.parent: list[int] = []
        self.depth: list[float] = []         # below the start of the root edge
        self.last: list[int] = []            # the last node below each
        self.tip: dict[str, int] = {}
        at: dict[int, int] = {}
        for i, node in enumerate(tree.preorder_node_iter()):
            up = at[id(node.parent_node)] if node.parent_node is not None else -1
            at[id(node)] = i
            self.parent.append(up)
            self.depth.append((self.depth[up] if up >= 0 else 0.0) + (node.edge.length or 0.0))
            self.last.append(i)
            if node.is_leaf():
                self.tip[node.taxon.label] = i
        for i in range(len(self.parent) - 1, 0, -1):
            self.last[self.parent[i]] = max(self.last[self.parent[i]], self.last[i])
        self.height = max(self.depth[i] for i in self.tip.values())

    def age(self, names: Iterable[str]) -> float:
        """The age of the common ancestor of the tips ``names``."""
        found = [self.tip[name] for name in names]
        node, end = min(found), max(found)
        while self.last[node] < end:
            node = self.parent[node]
        return self.height - self.depth[node]

    def groups(self, name_of: dict[str, str]) -> dict[int, tuple[float, float, str]]:
        """The groups of the tree pruned to the tips in ``name_of``, under the names it gives them: for each, the age of
        its common ancestor, the length of the edge above it in the pruned tree (infinite for all tips together) and
        its first two names. The key is the same for the same names in any tree."""
        n = len(self.parent)
        key, size, some = [0] * n, [0] * n, [()] * n
        for tip, name in name_of.items():
            i = self.tip[tip]
            key[i] = int.from_bytes(hashlib.blake2b(name.encode(), digest_size=16).digest(), "big")
            size[i], some[i] = 1, (name,)
        age: dict[int, float] = {}
        for i in range(n - 1, -1, -1):       # children come after their parent, so the common ancestor is met first
            if size[i]:
                age.setdefault(key[i], self.height - self.depth[i])
            if (up := self.parent[i]) >= 0:
                key[up] ^= key[i]
                size[up] += size[i]
                some[up] = (some[i] + some[up])[:2]
        above, found = [math.inf] * n, {}
        for i, up in enumerate(self.parent):
            if up >= 0:
                above[i] = above[up] if key[i] == key[up] else age.get(key[up], math.inf)
            if size[i] > 1:
                found[key[i]] = (age[key[i]], above[i] - age[key[i]], f"{size[i]} with {' and '.join(some[i])}")
        return found


def unsound(tree: dendropy.Tree) -> tuple[list[str], list[str]]:
    """The tip labels of ``tree`` as it is written, and what is wrong with its form and its branch lengths."""
    root = tree.seed_node.edge.length            # counts in PD, and is not looked at by ``clades``
    wrong = [] if root is None or 0 <= root < math.inf else [f"root edge of length {root}"]
    labels: list[str] = []
    try:
        text = newick(tree)
        labels = tip_labels(text, dated=True)
        clades(text)
    except ValueError as err:
        wrong.append(str(err))
    return labels, wrong


def genus_parts(paths: Iterable[Path], replicate: int | None = None) -> Iterator[tuple[str, str, float]]:
    """genus, subtree and crown age, from the tables of the point tree or of one replicate."""
    columns = ("genus", "newick", "crown_age") + (("replicate",) if replicate is not None else ())
    for path in paths:
        for row in rows(path, columns):
            if row["newick"] and (replicate is None or int(row["replicate"]) == replicate):
                yield row["genus"], row["newick"], float(row["crown_age"])


class Report:
    def __init__(self) -> None:
        self.rows: list[dict] = []

    def add(self, tree: str, check: str, compared: int, wrong: list[str]) -> None:
        """``wrong`` says what does not agree; a check that compared nothing has not passed."""
        status = "fail" if wrong else "pass" if compared else "empty"
        detail = "; ".join(wrong[:5]) + (f"; and {len(wrong) - 5} more" if len(wrong) > 5 else "")
        self.rows.append(dict(zip(COLUMNS, (tree, check, status, compared, detail))))
        log.info("%s, %s: %s, %d compared%s", tree, check, status, compared, f" ({detail})" if detail else "")


def limit(crown: float, stem: float, point_stem: float | None, cap: float) -> float:
    """The age of a genus crown on a ``stem``: as stored, or where that is above ``cap`` of the stem scaled down to it.
    A genus that is above it on the stem of the point tree keeps its share of the stem."""
    share = min(max(cap, crown / point_stem if point_stem else 0.0), 1.0)
    return min(crown, share * stem)


def check_tree(report: Report, name: str, tree: dendropy.Tree, backbone: dendropy.Tree, parts: list[tuple[str, str, float]],
               singles: dict[str, str], others: list[str], point_stems: dict[str, float] | None, cap: float) -> None:
    """``tree`` against the parts it was made of and its ``others``, the tips that are in no part; ``point_stems`` is
    None for the point tree, whose crowns all fit."""
    stems = Flat(backbone)
    near = TOLERANCE * max(1.0, stems.height)
    parts = [p for p in parts if p[0] in stems.tip]
    units = {genus: tip_labels(subtree) for genus, subtree, _ in parts}
    several = [p for p in parts if len(units[p[0]]) > 1]
    wrong = []
    for genus, subtree, crown in several:
        try:
            depth = clades(subtree)[0][2]
            if not abs(depth - crown) <= near:
                wrong.append(f"{genus}: depth {depth:.6g}, crown age {crown:.6g}")
        except ValueError as err:
            wrong.append(f"{genus}: {err}")
    report.add(name, "stored_crowns", len(several), wrong)

    labels, wrong = unsound(tree)
    report.add(name, "newick", len(labels), wrong)
    if wrong:
        return
    flat = Flat(tree)
    units |= {genus: [unit] for genus, unit in singles.items() if genus in stems.tip and genus not in units}
    expected = [u for found in units.values() for u in found] + others
    wrong = [f"{len(labels) - len(set(labels))} tips twice"] if len(set(labels)) < len(labels) else []
    if len(set(expected)) < len(expected):
        wrong.append(f"{len(expected) - len(set(expected))} units in two parts")
    wrong += [f"{u} is missing" for u in sorted(set(expected) - set(labels))]
    wrong += [f"{u} is in no part" for u in sorted(set(labels) - set(expected))]
    report.add(name, "tips", len(labels), wrong)
    if wrong:
        return

    wrong = []
    for genus, _, crown in several:
        if point_stems is not None:
            tip = stems.tip[genus]
            crown = limit(crown, stems.depth[tip] - stems.depth[stems.parent[tip]], point_stems.get(genus), cap)
        age = flat.age(units[genus])
        if not abs(age - crown) <= near:
            wrong.append(f"{genus}: {age:.6g} in the tree, {crown:.6g} expected")
    report.add(name, "genus_crowns", len(several), wrong)

    # the common ancestors of tips next to each other are all the nodes of the backbone; not of the tree, which may have
    # nodes that the backbone lacks
    units |= {genus: [genus] for genus in stems.tip.keys() & set(others) - units.keys()}     # kept without units
    filled = [genus for genus, _ in sorted(stems.tip.items(), key=lambda item: item[1]) if genus in units]
    wrong = []
    if not abs(stems.height - flat.height) <= near:
        wrong.append(f"start of the root edge: {flat.height:.6g} in the tree, {stems.height:.6g} in the backbone")
    for a, b in zip(filled, filled[1:]):
        there, here = stems.age((a, b)), flat.age((units[a][0], units[b][0]))
        if not abs(there - here) <= near:
            wrong.append(f"{a} and {b}: {here:.6g} in the tree, {there:.6g} in the backbone")
    report.add(name, "backbone_ages", max(len(filled) - 1, 0), wrong)

    # one unit for each genus will do, as the crowns are known to be below the backbone
    there, here = stems.groups({genus: genus for genus in filled}), flat.groups({units[g][0]: g for g in filled})
    wrong = []
    for one, other, only in ((here, there, "is no clade of the backbone"), (there, here, "is no clade of the tree")):
        wrong += [f"{names}, age {age:.6g}, {only}" for key, (age, edge, names) in one.items()
                  if key not in other and edge > 2 * near]
    wrong += [f"{names}: {age:.6g} in the tree, {there[key][0]:.6g} in the backbone"
              for key, (age, _, names) in here.items() if key in there and not abs(age - there[key][0]) <= near]
    report.add(name, "backbone_clades", len(here), wrong)


def pruned(tree: dendropy.Tree, wanted: set[str], what: str) -> tuple[dendropy.Tree, list[str]]:
    """``tree`` pruned to ``wanted``, and what is wrong with it: ``differences`` can only compare sound trees."""
    if lacking := wanted - {leaf.taxon.label for leaf in tree.leaf_node_iter()}:
        return tree, [f"{what} lacks {len(lacking)} units of the point tree, as {min(lacking)}"]
    tree = prune(tree, wanted)
    labels, wrong = unsound(tree)
    if not wrong and sorted(labels) != sorted(wanted):
        wrong = [f"{len(labels)} tips for {len(wanted)} units"]
    return tree, [f"{what}: {w}" for w in wrong]


def differences(one: dendropy.Tree, other: dendropy.Tree) -> tuple[int, list[str]]:
    """Whether two dated trees are the same: the age of the common ancestor of every pair of tips and the distance of
    every tip to the start of the root edge. Together these say all of a tree whose tips are equally old."""
    a, b = Flat(one), Flat(other)
    if a.tip.keys() != b.tip.keys():
        return 0, [f"{len(a.tip.keys() ^ b.tip.keys())} tips are in one of the trees only"]
    near = TOLERANCE * max(1.0, a.height)
    names = sorted(a.tip)
    wrong = [f"{n}: {a.depth[a.tip[n]]:.6g} and {b.depth[b.tip[n]]:.6g} to the root" for n in names
             if not abs(a.depth[a.tip[n]] - b.depth[b.tip[n]]) <= near]
    pairs = 0
    for x, y in combinations(names, 2):
        pairs += 1
        if not abs(a.age((x, y)) - b.age((x, y))) <= near:
            wrong.append(f"{x} and {y}: {a.age((x, y)):.6g} whole, {b.age((x, y)):.6g} by timegraft.subtree")
    return pairs, wrong


def state(folder: Path) -> dict[str, tuple[int, int]]:
    return {str(p.relative_to(folder)): (p.stat().st_size, p.stat().st_mtime_ns)
            for p in folder.rglob("*") if p.is_file()}


def accept(run: Run, numbers: list[int], taxa: int, seed: int) -> list[dict]:
    """The checks on the point tree and the replicates ``numbers`` of ``run``."""
    report = Report()
    own = run.settings_from == "manifest"
    report.rows.append(dict(zip(COLUMNS, ("build", "run_identity", "pass" if own else "not verified", int(own), {
        "manifest": "", "unverified": "settings from configuration files",
        "manifest_unverified": "the output folder has no manifest.json to compare the one given with"}[run.settings_from]))))
    before = state(run.out)
    singles = {r["genus"]: r["unit_id"] for r in read_tsv(run.out / "genera/singles.tsv")}
    if strange := {r["status"] for r in run.placements} - {*IN_TREE, *NOT_PLACED}:
        raise ValueError(f"units_placed.tsv has a status that is not known here: {', '.join(sorted(strange))}")
    placed = [r["unit_id"] for r in run.placements if r["status"] in IN_TREE]
    tables = sorted((run.out / "replicates/genus").glob("shard_*.tsv.gz"))
    point_parts = list(genus_parts(sorted((run.out / "subtrees").glob("shard_*.tsv"))))
    point_backbone = read_backbone(run.backbone)
    point_stems = {leaf.taxon.label: leaf.edge.length for leaf in point_backbone.leaf_node_iter()}
    if not run.prune_empty:                      # the genera without units are tips under their own name
        placed += sorted(point_stems.keys() - singles.keys() - {genus for genus, _, _ in point_parts})
    point = run.point()
    check_tree(report, "point", point, point_backbone, point_parts, singles, placed,
               None, run.cap_fraction)

    in_tree = {leaf.taxon.label for leaf in point.leaf_node_iter()}
    del point
    how = {r["unit_id"]: r["status"] == "genus_stem" for r in run.placements}
    rng = random.Random(seed)
    wanted: set[str] = set()
    for kind in ([u for u in in_tree if u not in how], [u for u in in_tree if how.get(u) is False],
                 [u for u in in_tree if how.get(u)]):
        wanted.update(rng.sample(sorted(kind), min(taxa, len(kind))))
    log.info("%d units for the subtrees", len(wanted))

    whole = {}
    with TemporaryDirectory() as folder:
        for r, tree in run.replicates(numbers, Path(folder)):
            backbone = read_backbone(run.out / f"replicates/backbone/{r:03d}.tre")
            check_tree(report, f"replicate {r}", tree, backbone, list(genus_parts(tables, r)), singles, placed, point_stems,
                       run.cap_fraction)
            tree, wrong = pruned(tree, wanted, "the whole tree")
            if wrong:
                report.add(f"replicate {r}", "subtrees", 0, wrong)
            else:       # read again, as a pruned tree still holds the names of all the tips it had
                whole[r] = dendropy.Tree.get(data=newick(tree), schema="newick", preserve_underscores=True,
                                             rooting="force-rooted")
    with TemporaryDirectory() as folder:
        for r, tree in run.replicates(whole, Path(folder), wanted):
            tree, wrong = pruned(tree, wanted, "timegraft.subtree")
            report.add(f"replicate {r}", "subtrees", *((0, wrong) if wrong else differences(whole[r], tree)))

    after = state(run.out)
    report.add("build", "build_unchanged", len(before),
               sorted(f"{p} was written, changed or removed" for p in before.keys() | after.keys()
                      if before.get(p) != after.get(p)))
    return report.rows


@deep_trees()
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Checks of whole trees of a finished build (#265).")
    add_run_arguments(parser)
    parser.set_defaults(records=None)            # Run.of looks for a record table, which is not needed here
    parser.add_argument("--out", type=Path, required=True, help="the table of checks, outside outdir")
    parser.add_argument("--replicates", help="numbers such as 1,50,100; default: the first, middle and last")
    parser.add_argument("--taxa", type=int, default=100, help="units of each kind for the comparison of subtrees")
    parser.add_argument("--seed", type=int, default=265, help="for the choice of those units")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    if args.taxa < 1:
        parser.error("--taxa must be at least 1")
    try:
        run = Run.of(args)
        n = run.settings.n
        numbers = run.numbers(args.replicates) if args.replicates else sorted({1, (n + 1) // 2, n} - {0} if n else set())
        if not numbers:
            raise ValueError("no replicates to check: this needs a run with a tree set")
        found = accept(run, numbers, args.taxa, args.seed)
    except (Incomplete, DataParseError, ValueError, KeyError, OSError) as err:
        print(f"ERROR: {type(err).__name__}: {err}", file=sys.stderr)
        return 2
    write_rows(args.out, found, COLUMNS)
    bad = [r for r in found if r["status"] == "fail"]
    empty = [f"{r['tree']}, {r['check']}" for r in found if r["status"] == "empty"]
    if open_ := [r["detail"] for r in found if r["status"] == "not verified"]:
        log.warning("not a validation of a release: %s", "; ".join(open_))
    if empty:
        log.warning("nothing to compare in: %s", "; ".join(empty))
    print(f"{len(found)} checks, {len(bad)} failed, {len(empty)} with nothing to compare, {len(open_)} not verified: "
          f"{args.out}")
    return 1 if bad else 2 if empty else 0


if __name__ == "__main__":
    sys.exit(main())
