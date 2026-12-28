"""The point tree and the replicate trees of a run, pruned to a list of taxa (#163).

    python -m timegraft.subtree OUTDIR --taxa taxa.txt --out FOLDER
        (--manifest manifest.json | --configfile config/config.yaml ...)
        [--replicates all|none|1,2,5-10] [--records records.tsv] [--allow-missing] [--nexus] [--whole]

Reads the output folder of a run and never writes to it, and asks no web service. The replicates are assembled with
the run's settings, as the diversity of a tree set is (``treeset_diversity``). ``--manifest`` takes them from the
manifest of the build (#244), and checks the seeds of the tree set and the table in ``--records`` against its checksums.
For a run without one, ``--configfile`` takes the same files, in the same order, as the run did. Only their seeds and
rate draws can then be checked: with another placement setting, units placed after grafting would get other ages
without notice.

A name in ``--taxa`` (one per line) is a unit, a genus or, with the record table in ``--records``, a species. A genus
stands for the units the run assigned to it, those a screen set aside included, and a species for every unit with a
record of that name, so a unit whose records name several species answers to each of them.

Both ways of making a replicate assemble it with ``assemble_parts``, replay the point run's placements on it with
``treeset.place_replicate`` (the frozen implementation) and prune it. With ``--whole`` that is done on the whole
replicate, which is the definition. By default only the parts that can bear on the taxa are put on the backbone
(:class:`Bearing`), every other genus standing in as a single tip: the same trees, in far less time and memory. The
same means that ages and depths agree to the 6 decimals crown ages are stored with, and so does every clade whose stem
is longer than that; the order of nodes nearer to each other than that is not in the data of either.

Each pruned tree keeps the path from its own root to the root of the full tree, as the length of its root edge. Faith's
PD, UniFrac and PhyloSor of a sample that spans less than the full tree need that path; MPD does not.

Writes ``point.tre``, ``replicates.tre`` (one tree per line, in the order of ``trees.tsv``; ``.nex`` as well with
``--nexus``), ``trees.tsv`` and ``taxa.tsv`` (one row per name and unit: where each name was found, or why not). They
appear together once all are complete, except ``taxa.tsv``, which is also written where a name is not in the tree; and
never in a folder that holds the trees of an earlier call.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from collections import defaultdict
from contextlib import ExitStack, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Callable, Iterable, Iterator

import dendropy

from timegraft import treeset
from timegraft.backbone import read_backbone
from timegraft.deep import deep_trees
from timegraft.graftunits import genus_name
from timegraft.placement import TreeIndex, placement_rate
from timegraft.quality import IN_TREE, NOT_PLACED, Incomplete, _sha256, is_own_manifest, read_manifest, rows
from timegraft.replicates import (GENUS_COLUMNS, Settings, assemble_parts, derive_seed, iter_rows, newick,
                                  partition_genus_tables, rate_factor, read_parts, write_rows)
from timegraft.rooting_diagnostics import load_config
from timegraft.seqio import read_tsv

log = logging.getLogger(__name__)

_TOKEN = re.compile(r"'(?:[^']|'')*'|[(),:;]|[^\s'(),:;]+")
_COMMENT = re.compile(r"('(?:[^']|'')*')|\[[^\[\]]*\]")   # a bracket in a quoted label is no comment
STAND_IN = "timegraft stand-in for "   # the tip of a genus that is left out

TAXA_COLUMNS = ("name", "matched_as", "unit_id", "status", "reason")
OUTPUTS = "outputs.tsv"
OUTPUT_COLUMNS = ("output", "sha256")
TREE_COLUMNS = ("tree", "file", "line", "tips", "root_age", "root_edge", "settings")

MOST = 0.25               # above this share of the units of a run, and FEW, a replicate is assembled whole
FEW = 10_000
HELD = 5_000_000          # units and genera remembered at a time, over the replicates that are read together


class Unreadable(ValueError):
    """Newick that the light reading here does not cover; dendropy may still read it."""


def _tokens(newick: str) -> list[str]:
    """The tokens of a Newick without its comments; labels keep their quotes."""
    if newick.count("'") % 2:
        raise Unreadable("a quote that is not closed")
    if "[" not in newick and "]" not in newick:
        return _TOKEN.findall(newick)
    tokens = _TOKEN.findall(_COMMENT.sub(lambda m: m[1] or "", newick))
    if any(token[0] != "'" and ("[" in token or "]" in token) for token in tokens):
        raise Unreadable("a comment within a comment, or one that is not closed")
    return tokens


class Run:
    """The finished run in ``out``, built with the merged configuration ``cfg``. ``settings_from`` says how far that is
    known, and goes into the results: ``manifest``, from the manifest that the build left in ``out``;
    ``manifest_unverified``, from a manifest that fits the seeds, where ``out`` has none to show that it is of this run;
    or ``unverified``, from configuration files."""

    def __init__(self, out: Path, cfg: dict, settings_from: str = "unverified"):
        self.settings_from = settings_from
        marker = cfg["markers"][cfg["marker"]]
        self.out = Path(out)
        self.settings = Settings.from_config(cfg.get("replicates"))
        self.placement = marker["placement"]
        self.rate = placement_rate(marker)
        self.prune_empty = cfg["prune_empty"]
        self.cap_fraction = marker["crown_age"].get("cap_fraction", 0.9)
        built = (cfg.get("backbone_build") or {}).get("enabled")
        self.backbone = self.out / "backbone/backbone.tre" if built else Path(cfg["backbone"])
        self.placements = read_tsv(self.out / "units_placed.tsv")

    @classmethod
    def of(cls, args: argparse.Namespace) -> Run:
        """The run of a command line with the arguments of :func:`add_run_arguments`."""
        if not args.manifest:
            log.warning("the settings are those of --configfile: only the seeds and rate draws of the replicates show "
                        "whether the run was built with them. The manifest of a build (--manifest) settles it")
            return cls(args.outdir, load_config(args.configfile))
        _, seeds, records = read_manifest(args.manifest, args.outdir)
        path = args.outdir / "replicates/seeds.tsv"
        if not path.is_file() or _sha256(path) != seeds:
            raise ValueError(f"{path} is not the one of {args.manifest}: this is another run")
        if args.records and _sha256(args.records) != records:
            raise ValueError(f"{args.records} is not the record table of {args.manifest}")
        return cls(args.outdir, json.loads(args.manifest.read_text())["configuration"]["effective"],
                   "manifest" if is_own_manifest(args.manifest, args.outdir) else "manifest_unverified")

    def numbers(self, text: str) -> list[int]:
        """The replicates that ``text`` asks for (:func:`numbers_of`)."""
        if text == "all" and not self.settings.n and (self.out / "replicates").exists():
            raise ValueError(f"{self.out / 'replicates'} holds a tree set, and by the configuration there is none "
                             "(replicates.n is 0): give the configuration of the run, or --replicates none")
        return numbers_of(text, self.settings.n)

    def placed_units(self) -> set[str]:
        """The units that were put on the tree after grafting, by similarity or on the stem of their genus."""
        if strange := {r["status"] for r in self.placements} - {*IN_TREE, *NOT_PLACED}:
            raise ValueError(f"units_placed.tsv has a status that is not known here: {', '.join(sorted(strange))}")
        return {r["unit_id"] for r in self.placements if r["status"] in IN_TREE}

    def point(self) -> dendropy.Tree:
        return _read(self.out / "timegraft.tre")

    def _check_settings(self, numbers: list[int]) -> None:
        """Whether the configuration given is the run's, as far as its seeds and rate draws can tell: with another
        one the placed units would silently get other ages."""
        folder = self.out / "replicates"
        seeds = {int(r["replicate"]): int(r["seed"]) for r in read_tsv(folder / "seeds.tsv")}
        drawn = {int(r["replicate"]): float(r["value"]) for r in iter_rows(folder / "draws/backbone.tsv")
                 if r["source"] == "genus_rate"}
        if len(seeds) != self.settings.n or any(
                seeds.get(r) != derive_seed(self.settings.seed, r)
                or abs(drawn.get(r, 1.0) - rate_factor(self.settings, r)[0]) > 1e-5 for r in numbers):
            raise ValueError("the replicates of the run do not fit the replicates block of the configuration: give the "
                             "--configfile list the run was built with")

    def replicates(self, numbers: Iterable[int], folder: Path, wanted: set[str] | None = None,
                   ) -> Iterator[tuple[int, dendropy.Tree]]:
        """Every replicate asked for with the placed units on it; ``folder`` takes temporary files. Whole, or with
        ``wanted`` only the parts that bear on those units: the tree then has to be pruned to them, or to some of
        them, before it says anything, as stand-ins and units that are only partly right are left in it."""
        numbers, folder = list(numbers), Path(folder)
        self._check_settings(numbers)
        paths = {int(p.stem): p for p in (self.out / "replicates/backbone").glob("*.tre")}
        lacking = [r for r in numbers if r not in paths]
        if lacking:
            raise ValueError(f"no replicate {', '.join(map(str, lacking[:5]))} in {self.out / 'replicates/backbone'}")
        tables = sorted((self.out / "replicates/genus").glob("shard_*.tsv.gz"))
        singles = {r["genus"]: r["unit_id"] for r in read_tsv(self.out / "genera/singles.tsv")}
        reps = read_tsv(self.out / "units/screened_representatives.tsv")
        genus_units = treeset.genus_units_of(reps)
        stems = _stems(self.backbone)

        def build(r: int, parts: dict, own_singles: dict[str, str], placements: list[dict]) -> dendropy.Tree:
            factor = rate_factor(self.settings, r)[0]
            tree = assemble_parts(read_backbone(paths[r]), parts, own_singles, prune_empty=self.prune_empty,
                                  cap_fraction=self.cap_fraction, point_stems=stems)
            treeset.place_replicate(tree, placements, genus_units, self.settings, r, rate=self.rate, factor=factor,
                                    height=self.placement.get("height", "rate"),
                                    terminal_fraction=self.placement.get("terminal_fraction", 0.5),
                                    stem_fraction=self.placement.get("stem_fraction", 0.5))
            return tree

        if wanted is not None and self.placement.get("height", "rate") != "rate":
            log.info("every replicate is assembled whole, as units join at a fraction of a terminal edge, whose length "
                     "depends on every other unit")
            wanted = None
        if wanted is None:
            parts = partition_genus_tables(tables, folder, numbers)
            for r in numbers:
                yield r, build(r, read_parts(parts[r]), singles, self.placements)
            return
        bearing = Bearing({r["unit_id"]: r["genus"] for r in reps}, self.placements)
        most = max(FEW, MOST * len(bearing.genus_of.keys() | bearing.placed))
        waiting = iter(numbers)
        r = next(waiting, None)
        while r is not None:
            # as many replicates as may be held in memory are read from the tables in one pass
            found: dict[int, tuple[set[str], set[str], set[str]] | None] = {}
            genera: dict[int, set[str]] = {}
            held = 0
            while r is not None and held < HELD:
                found[r] = self._bearing(bearing, wanted, r, paths[r])
                if found[r] is not None and len(found[r][0]) > most:
                    log.info("replicate %d is assembled whole, as %d units bear on the taxa", r, len(found[r][0]))
                    found[r] = None
                if found[r] is not None:
                    units, whole, _ = found[r]
                    genera[r] = {bearing.genus_of[u] for u in units
                                 if u in bearing.genus_of and u not in bearing.placed} | whole
                    held += len(units) + len(genera[r])
                r = next(waiting, None)
            parts, names = _partition(tables, folder, genera, found)
            names |= singles.keys()
            if genera:
                log.info("up to %d of %d genera bear on the taxa", max(map(len, genera.values())), len(names))
            for now, bears in found.items():
                if bears is None:
                    yield now, build(now, read_parts(parts[now]), singles, self.placements)
                    continue
                units, _, on_stems = bears
                # a genus that is left out still has a tip, so that the backbone nodes above it stay
                own = {g: singles[g] if g in genera[now] else f"{STAND_IN}{g}"
                       for g in names if g in singles or g not in genera[now]}
                tree = build(now, read_parts(parts[now]), own,
                             [row for row in self.placements if row["unit_id"] in units])
                if bearing.undecided(tree, on_stems):
                    log.info("replicate %d is assembled whole, as rounding decides where a unit on a genus's stem goes",
                             now)
                    tree = build(now, read_parts(partition_genus_tables(tables, folder, [now])[now]), singles,
                                 self.placements)
                yield now, tree

    def _bearing(self, bearing: Bearing, wanted: set[str], r: int, backbone: Path
                 ) -> tuple[set[str], set[str], set[str]] | None:
        """What bears on ``wanted`` in replicate ``r`` (:meth:`Bearing.units`), or None where only the whole
        replicate can tell."""
        try:
            edges = Edges(backbone.read_text(), lambda genus: self.prune_empty and genus not in bearing.filled)
        except Unreadable as err:
            log.info("replicate %d is assembled whole, as its backbone holds %s", r, err)
            return None
        # a genus without units keeps its tip under its own name with prune_empty: false, and needs nothing else
        strange = wanted - bearing.genus_of.keys() - bearing.placed - edges.tip.keys()
        if strange:
            log.info("replicate %d is assembled whole, as %s is no unit, placed unit or genus of the backbone", r,
                     sorted(strange)[0])
            return None
        return bearing.units(wanted, edges, 2.0 * self.rate * rate_factor(self.settings, r)[0])


def _stems(backbone: Path) -> dict[str, float]:
    return {tip.taxon.label: float(tip.edge.length) for tip in read_backbone(backbone).leaf_node_iter()}


def _partition(tables: list[Path], folder: Path, genera: dict[int, set[str]], found: dict[int, tuple | None],
               ) -> tuple[dict[int, Path], set[str]]:
    """``partition_genus_tables`` for the replicates in ``found``: the ``genera`` that each needs, cut down to the units
    it needs (of ``Bearing.units``), or all of them where that is None. Also the names of all genera in the tables.
    Memory holds one row at a time."""
    folder.mkdir(parents=True, exist_ok=True)
    paths = {r: folder / f"{r}.tsv" for r in found}
    names = set()
    with ExitStack() as stack:
        handles = {r: stack.enter_context(open(path, "w", newline="")) for r, path in paths.items()}
        for handle in handles.values():
            handle.write("\t".join(GENUS_COLUMNS) + "\n")
        for table in tables:
            for row in iter_rows(table):
                names.add(row["genus"])
                r = int(row["replicate"])
                if r not in found:
                    continue
                if found[r] is not None:
                    if row["genus"] not in genera[r]:
                        continue
                    units, whole, _ = found[r]
                    if row["genus"] not in whole:
                        row["newick"] = cut(row["newick"], units)
                handles[r].write("\t".join(row[c] for c in GENUS_COLUMNS) + "\n")
    return paths, names


class Edges:
    """The edges of a backbone, each named by the node below it, for finding where a placed unit joins.

    A light reading of the Newick, since every replicate's backbone is read once more for this."""

    SLACK = 1e-4   # Myr; stored ages are rounded, so a unit this near a node may join on either side of it

    def __init__(self, newick: str, pruned: Callable[[str], bool] = lambda genus: False):
        """``pruned`` says which genera are taken out for want of units: two edges that only such a genus parted
        are one."""
        self.tip: dict[str, int] = {}
        self.parent: list[int] = []
        length: list[float] = []
        stack: list[int] = []
        current, is_length = -1, False
        for token in _tokens(newick):
            if token == "(" or (token not in ",):;" and not is_length and current < 0):
                self.parent.append(stack[-1] if stack else -1)
                length.append(0.0)
                if token == "(":
                    stack.append(len(self.parent) - 1)
                else:
                    current = len(self.parent) - 1
                    self.tip[token[1:-1].replace("''", "'") if token[0] == "'" else token] = current
            elif token == ",":
                current = -1
            elif token == ")":
                current = stack.pop()
            elif token == ":":
                is_length = True
            elif is_length:
                length[current], is_length = float(token), False
        self.tip = {genus: i for genus, i in self.tip.items() if not pruned(genus)}
        live = [0] * len(length)              # of a node, its children that stay
        for i in self.tip.values():
            live[i] = 1
        for i in range(len(length) - 1, 0, -1):
            live[self.parent[i]] += live[i] > 0
        depth = [0.0] * len(length)
        for i, up in enumerate(self.parent):
            if up >= 0:
                depth[i] = depth[up] + length[i]
        self.level = [0] * len(length)
        for i, up in enumerate(self.parent):
            while up >= 0 and live[up] == 1:
                up = self.parent[up]
            self.parent[i] = up
            self.level[i] = self.level[up] + 1 if up >= 0 else 0
        top = max(depth[i] for i in self.tip.values())
        self.top_age = [top - depth[up] if up >= 0 else float("inf") for up in self.parent]   # of the edge above

    def common(self, nodes: Iterable[int]) -> int:
        nodes = iter(nodes)
        a = next(nodes)
        for b in nodes:
            while a != b:
                if self.level[a] >= self.level[b]:
                    a = self.parent[a]
                else:
                    b = self.parent[b]
        return a

    def joined(self, first: int, age: float) -> tuple[int, int]:
        """The edge that a unit near the edge or node ``first`` joins at ``age``, or the two it may be. The edge of a
        genus stands for its stem and its subtree."""
        while age >= self.top_age[first] + self.SLACK:
            first = self.parent[first]
        last = first
        while age >= self.top_age[last] - self.SLACK:
            last = self.parent[last]
        return first, last


class Bearing:
    """What bears on where some units stand in a replicate, found from its backbone alone.

    ``genus_of`` gives the genus of the screened units and ``placements`` the rows of ``units_placed.tsv``,
    of a run with ``height: rate``, where a unit placed by similarity joins at an age from its identity.

    - A unit of a genus subtree needs nothing else.
    - A unit placed by similarity joins the path from its nearest units to the root at an age that depends on
      nothing else in the tree, so it needs its nearest units.
    - A unit placed on the stem of its genus G joins the edge above the common ancestor of all units of G that are in
      the tree by then, among them units of G placed earlier, wherever they are. That ancestor stands on one edge of
      the backbone (or in the genus subtree below it), and every unit that joined the same edge may have split it
      first. So it needs the units of G, every unit placed on that edge, what those need, and the whole subtree of
      a genus if the edge is that of the genus.
    """

    def __init__(self, genus_of: dict[str, str], placements: list[dict]):
        self.genus_of = genus_of
        self.nearest: dict[str, list[str]] = {}               # per unit placed by similarity
        self.distance: dict[str, float] = {}                  # 1 - identity; 0 where the age does not follow from it
        self.stem_genus: dict[str, str] = {}                  # per unit placed on a stem
        for row in placements:
            unit = row["unit_id"]
            if row["status"] == "genus_stem":
                self.stem_genus[unit] = row["genus"]
            elif row["status"] in ("placed", "matched_ambiguous"):
                self.nearest[unit] = [a for a in row["nearest_units"].split(";") if a]
                by_age = row["status"] == "placed"
                self.distance[unit] = 1.0 - float(row["identity"]) if by_age else 0.0
        self.placed = {row["unit_id"] for row in placements}
        self.filled = {g for u, g in genus_of.items() if u not in self.placed}
        self.on_stem: dict[str, list[str]] = defaultdict(list)
        for unit, genus in self.stem_genus.items():
            self.on_stem[genus].append(unit)
        self.members: dict[str, list[str]] = defaultdict(list)   # of those genera, the other units in the tree
        for unit, genus in genus_of.items():
            if genus in self.on_stem and (unit in self.nearest or unit not in self.placed):
                self.members[genus].append(unit)
        self.near_genus: dict[str, list[tuple[float, str]]] = defaultdict(list)   # farthest first
        self.near_several: dict[str, set[str]] = {}
        for unit, anchors in self.nearest.items():
            if any(a in self.placed or a not in genus_of for a in anchors):
                raise ValueError(f"{unit} is placed near a unit that is not in a genus subtree: use --whole")
            genera = {genus_of[a] for a in anchors}
            if len(genera) == 1:
                self.near_genus[genera.pop()].append((self.distance[unit], unit))
            else:
                self.near_several[unit] = genera
        for found in self.near_genus.values():
            found.sort(reverse=True)

    def units(self, wanted: set[str], edges: Edges, scale: float) -> tuple[set[str], set[str], set[str]]:
        """The units, placed ones included, the genera whose whole subtree, and the genera whose stem is needed for
        ``wanted``, on the backbone ``edges`` and with ages of distance over ``scale``."""
        units: set[str] = set()
        whole: set[str] = set()

        def include(unit: str) -> None:
            units.add(unit)
            units.update(self.nearest.get(unit, ()))

        for unit in wanted:
            include(unit)
        todo = list({self.stem_genus[u] for u in wanted if u in self.stem_genus})
        if not todo:
            return units, whole, set()

        # the units that join above the stem of the genus they are near, and the edge or edges they join
        joined: dict[str, tuple[int, int]] = {}
        for genus, found in self.near_genus.items():
            tip = edges.tip[genus]
            limit = (edges.top_age[tip] - edges.SLACK) * scale
            for distance, unit in found:
                if distance < limit:
                    break
                joined[unit] = edges.joined(tip, distance / scale)
        for unit, genera in self.near_several.items():
            joined[unit] = edges.joined(edges.common(edges.tip[g] for g in genera), self.distance[unit] / scale)
        above: dict[int, list[str]] = defaultdict(list)
        for unit, ends in joined.items():
            for edge in set(ends):
                above[edge].append(unit)

        def ends_of(unit: str) -> tuple[int, int]:
            if unit in joined:
                return joined[unit]
            return (edges.tip[self.genus_of[self.nearest[unit][0] if unit in self.nearest else unit]],) * 2

        stem_edges, genera_at = {}, defaultdict(list)
        for genus, members in self.members.items():
            ends = [ends_of(u) for u in members]
            stem_edges[genus] = {edges.common(e[0] for e in ends), edges.common(e[1] for e in ends)}
            for edge in stem_edges[genus]:
                genera_at[edge].append(genus)
        genus_at = {edge: genus for genus, edge in edges.tip.items()}
        stems, seen_edges = set(todo), set()
        while todo:
            genus = todo.pop()
            units.update(self.on_stem[genus])
            for unit in self.members.get(genus, ()):
                include(unit)
            for edge in stem_edges.get(genus, set()) - seen_edges:
                seen_edges.add(edge)
                for unit in above[edge]:
                    include(unit)
                if edge in genus_at:
                    whole.add(genus_at[edge])
                    for _, unit in self.near_genus.get(genus_at[edge], ()):
                        include(unit)
                more = set(genera_at[edge]) - stems
                stems |= more
                todo += more
        return units, whole, stems

    def undecided(self, tree: dendropy.Tree, stems: set[str]) -> bool:
        """Whether rounding decided where a unit on one of the ``stems`` went: a unit of the genus joined at the same
        age as another unit, or as a node of the backbone. Which of the two is above the other can then differ
        between a replicate and a part of it, and with it the edge that is the stem."""
        if not stems:
            return False
        index = TreeIndex(tree)
        for genus in stems:
            crown = index.mrca(self.members.get(genus, []))
            if crown is None or crown.is_leaf():
                continue
            age = index.age(crown)
            if age > Edges.SLACK and (
                    crown.parent_node is not None and (crown.edge.length or 0.0) < Edges.SLACK
                    or any(not c.is_leaf() and (c.edge.length or 0.0) < Edges.SLACK for c in crown.child_node_iter())):
                return True
        return False


def cut(newick: str, keep: set[str]) -> str:
    """The Newick of a genus subtree without the tips outside ``keep``. The root stays, with one child if need be, so
    that the crown keeps its age. A subtree that cannot be read here is returned as it is: units too many do no harm."""
    try:
        tokens = _tokens(newick)
    except Unreadable:
        return newick
    stack: list[list[tuple[str, float]]] = [[]]
    current, label = None, True               # current: [text, length] of the node just read, None if it is dropped
    is_length = False
    for token in tokens:
        if token == "(":
            stack.append([])
            label = True
        elif token in ",);":
            if current is not None:
                stack[-1].append(tuple(current))
            current, label = None, True
            if token == ")":
                inner = stack.pop()
                if len(stack) > 1 and len(inner) == 1:
                    current = [inner[0][0], inner[0][1]]
                elif inner:
                    current = ["(" + ",".join(f"{text}:{length!r}" for text, length in inner) + ")", 0.0]
                label = False
        elif token == ":":
            is_length = True
        elif is_length:
            is_length = False
            if current is not None:
                current[1] += float(token)
        elif label:
            name = token[1:-1].replace("''", "'") if token[0] == "'" else token
            current, label = ([token, 0.0] if name in keep else None), False
    (text, _), = stack[0]
    return text + ";"


def add_run_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("outdir", type=Path, help="the output folder of the run; only read")
    settings = parser.add_mutually_exclusive_group(required=True)
    settings.add_argument("--manifest", type=Path, help="manifest.json of the build: its settings, seeds and records")
    settings.add_argument("--configfile", nargs="+",
                          help="for a run without a manifest: the configuration files of the run, in order")


@contextmanager
def publish(out: Path, products: Iterable[str]) -> Iterator[Path]:
    """A folder to write ``products`` in, which are moved to ``out`` together, the first named last, once the block
    ends without an error. If it fails nothing is left. ``out`` must hold none of them, so that what an earlier call
    wrote there is never lost, nor taken for a part of this one."""
    products = list(products)
    present = [name for name in products if (out / name).exists()]
    if present:
        raise ValueError(f"{out} already holds {', '.join(present)}: give another folder, or remove them first")
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out, prefix=".incomplete-") as folder:
        yield Path(folder)
        for name in reversed(products):
            if (Path(folder) / name).exists():
                (Path(folder) / name).replace(out / name)


def record_outputs(folder: Path) -> None:
    """``OUTPUTS``: the checksum of every file in ``folder``, so that a later step can tell that it reads these."""
    found = sorted(p for p in folder.rglob("*") if p.is_file())
    write_rows(folder / OUTPUTS, [{"output": p.relative_to(folder).as_posix(), "sha256": _sha256(p)} for p in found],
               OUTPUT_COLUMNS)


def check_outputs(folder: Path, names: Iterable[str]) -> None:
    """Refuse the files ``names`` in ``folder`` if they are not those that :func:`record_outputs` recorded there."""
    if not (folder / OUTPUTS).is_file():
        raise ValueError(f"{folder} has no {OUTPUTS}: run the step that made it again")
    said = list(rows(folder / OUTPUTS, OUTPUT_COLUMNS))
    for name in names:
        if [r["sha256"] for r in said if r["output"] == name] != [_sha256(folder / name)]:
            raise ValueError(f"{folder / name} is not the file that was written there, by {OUTPUTS}")


def _read(path: Path) -> dendropy.Tree:
    return dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True, rooting="force-rooted")


def tips(tree: dendropy.Tree) -> set[str]:
    return {leaf.taxon.label for leaf in tree.leaf_node_iter()}


def prune(tree: dendropy.Tree, keep: set[str]) -> dendropy.Tree:
    """``tree`` cut down in place to the tips in ``keep``. The length of the root edge becomes the distance from the
    subtree's root to the root of ``tree``."""
    for leaf in tree.leaf_nodes():
        node = leaf
        while node.taxon is None or node.taxon.label not in keep:   # a dropped tip, then any node it leaves empty
            parent = node.parent_node
            if parent is None:
                raise ValueError("none of the taxa is in the tree")
            parent.remove_child(node)
            if parent.child_nodes():
                break
            node = parent
    for node in tree.postorder_node_iter():
        children = node.child_nodes()
        if len(children) != 1 or node.parent_node is None:
            continue
        child, parent = children[0], node.parent_node
        child.edge.length = (child.edge.length or 0.0) + (node.edge.length or 0.0)
        position = parent.child_nodes().index(node)
        parent.remove_child(node)
        node.remove_child(child)
        parent.insert_child(position, child)
    root = tree.seed_node
    if len(root.child_nodes()) == 1:
        child = root.child_nodes()[0]
        root.remove_child(child)
        child.edge.length = (child.edge.length or 0.0) + (root.edge.length or 0.0)
        tree.seed_node = child
    else:
        root.edge.length = root.edge.length or 0.0
    return tree


def resolve(names: Iterable[str], run: Run, in_tree: set[str], records: Path | None = None) -> list[dict]:
    """One row per name and unit it stands for: ``status`` is ``in_tree``, ``not_in_tree`` or ``unknown_name``."""
    genus_of = {r["unit_id"]: r["genus"] for r in rows(run.out / "units/representatives.tsv", ("unit_id", "genus"))}
    of_genus = defaultdict(list)
    for unit, genus in genus_of.items():
        for name in {genus, genus_name(genus)}:  # a divided genus stands for all its graft units (#151)
            of_genus[name].append(unit)
    why = {r["unit_id"]: f"{r['status']}: {r['reason']}" for r in run.placements if r["unit_id"] not in in_tree}
    known = in_tree | set(genus_of) | set(why)
    names = list(dict.fromkeys(names))
    asked = set(names)
    of_species: dict[str, dict] = defaultdict(dict)   # a dict as an ordered set
    if records is not None:
        for r in rows(records, ("unit_id", "species")):   # as the workflow reads it: quoted fields may hold tabs
            if r["unit_id"] in asked:
                known.add(r["unit_id"])
            if r["species"] in asked:
                of_species[r["species"]][r["unit_id"]] = None
    out = []
    for name in names:
        matches = [("unit", [name] if name in known else []), ("genus", of_genus.get(name, [])),
                   ("species", list(of_species.get(name, ())))]
        for kind, units in matches:
            for unit in sorted(units):
                present = unit in in_tree
                reason = "" if present else why.get(unit) or (
                    "genus not in the backbone" if unit in genus_of else "not among the units of the run")
                out.append({"name": name, "matched_as": kind, "unit_id": unit,
                            "status": "in_tree" if present else "not_in_tree", "reason": reason})
        if not any(units for _, units in matches):
            out.append({"name": name, "matched_as": "", "unit_id": "", "status": "unknown_name",
                        "reason": "no unit or genus of the run" + (" and no species of the records" if records else
                                                                    "; species need --records")})
    return out


def numbers_of(text: str, n: int) -> list[int]:
    """``all``, ``none`` or a list such as ``1,2,5-10``."""
    if text in ("all", "none"):
        return list(range(1, n + 1)) if text == "all" else []
    out = set()
    for part in text.split(","):
        first, dash, last = part.partition("-")
        try:
            span = range(int(first), int(last if dash else first) + 1)
        except ValueError:
            span = range(0)
        if not span or span[0] < 1 or span[-1] > n:
            raise ValueError(f"--replicates {text}: {part!r} is not a number or range within 1 to {n}, the replicates "
                             "of the run")
        out.update(span)
    return sorted(out)


def describe(tree: dendropy.Tree) -> dict:
    age, node = 0.0, tree.seed_node
    while not node.is_leaf():
        node = node.child_nodes()[0]
        age += node.edge.length or 0.0
    return {"tips": len(tree.leaf_nodes()), "root_age": age, "root_edge": tree.seed_node.edge.length}


def nexus(trees: Iterable[tuple[str, str]]) -> str:
    return "#NEXUS\nBEGIN TREES;\n" + "".join(f"  TREE {name} = [&R] {text}\n" for name, text in trees) + "END;\n"


@deep_trees()
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="The trees of a run, pruned to a list of taxa (#163).")
    add_run_arguments(parser)
    parser.add_argument("--taxa", type=Path, required=True, help="file with one unit, genus or species per line")
    parser.add_argument("--out", type=Path, required=True, help="folder for the trees, outside outdir")
    parser.add_argument("--replicates", default="all", help="all (default), none, or numbers such as 1,2,5-10")
    parser.add_argument("--records", type=Path, help="the record table the run read, to look up species names")
    parser.add_argument("--allow-missing", action="store_true",
                        help="leave out names and units that are not in the tree, instead of failing")
    parser.add_argument("--whole", action="store_true",
                        help="assemble every replicate whole before pruning it: the same trees, slowly")
    parser.add_argument("--nexus", action="store_true", help="write the trees as Nexus too")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    try:
        run = Run.of(args)
        numbers = run.numbers(args.replicates)
        names = [line.strip() for line in args.taxa.read_text().splitlines() if line.strip()]
        with publish(args.out, ("trees.tsv", "point.tre", "point.nex", "replicates.tre", "replicates.nex")) as folder:
            point = run.point()
            taxa = resolve(names, run, tips(point), args.records)
            write_rows(args.out / "taxa.tsv", taxa, TAXA_COLUMNS)
            keep = {r["unit_id"] for r in taxa if r["status"] == "in_tree"}
            absent = [r for r in taxa if r["status"] != "in_tree"]
            log.info("%d names, %d units in the tree, %d names or units not in it", len(set(names)), len(keep),
                     len(absent))
            if absent and not args.allow_missing:
                shown = ", ".join(r["unit_id"] or r["name"] for r in absent[:5])
                raise ValueError(f"{len(absent)} names or units are not in the tree: {shown} (see "
                                 f"{args.out / 'taxa.tsv'}; --allow-missing leaves them out)")
            if not keep:
                raise ValueError("none of the taxa is in the tree")
            settings = run.settings_from
            table = []

            def write(name: str, trees: Iterable[tuple[str, dendropy.Tree]]) -> None:
                written = []
                with open(folder / f"{name}.tre", "w") as handle:
                    for line, (label, tree) in enumerate(trees, 1):
                        lost = keep - tips(tree)
                        if lost:   # a placement of the point run that could not be replayed: never a silent loss
                            raise ValueError(f"{label.replace('_', ' ')} lacks {len(lost)} units of the point tree: "
                                             f"{', '.join(sorted(lost)[:5])}")
                        text = newick(prune(tree, keep)).strip()
                        handle.write(text + "\n")
                        table.append({"tree": label, "file": f"{name}.tre", "line": line, "settings": settings,
                                      **describe(tree)})
                        if args.nexus:
                            written.append((label, text))
                if args.nexus:
                    (folder / f"{name}.nex").write_text(nexus(written))

            write("point", [("point", point)])
            if numbers:
                with TemporaryDirectory() as parts:
                    write("replicates", ((f"replicate_{r}", tree) for r, tree in run.replicates(
                        numbers, Path(parts), None if args.whole else keep)))
            write_rows(folder / "trees.tsv", table, TREE_COLUMNS)
    except (Incomplete, ValueError, OSError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
