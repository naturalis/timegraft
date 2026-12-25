"""The point tree and the replicate trees of a run, pruned to a list of taxa (#163).

    python -m timegraft.subtree OUTDIR --taxa taxa.txt --configfile config/config.yaml ... --out FOLDER
        [--replicates all|none|1,2,5-10] [--records records.tsv] [--allow-missing] [--nexus]

Reads the output folder of a run and never writes to it, and asks no web service. ``--configfile`` takes the same
files, in the same order, as the run did: the replicates are assembled with the run's settings, as the diversity of a
tree set is (``treeset_diversity``).

A name in ``--taxa`` (one per line) is a unit, a genus or, with the record table in ``--records``, a species. A genus
stands for the units the run assigned to it, those a screen set aside included, and a species for every unit with a
record of that name, so a unit whose records name several species answers to each of them.

This is the plain version: every replicate is assembled whole, the point run's placements are replayed on it by
``treeset.place_replicate`` (the frozen implementation), and only then is it pruned. It is the definition that a
faster version, which prunes first, has to agree with; on a release of BOLD it is slow.

Each pruned tree keeps the path from its own root to the root of the full tree, as the length of its root edge. Faith's
PD, UniFrac and PhyloSor of a sample that spans less than the full tree need that path; MPD does not.

Writes ``point.tre``, ``replicates.tre`` (one tree per line, in the order of ``trees.tsv``; ``.nex`` as well with
``--nexus``), ``trees.tsv`` and ``taxa.tsv`` (one row per name and unit: where each name was found, or why not).
"""

from __future__ import annotations

import argparse
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Iterator

import dendropy

from timegraft import treeset
from timegraft.backbone import read_backbone
from timegraft.placement import placement_rate
from timegraft.replicates import (Settings, assemble_parts, derive_seed, iter_rows, newick, partition_genus_tables,
                                  rate_factor, read_parts, write_rows)
from timegraft.seqio import read_tsv

log = logging.getLogger(__name__)

TAXA_COLUMNS = ("name", "matched_as", "unit_id", "status", "reason")
TREE_COLUMNS = ("tree", "file", "line", "tips", "root_age", "root_edge")


class Run:
    """The finished run in ``out``, built with the merged configuration ``cfg``."""

    def __init__(self, out: Path, cfg: dict):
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

    def replicates(self, numbers: Iterable[int], folder: Path) -> Iterator[tuple[int, dendropy.Tree]]:
        """Every replicate asked for, whole, with the placed units on it; ``folder`` takes temporary files."""
        numbers = list(numbers)
        self._check_settings(numbers)
        paths = {int(p.stem): p for p in (self.out / "replicates/backbone").glob("*.tre")}
        lacking = [r for r in numbers if r not in paths]
        if lacking:
            raise ValueError(f"no replicate {', '.join(map(str, lacking[:5]))} in {self.out / 'replicates/backbone'}")
        tables = sorted((self.out / "replicates/genus").glob("shard_*.tsv.gz"))
        parts = partition_genus_tables(tables, folder, numbers)
        singles = {r["genus"]: r["unit_id"] for r in read_tsv(self.out / "genera/singles.tsv")}
        genus_units = treeset.genus_units_of(read_tsv(self.out / "units/screened_representatives.tsv"))
        stems = {tip.taxon.label: float(tip.edge.length) for tip in read_backbone(self.backbone).leaf_node_iter()}
        for r in numbers:
            tree = assemble_parts(read_backbone(paths[r]), read_parts(parts[r]), singles, prune_empty=self.prune_empty,
                                  cap_fraction=self.cap_fraction, point_stems=stems)
            treeset.place_replicate(tree, self.placements, genus_units, self.settings, r, rate=self.rate,
                                    factor=rate_factor(self.settings, r)[0],
                                    height=self.placement.get("height", "rate"),
                                    terminal_fraction=self.placement.get("terminal_fraction", 0.5),
                                    stem_fraction=self.placement.get("stem_fraction", 0.5))
            yield r, tree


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
    genus_of = {r["unit_id"]: r["genus"] for r in iter_rows(run.out / "units/representatives.tsv")}
    of_genus = defaultdict(list)
    for unit, genus in genus_of.items():
        of_genus[genus].append(unit)
    why = {r["unit_id"]: f"{r['status']}: {r['reason']}" for r in run.placements if r["unit_id"] not in in_tree}
    known = in_tree | set(genus_of) | set(why)
    names = list(dict.fromkeys(names))
    asked = set(names)
    of_species: dict[str, dict] = defaultdict(dict)   # a dict as an ordered set
    if records is not None:
        for r in iter_rows(records):
            if r["unit_id"] in asked:
                known.add(r["unit_id"])
            if r.get("species") in asked:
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
        first, _, last = part.partition("-")
        out.update(range(int(first), int(last or first) + 1))
    if not out or min(out) < 1 or max(out) > n:
        raise ValueError(f"--replicates {text}: the run has replicates 1 to {n}")
    return sorted(out)


def describe(tree: dendropy.Tree) -> dict:
    age, node = 0.0, tree.seed_node
    while not node.is_leaf():
        node = node.child_nodes()[0]
        age += node.edge.length or 0.0
    return {"tips": len(tree.leaf_nodes()), "root_age": age, "root_edge": tree.seed_node.edge.length}


def nexus(trees: Iterable[tuple[str, str]]) -> str:
    return "#NEXUS\nBEGIN TREES;\n" + "".join(f"  TREE {name} = [&R] {text}\n" for name, text in trees) + "END;\n"


def main(argv: list[str] | None = None) -> int:
    from tempfile import TemporaryDirectory

    from timegraft.rooting_diagnostics import load_config

    parser = argparse.ArgumentParser(description="The trees of a run, pruned to a list of taxa (#163).")
    parser.add_argument("outdir", type=Path, help="the output folder of the run; only read")
    parser.add_argument("--taxa", type=Path, required=True, help="file with one unit, genus or species per line")
    parser.add_argument("--configfile", nargs="+", required=True, help="the configuration files of the run, in order")
    parser.add_argument("--out", type=Path, required=True, help="folder for the trees, outside outdir")
    parser.add_argument("--replicates", default="all", help="all (default), none, or numbers such as 1,2,5-10")
    parser.add_argument("--records", type=Path, help="the record table the run read, to look up species names")
    parser.add_argument("--allow-missing", action="store_true",
                        help="leave out names and units that are not in the tree, instead of failing")
    parser.add_argument("--nexus", action="store_true", help="write the trees as Nexus too")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    try:
        run = Run(args.outdir, load_config(args.configfile))
        numbers = numbers_of(args.replicates, run.settings.n)
        names = [line.strip() for line in args.taxa.read_text().splitlines() if line.strip()]
        point = run.point()
        taxa = resolve(names, run, tips(point), args.records)
        args.out.mkdir(parents=True, exist_ok=True)
        write_rows(args.out / "taxa.tsv", taxa, TAXA_COLUMNS)
        keep = {r["unit_id"] for r in taxa if r["status"] == "in_tree"}
        absent = [r for r in taxa if r["status"] != "in_tree"]
        log.info("%d names, %d units in the tree, %d names or units not in it", len(set(names)), len(keep), len(absent))
        if absent and not args.allow_missing:
            shown = ", ".join(r["unit_id"] or r["name"] for r in absent[:5])
            raise ValueError(f"{len(absent)} names or units are not in the tree: {shown} (see "
                             f"{args.out / 'taxa.tsv'}; --allow-missing leaves them out)")
        if len(keep) < 2:
            raise ValueError(f"a subtree needs at least two units in the tree, not {len(keep)}")
        rows = []
        text = newick(prune(point, keep)).strip()
        (args.out / "point.tre").write_text(text + "\n")
        rows.append({"tree": "point", "file": "point.tre", "line": 1, **describe(point)})
        written = [("point", text)]
        if numbers:
            with TemporaryDirectory() as folder, open(args.out / "replicates.tre", "w") as handle:
                for line, (r, tree) in enumerate(run.replicates(numbers, Path(folder)), 1):
                    lost = keep - tips(tree)
                    if lost:   # a placement of the point run that could not be replayed: never a silent loss
                        raise ValueError(f"replicate {r} lacks {len(lost)} units of the point tree: "
                                         f"{', '.join(sorted(lost)[:5])}")
                    text = newick(prune(tree, keep)).strip()
                    handle.write(text + "\n")
                    rows.append({"tree": f"replicate_{r}", "file": "replicates.tre", "line": line, **describe(tree)})
                    if args.nexus:
                        written.append((f"replicate_{r}", text))
        write_rows(args.out / "trees.tsv", rows, TREE_COLUMNS)
        if args.nexus:
            (args.out / "point.nex").write_text(nexus(written[:1]))
            if numbers:
                (args.out / "replicates.nex").write_text(nexus(written[1:]))
    except (ValueError, OSError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
