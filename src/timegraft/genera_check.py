"""What two known weaknesses of the backbone mean for a list of genera, on a finished build (#265).

    python -m timegraft.genera_check OUTDIR --genera genera.txt --otol FOLDER --out FOLDER
        (--manifest manifest.json | --pins otol.sha256 --context Metazoa)

- **Old stems (#199).** Where the Open Tree synthesis leaves a node unresolved, all its children hang from it, and
  their stems have the age of that node, which can be far too old. ``on_polytomy`` marks a genus whose stem starts at a
  node with more than two children. ``would_group`` names the taxon that ``backbone_build.polytomies.taxonomy:
  all_ranks`` would join it in below that node. Those are the genera whose stem the option could change; for the
  others on a polytomy the taxonomy gives no closer relatives.
- **Forced monophyly (#151).** ``not_one_clade`` marks a genus whose sampled species a published phylogeny in the
  synthesis puts in different clades, together with other genera of the build, by the rule of
  ``backbone_build.graft_units.mode: phylogeny`` (``timegraft.graftunits``). The build grafted it as one clade.
  The evidence is that of all its sampled species (``parts``), also of BINs that were set aside before the grafting.
  ``grafted_parts`` and ``bins_elsewhere`` are about the grafted BINs only: over how many of the parts they are spread,
  and how many are outside the part that has most of them. ``bins_unknown_part`` counts the grafted BINs without a
  species that the synthesis holds. They could be in any part, and are in neither of those two numbers.

Reads the output folder of a build that made its own backbone, and three Open Tree files in FOLDER or one folder below
it: ``labelled_supertree.tre``, ``annotations.json`` and ``taxonomy.tsv``. Other files would give other flags, or none,
and look just as well, so they must have the checksums in the manifest of the build. That has to be the ``manifest.json``
that the launcher left in OUTDIR, or a copy of it, with both options off: another run can have the same seeds.
``--pins`` is for a run without a manifest in OUTDIR: the three checksums as ``sha256sum`` writes them, from whoever made
the build, and its context. ``inputs.tsv`` and ``settings.tsv`` then say so. This runs nothing of Gate 1b, changes nothing and asks no web
service. A flag says that there is evidence of the weakness, not that the age or the clade is wrong, and the absence of
one does not say that they are right.

Writes ``genera.tsv``, with a row per genus of the list (and what became of those that are not in the tree);
``summary.tsv``, the counts for the list next to those for all genera of the build; ``inputs.tsv``, the checksums of
all files read; ``settings.tsv``, the settings of the build that the result depends on; and ``outputs.tsv``, the
checksums of these files. The shares in ``summary.tsv`` are of the genera with grafted BINs and of those BINs, but
for the row that says how many of the names in the list have any. BINs that were placed on the finished tree, by similarity or on a
stem, are in none of the counts. The share of the reads or the PD of a sample is another matter. Exit status 0, or 2 if
something is missing, malformed or not that of the build.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from timegraft import graftunits, polytomies
from timegraft.backbone import read_backbone
from timegraft.deep import deep_trees
from timegraft.otol_static import SynthTree, Taxonomy, lineage, synthesis_support
from timegraft.quality import Incomplete, _sha256, read_manifest, rows
from timegraft.reanchor import lineage_from
from timegraft.replicates import write_rows
from timegraft.subtree import OUTPUTS, publish, record_outputs

log = logging.getLogger(__name__)

GENUS_COLUMNS = ("genus", "status", "bins", "stem_age", "crown_age", "on_polytomy", "siblings", "would_group",
                 "not_one_clade", "parts", "grafted_parts", "bins_elsewhere", "bins_unknown_part", "evidence_nodes",
                 "moved")
SUMMARY_COLUMNS = ("what", "share_of", "genera", "genera_share", "bins", "bins_share", "all_genera", "all_genera_share",
                   "all_bins", "all_bins_share")
IN_TREE = ("subtree", "single_unit")
OTOL_FILES = ("labelled_supertree.tre", "annotations.json", "taxonomy.tsv")
BUILD_FILES = ("units/representatives.tsv", "units/screened_representatives.tsv", "units/filtered.tsv",
               "genera/missing_from_backbone.tsv", "provenance.tsv", "backbone/backbone.tre", "backbone/genera.tsv",
               "units_placed.tsv")               # all that ``check`` reads of the build
SEEDS = "replicates/seeds.tsv"
MANIFEST = "manifest.json"                       # in the output folder, by the launcher of the build
OF_MANIFEST = "manifest of the build"            # what the Open Tree files and the settings were checked against
SETTING_COLUMNS = ("setting", "value", "from")
INPUT_COLUMNS = ("path", "sha256", "checked_against")


def read_genera(path: Path) -> list[str]:
    """The names in a list of one per line, once each and in its order."""
    names = [line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines()]
    names = list(dict.fromkeys(n for n in names if n))
    if not names:
        raise ValueError(f"{path}: no genera")
    return names


def find_otol(folder: Path) -> dict[str, Path]:
    """The three files, in ``folder`` or one folder below it as the workflow keeps them; one of each."""
    found = {}
    for name in OTOL_FILES:
        paths = sorted({*folder.glob(name), *folder.glob(f"*/{name}")})
        if len(paths) != 1:
            raise ValueError(f"{folder}: {len(paths)} files {name} in it or one folder below, and one is needed")
        found[name] = paths[0]
    return found


def pins_of_manifest(path: Path, out: Path) -> tuple[dict[str, str], str | None]:
    """The checksums of the Open Tree files that the build of the manifest ``path`` used, and its context. The manifest
    has to be the one in ``out``: the seeds alone are the same in every run with that seed and number of replicates."""
    if not (out / MANIFEST).is_file():
        raise ValueError(f"no {MANIFEST} in {out}, so nothing says that {path} is of this run: for a run without one, "
                         "give --pins and --context")
    _, seeds, _ = read_manifest(path)
    if _sha256(path) != _sha256(out / MANIFEST) or not (out / SEEDS).is_file() or _sha256(out / SEEDS) != seeds:
        raise ValueError(f"{out} is not the run of {path}")
    found = json.loads(path.read_text())
    build = found["configuration"]["effective"].get("backbone_build") or {}
    if not build.get("enabled"):
        raise ValueError(f"{path}: this build did not make its own backbone")
    # YAML reads a bare off as false
    for block, key in (("polytomies", "taxonomy"), ("graft_units", "mode")):
        value = (build.get(block) or {}).get(key) or "off"
        if value != "off":
            raise ValueError(f"{path}: backbone_build.{block}.{key} is {value}, and this check is of builds without it")
    if "context" not in build:
        raise ValueError(f"{path}: no backbone_build.context")
    pinned = ((found["inputs"].get("backbone") or {}).get("otol") or {}).get("files") or {}
    names = [Path(name).name for name in pinned]
    if sorted(names) != sorted(OTOL_FILES) or not all(pinned.values()):
        raise ValueError(f"{path}: not one checksum for each of {', '.join(OTOL_FILES)}")
    return dict(zip(names, pinned.values())), build["context"]


def read_pins(path: Path) -> dict[str, str]:
    """The checksums of the three files, as ``sha256sum`` writes them."""
    pinned = [(Path(name).name, digest) for digest, name in
              re.findall(r"^([0-9a-f]{64}) [ *](.+)$", path.read_text(), flags=re.M)]
    if sorted(name for name, _ in pinned) != sorted(OTOL_FILES):
        raise ValueError(f"{path}: not one checksum for each of {', '.join(OTOL_FILES)}, as sha256sum writes them")
    return dict(pinned)


def verify(otol: dict[str, Path], pinned: dict[str, str], source: Path) -> dict[Path, str]:
    """The checksum of every file, if all are those in ``source``."""
    found = {name: _sha256(path) for name, path in otol.items()}
    if wrong := [str(otol[name]) for name in otol if found[name] != pinned[name]]:
        raise ValueError(f"not the files of the build by {source}: {', '.join(wrong)}")
    return {otol[name]: digest for name, digest in found.items()}


def check(out: Path, otol: dict[str, Path], context: str | None) -> dict[str, dict]:
    """A row of ``GENUS_COLUMNS`` for every genus of the build in ``out``, in the tree or not."""
    table: dict[str, dict] = {}
    of_genus = {r["unit_id"]: r["genus"] for r in rows(out / "units/representatives.tsv", ("unit_id", "genus"))}
    kept = Counter(r["genus"] for r in rows(out / "units/screened_representatives.tsv", ("unit_id", "genus")))
    for genus in sorted(set(of_genus.values())):
        table[genus] = {"genus": genus, "status": "screened_out", "bins": kept[genus]}
    for r in rows(out / "genera/missing_from_backbone.tsv", ("genus",)):
        table.setdefault(r["genus"], {"genus": r["genus"], "bins": kept[r["genus"]]})["status"] = "not_in_backbone"
    for r in rows(out / "provenance.tsv", ("genus", "status", "n_units", "crown_age")):
        table[r["genus"]] = {"genus": r["genus"], "status": r["status"], "bins": int(r["n_units"] or 0),
                             "crown_age": r["crown_age"]}
    tree = read_backbone(out / "backbone/backbone.tre")
    matched = {r["genus"]: r for r in rows(out / "backbone/genera.tsv", ("genus", "ott_id"))}
    genera = {leaf.taxon.label for leaf in tree.leaf_node_iter()}
    if genera - matched.keys():
        raise Incomplete(f"{out / 'backbone/genera.tsv'} lacks {len(genera - matched.keys())} genera of the backbone")
    moved = {}                       # genus -> the taxon that the build moved it to
    for genus, r in matched.items():
        if r.get("placement_action") == "reanchored":
            target = re.search(r"\(ott(\d+)\)$", r.get("reanchor_target", ""))
            if not target:
                raise Incomplete(f"{out / 'backbone/genera.tsv'}: {genus} was moved, and no taxon is given")
            moved[genus] = int(target[1])

    prefer = {g: int(r["ott_id"]) for g, r in matched.items() if r["ott_id"]}
    taxonomy = Taxonomy(otol["taxonomy.tsv"], {*genera, *of_genus.values()}, context=context, prefer=prefer)
    other = [g for g, uid in prefer.items() if g in genera and (taxonomy.genus.get(g) or {}).get("ott_id") != uid]
    if other:
        raise ValueError(f"{otol['taxonomy.tsv']} has other ids than the build for {len(other)} genera, such as "
                         f"{sorted(other)[0]}: it is not the taxonomy of the build, or --context differs")

    for leaf in tree.leaf_node_iter():
        row = table.setdefault(leaf.taxon.label, {"genus": leaf.taxon.label, "status": "no_unit", "bins": 0})
        siblings = len(leaf.parent_node.child_nodes()) - 1
        row.update(stem_age=leaf.edge.length, siblings=siblings, on_polytomy=siblings > 1,
                   moved=leaf.taxon.label in moved)
    higher = {g: lineage_from(taxonomy, moved[g]) if g in moved else lineage(taxonomy, g) for g in genera}
    added = polytomies.group_by_taxonomy(tree, higher, taxonomy.rank_name, "all_ranks")
    for leaf in tree.leaf_node_iter():
        group = added.get(leaf.parent_node)
        table[leaf.taxon.label]["would_group"] = f"{group.rank} {group.name}" if group else ""

    records = rows(out / "units/filtered.tsv", ("unit_id", "genus", "species"))
    species = graftunits.species_of_units(records, of_genus)
    parts, members = graftunits.split(
        {g: found for g, found in species.items() if g in genera}, SynthTree(otol["labelled_supertree.tre"]), taxonomy,
        lambda labels: synthesis_support(otol["annotations.json"], labels), lambda queries, refs: {})
    grafted = tips_of(out, table)
    # the part of a BIN is known by its species only; ``split`` puts the others in the largest part before screening
    known, unknown = defaultdict(Counter), Counter()
    for m in members:
        if m["unit_id"] in grafted:
            if m["assigned_by"] == "species":
                known[m["genus"]][m["graft_unit"]] += 1
            else:
                unknown[m["genus"]] += 1
    by_genus = defaultdict(list)
    for part in parts:
        by_genus[part["genus"]].append(part)
    for genus in genera:
        found = by_genus[genus]
        sizes = known[genus].values()
        table[genus].update(not_one_clade=bool(found), parts=len(found) or 1, grafted_parts=len(sizes) if found else "",
                            bins_elsewhere=sum(sizes) - max(sizes, default=0), bins_unknown_part=unknown[genus],
                            evidence_nodes=";".join(p["evidence_node"] for p in found if p["evidence_node"]))
    return table


def tips_of(out: Path, table: dict[str, dict]) -> set[str]:
    """The BINs that are in the subtree of their genus, or are its only one."""
    placed = {r["unit_id"] for r in rows(out / "units_placed.tsv", ("unit_id",))}
    return {r["unit_id"] for r in rows(out / "units/screened_representatives.tsv", ("unit_id", "genus"))
            if r["unit_id"] not in placed and table[r["genus"]]["status"] in IN_TREE}


def summarise(table: dict[str, dict], names: list[str]) -> list[dict]:
    """Counts of genera and their grafted BINs, for ``names`` and for all genera of the build."""
    chosen = [table[n] for n in names if n in table]
    everything = list(table.values())

    def counts(found: list[dict], wanted, bins="bins") -> tuple[int, int]:
        hit = [r for r in found if r["status"] in IN_TREE and wanted(r)]
        return len(hit), sum(r[bins] for r in hit)

    whole, whole_all = counts(chosen, lambda r: True), counts(everything, lambda r: True)
    out = [{"what": "names in the list", "genera": len(names), "all_genera": len(everything)},
           {"what": "with grafted BINs", "share_of": "names in the list", "genera": whole[0], "bins": whole[1],
            "genera_share": whole[0] / len(names), "all_genera": whole_all[0], "all_bins": whole_all[1],
            "all_genera_share": whole_all[0] / len(everything) if everything else ""}]
    for what, wanted, bins in (
            ("stem starts at a polytomy (#199)", lambda r: r["on_polytomy"], "bins"),
            ("of these, taxonomy would group them (#199)", lambda r: r["on_polytomy"] and r["would_group"], "bins"),
            ("not one clade in a published phylogeny (#151)", lambda r: r["not_one_clade"], "bins"),
            ("of these, BINs outside the part with most of them (#151)", lambda r: r["bins_elsewhere"], "bins_elsewhere"),
            ("of these, BINs of an unknown part (#151)", lambda r: r["not_one_clade"] and r["bins_unknown_part"],
             "bins_unknown_part"),
            ("exposed: stem at a polytomy, or not one clade", lambda r: r["on_polytomy"] or r["not_one_clade"], "bins"),
            ("candidates for Gate 1b: would be grouped, or not one clade",
             lambda r: r["on_polytomy"] and r["would_group"] or r["not_one_clade"], "bins")):
        row = {"what": what, "share_of": "with grafted BINs"}
        for prefix, (g, b), (of_g, of_b) in (("", counts(chosen, wanted, bins), whole),
                                             ("all_", counts(everything, wanted, bins), whole_all)):
            row |= {f"{prefix}genera": g, f"{prefix}bins": b, f"{prefix}genera_share": g / of_g if of_g else "",
                    f"{prefix}bins_share": b / of_b if of_b else ""}
        out.append(row)
    return out


@deep_trees()
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Known weaknesses of the backbone in a list of genera (#265).")
    parser.add_argument("outdir", type=Path, help="output folder of the build, which is only read")
    parser.add_argument("--genera", type=Path, required=True, help="one genus per line")
    parser.add_argument("--otol", type=Path, required=True, help="folder with the Open Tree files of the build")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--manifest", type=Path, help="manifest.json of the build")
    source.add_argument("--pins", type=Path, help="without a manifest: checksums of the Open Tree files of the build")
    parser.add_argument("--out", type=Path, required=True, help="folder for the results, outside outdir")
    parser.add_argument("--context", help="with --pins: backbone_build.context of the build, such as Metazoa")
    args = parser.parse_args(argv)
    if bool(args.pins) != bool(args.context):
        parser.error("--context goes with --pins; a manifest has it")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.outdir.resolve() in (args.out.resolve(), *args.out.resolve().parents):
        parser.error("--out must be outside outdir, which is only read")
    try:
        names, otol = read_genera(args.genera), find_otol(args.otol)
        if args.pins and (args.outdir / MANIFEST).exists():
            raise ValueError(f"{args.outdir} has a {MANIFEST}: give that with --manifest, and no --pins")
        with publish(args.out, (OUTPUTS, "summary.tsv", "genera.tsv", "inputs.tsv", "settings.tsv")) as folder:
            pinned, context = (pins_of_manifest(args.manifest, args.outdir) if args.manifest
                               else (read_pins(args.pins), args.context))
            source = args.manifest or args.pins
            digests = verify(otol, pinned, source)
            table = check(args.outdir, otol, context)
            absent = {"status": "not_in_build", "bins": 0}
            write_rows(folder / "genera.tsv", [table.get(n, {"genus": n, **absent}) for n in names], GENUS_COLUMNS)
            found = summarise(table, names)
            write_rows(folder / "summary.tsv", found, SUMMARY_COLUMNS)
            against = OF_MANIFEST if args.manifest else "checksums given by hand"
            write_rows(folder / "inputs.tsv", [
                *({"path": p, "sha256": digest, "checked_against": against} for p, digest in digests.items()),
                *({"path": p, "sha256": _sha256(p)} for p in (
                    source, args.genera, *(args.outdir / name for name in (
                        *BUILD_FILES, *((SEEDS, MANIFEST) if args.manifest else ())))))], INPUT_COLUMNS)
            write_rows(folder / "settings.tsv", [{"setting": f"backbone_build.{name}", "value": value, "from": where}
                                                 for name, value, where in (
                ("context", context, against if args.manifest else "given by hand"),
                *((name, "off" if args.manifest else "unknown", against if args.manifest else "not checked")
                  for name in ("polytomies.taxonomy", "graft_units.mode")))], SETTING_COLUMNS)
            record_outputs(folder)
    except (Incomplete, ValueError, KeyError, TypeError, AttributeError, OSError) as err:
        print(f"ERROR: {type(err).__name__}: {err}", file=sys.stderr)
        return 2
    for r in found:
        print(f"{r['what']}: {r['genera']} genera" + (f", {r['bins']} BINs" if "bins" in r else "")
              + f" (all genera of the build: {r['all_genera']}" + (f", {r['all_bins']} BINs)" if "bins" in r else ")"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
