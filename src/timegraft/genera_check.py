"""What two known weaknesses of the backbone mean for a list of genera, on a finished build (#265).

    python -m timegraft.genera_check OUTDIR --genera genera.txt --otol FOLDER --out FOLDER [--context Metazoa]

- **Old stems (#199).** Where the Open Tree synthesis leaves a node unresolved, all its children hang from it, and
  their stems have the age of that node, which can be far too old. ``on_polytomy`` marks a genus whose stem starts at a
  node with more than two children. ``would_group`` names the taxon that ``backbone_build.polytomies.taxonomy:
  all_ranks`` would join it in below that node. Those are the genera whose stem the option could change; for the
  others on a polytomy the taxonomy gives no closer relatives.
- **Forced monophyly (#151).** ``not_one_clade`` marks a genus whose sampled species a published phylogeny in the
  synthesis puts in different clades, together with other genera of the build, by the rule of
  ``backbone_build.graft_units.mode: phylogeny`` (``timegraft.graftunits``). The build grafted it as one clade.
  ``bins_elsewhere`` counts the BINs whose species is outside the largest part. BINs without a species that the
  synthesis holds count for the largest part here, so more can be.

Reads the output folder of a build that made its own backbone and three Open Tree files, which must be those of the
build: ``labelled_supertree.tre``, ``annotations.json`` and ``taxonomy.tsv``, in FOLDER or one folder below it. It runs
nothing of Gate 1b, changes nothing and asks no web service. A flag says that there is evidence of the weakness, not
that the age or the clade is wrong, and the absence of one does not say that they are right.

Writes ``genera.tsv``, with a row per genus of the list (and what became of those that are not in the tree),
``summary.tsv``, the counts for the list next to those for all genera of the build, and ``inputs.tsv``, the checksums
of the files read. Exit status 0, or 2 if something is missing or malformed.
"""

from __future__ import annotations

import argparse
import logging
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from timegraft import graftunits, polytomies
from timegraft.backbone import read_backbone
from timegraft.otol_static import SynthTree, Taxonomy, lineage, synthesis_support
from timegraft.quality import Incomplete, _sha256, rows
from timegraft.reanchor import lineage_from
from timegraft.replicates import write_rows
from timegraft.subtree import publish

log = logging.getLogger(__name__)

GENUS_COLUMNS = ("genus", "status", "bins", "stem_age", "crown_age", "on_polytomy", "siblings", "would_group",
                 "not_one_clade", "parts", "bins_elsewhere", "evidence_nodes", "moved")
SUMMARY_COLUMNS = ("what", "genera", "genera_share", "bins", "bins_share", "all_genera", "all_genera_share", "all_bins",
                   "all_bins_share")
IN_TREE = ("subtree", "single_unit")
OTOL_FILES = ("labelled_supertree.tre", "annotations.json", "taxonomy.tsv")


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
    elsewhere = Counter(m["genus"] for m in members if m["graft_unit"] != m["genus"] and m["unit_id"] in grafted)
    by_genus = defaultdict(list)
    for part in parts:
        by_genus[part["genus"]].append(part)
    for genus in genera:
        found = by_genus[genus]
        table[genus].update(not_one_clade=bool(found), parts=len(found) or 1, bins_elsewhere=elsewhere[genus],
                            evidence_nodes=";".join(p["evidence_node"] for p in found if p["evidence_node"]))
    return table


def tips_of(out: Path, table: dict[str, dict]) -> set[str]:
    """The BINs that are in the subtree of their genus, or are its only one."""
    placed = {r["unit_id"] for r in rows(out / "units_placed.tsv", ("unit_id",))}
    return {r["unit_id"] for r in rows(out / "units/screened_representatives.tsv", ("unit_id", "genus"))
            if r["unit_id"] not in placed and table[r["genus"]]["status"] in IN_TREE}


def summarise(table: dict[str, dict], names: list[str]) -> list[dict]:
    """Counts of genera and their BINs, for ``names`` and for all genera, as shares of those in the tree."""
    chosen = [table[n] for n in names if n in table]
    everything = list(table.values())

    def counts(found: list[dict], wanted, bins="bins") -> tuple[int, int]:
        hit = [r for r in found if r["status"] in IN_TREE and wanted(r)]
        return len(hit), sum(r[bins] for r in hit)

    out = [{"what": "names in the list", "genera": len(names), "all_genera": len(everything)}]
    whole, whole_all = counts(chosen, lambda r: True), counts(everything, lambda r: True)
    for what, wanted, bins in (
            ("in the tree", lambda r: True, "bins"),
            ("stem starts at a polytomy (#199)", lambda r: r["on_polytomy"], "bins"),
            ("of these, taxonomy would group it (#199)", lambda r: r["on_polytomy"] and r["would_group"], "bins"),
            ("not one clade in a published phylogeny (#151)", lambda r: r["not_one_clade"], "bins"),
            ("of these, BINs outside the largest part (#151)", lambda r: r["bins_elsewhere"], "bins_elsewhere"),
            ("either: would be grouped, or not one clade",
             lambda r: r["on_polytomy"] and r["would_group"] or r["not_one_clade"], "bins")):
        row = {"what": what}
        for prefix, (g, b), (of_g, of_b) in (("", counts(chosen, wanted, bins), whole),
                                             ("all_", counts(everything, wanted, bins), whole_all)):
            row |= {f"{prefix}genera": g, f"{prefix}bins": b, f"{prefix}genera_share": g / of_g if of_g else "",
                    f"{prefix}bins_share": b / of_b if of_b else ""}
        out.append(row)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Known weaknesses of the backbone in a list of genera (#265).")
    parser.add_argument("outdir", type=Path, help="output folder of the build, which is only read")
    parser.add_argument("--genera", type=Path, required=True, help="one genus per line")
    parser.add_argument("--otol", type=Path, required=True, help="folder with the Open Tree files of the build")
    parser.add_argument("--out", type=Path, required=True, help="folder for the results, outside outdir")
    parser.add_argument("--context", default="Metazoa", help="backbone_build.context of the build (Metazoa)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.outdir.resolve() in (args.out.resolve(), *args.out.resolve().parents):
        parser.error("--out must be outside outdir, which is only read")
    try:
        names, otol = read_genera(args.genera), find_otol(args.otol)
        with publish(args.out, ("summary.tsv", "genera.tsv", "inputs.tsv")) as folder:
            table = check(args.outdir, otol, args.context)
            absent = {"status": "not_in_build", "bins": 0}
            write_rows(folder / "genera.tsv", [table.get(n, {"genus": n, **absent}) for n in names], GENUS_COLUMNS)
            found = summarise(table, names)
            write_rows(folder / "summary.tsv", found, SUMMARY_COLUMNS)
            read = [args.genera, *otol.values(), args.outdir / "backbone/backbone.tre", args.outdir / "provenance.tsv"]
            write_rows(folder / "inputs.tsv", [{"path": p, "sha256": _sha256(p)} for p in read], ("path", "sha256"))
    except (Incomplete, ValueError, KeyError, OSError) as err:
        print(f"ERROR: {type(err).__name__}: {err}", file=sys.stderr)
        return 2
    for r in found:
        print(f"{r['what']}: {r['genera']} genera" + (f", {r['bins']} BINs" if "bins" in r else "")
              + f" (all genera of the build: {r['all_genera']}" + (f", {r['all_bins']} BINs)" if "bins" in r else ")"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
