"""Diversity of samples by unit abundance on a finished run, with intervals over its tree set (#65).

    python -m timegraft.sample_pd OUTDIR --out FOLDER
        (--manifest manifest.json | --configfile config/config.yaml ...)
        (--table samples.tsv [--format long|wide] | --asvs asvs.fasta --asv-table asv_table.tsv)
        [--replicates all|1,2,5-10] [--records records.tsv] [--trees] [--modes] [--threads N] [--whole]

For samples that were not part of the run: the workflow measures its own in ``treeset_diversity``. The measures, the
intervals and the rank stability are those of that step (``timegraft.treeset``, #146), on the subtrees of the samples'
units (``timegraft.subtree``, #163) with the path to the root of the whole tree, so the values are those of the whole
trees. Reads the output folder of the run and never writes to it, and asks no web service.

``--table`` is tab-separated, in one of two forms: long, with the columns ``sample``, ``unit_id`` and, optionally,
``abundance``; or wide, with ``unit_id`` as its first column and one column of abundances per sample. Without
abundances every unit counts 1. A unit listed twice for a sample is summed. A table that starts with ``unit_id`` and
has a column ``sample`` could be either, with a sample of that name, and is refused unless ``--format`` says which.

A unit that is not in the tree cannot count. The measures are of the units that are, and every sample's share of units
and of abundance in the tree is reported next to them; ``missing.tsv`` lists the others with the reason. A sample with
one unit in the tree has a PD, its path to the root, but no MPD (``nan``). A sample without any has no result. If that
is so for all samples, the tables of results have a header only, and the coverage is reported all the same.

With ``--asvs`` and ``--asv-table`` (columns ``sample``, ``asv_id``, ``reads``) the samples are of sequences instead of
units. They are matched to units of the tree, or placed on it, as the workflow's ``place_asvs`` does it, and replayed
on every replicate as ``treeset_diversity`` does. The tables then speak of ASVs where they say units, and
``placements.tsv`` says where each went. A name may not differ from another, or from a unit or genus of the run, only
in upper and lower case.

``where.tsv`` says for every sample what it consists of: how many of its units or ASVs, and how much of its abundance,
are a unit of a genus subtree (``grafted_unit``), a unit that was itself only placed by similarity or on the stem of its
genus (``placed_unit``), an ASV equally near to several units (``ambiguous``), an ASV placed below the matching
identity (``placed_asv``), or not in the tree (``not_in_tree``). The five add up to the sample. A genus without units
that a run keeps as a tip under its own name is no unit, and counts as not in the tree. ``inputs.tsv`` has the checksums
of the tables and sequences given, so that a later step can tell whether results are of the same samples.

Writes ``diversity.tsv`` (per measure and sample or pair of samples: the value on the point tree, the median and the
95% interval), ``pd_ranks.tsv``, ``coverage.tsv``, ``missing.tsv``, ``where.tsv``, ``replicates.tsv.gz`` (every value)
and ``sample_tips.tsv`` (the abundance of every tip per sample, as measured). With ``--trees`` also ``point.tre`` and
``replicates.tre`` (one per line), the trees of those tips. The length of a tree's root edge is the path to the root of
the whole tree, which counts in PD, UniFrac and PhyloSor here and is not read by every other program.

With ``--modes`` also ``modes.tsv``: the samples measured with and without what was placed by similarity, on the trees
as they are, with every genus as a polytomy, and without a tree (``timegraft.modes``, #265); and
``modes_replicates.tsv.gz``, every value on every replicate in the ways with a tree, as two ways are to be compared on the
same replicates. With ``--modes`` and ``--trees`` the folder ``mode_trees`` holds a folder for each of these ways, such as
``grafted_polytomy``, with its trees, tips and values, for ``examples/sample_diversity.R``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import logging
import math
import sys
from collections import Counter, defaultdict
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory

import dendropy

from timegraft import modes, treeset
from timegraft.deep import deep_trees
from timegraft.modes import TIP_COLUMNS, VALUE_COLUMNS, tip_rows, value_rows
from timegraft.placement import PLACEMENT_COLUMNS, classify, place_all, vsearch_hits
from timegraft.quality import Incomplete, _sha256, rows
from timegraft.replicates import RowWriter, newick, rate_factor, write_rows
from timegraft.seqio import read_fasta, read_tsv
from timegraft.subtree import OUTPUTS, Run, add_run_arguments, prune, publish, record_outputs, resolve, tips

log = logging.getLogger(__name__)

COVERAGE_COLUMNS = ("sample", "units", "units_in_tree", "units_share", "abundance", "abundance_in_tree",
                    "abundance_share")
MISSING_COLUMNS = ("sample", "unit_id", "abundance", "abundance_share", "reason")
INPUT_COLUMNS = ("input", "sha256")
RUN_COLUMNS = ("what", "value")
WHERE = ("grafted_unit", "placed_unit", "ambiguous", "placed_asv", "not_in_tree")
WHERE_COLUMNS = ("sample", "where", "units", "units_share", "abundance", "abundance_share")
PRODUCTS = (OUTPUTS, "diversity.tsv", "pd_ranks.tsv", "replicates.tsv.gz", "coverage.tsv", "missing.tsv",
            "where.tsv", "inputs.tsv", "run.tsv", "placements.tsv", "sample_tips.tsv", "point.tre", "replicates.tre",
            "modes.tsv", "modes_replicates.tsv.gz", "mode_trees")


def read_table(path: Path, form: str | None = None) -> dict[str, dict[str, float]]:
    """sample -> unit -> abundance, from a long or a wide table; abundances of 0 are left out. ``form`` is ``long`` or
    ``wide``; without it the header decides, and one that fits both is refused."""
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = [c.strip() for c in next(reader, [])]
        rows = [(reader.line_num, [c.strip() for c in row]) for row in reader if any(c.strip() for c in row)]
    if len(set(header)) != len(header) or "" in header:
        raise ValueError(f"{path}: a column name is empty or occurs twice")
    fits = {"long": {"sample", "unit_id"} <= set(header), "wide": header[:1] == ["unit_id"] and len(header) > 1}
    if form and not fits[form] or not any(fits.values()):
        raise ValueError(f"{path}: needs the columns sample and unit_id (long), or unit_id first and a column per "
                         f"sample (wide){f'; it is not {form}' if form else ''}")
    if not form and all(fits.values()):
        raise ValueError(f"{path}: this can be a long table, or a wide one with a sample named 'sample'. Say which "
                         "with --format long or --format wide, or put the column sample first in a long table")
    long = form == "long" or not form and fits["long"]
    if long and "abundance" not in header and len(header) > 2:
        raise ValueError(f"{path}: a long table with the columns {', '.join(header)} needs one named abundance; "
                         "without other columns every unit counts 1")
    samples: dict[str, dict[str, float]] = {} if long else {name: {} for name in header[1:]}

    def add(line: int, sample: str, unit: str, text: str) -> None:
        try:
            value = float(text)
        except ValueError:
            value = math.nan
        if not (math.isfinite(value) and value >= 0):
            raise ValueError(f"{path}, line {line}: abundance {text!r} of {unit} in {sample} is not a number of at "
                             "least 0")
        if value:
            samples[sample][unit] = samples[sample].get(unit, 0.0) + value

    for line, row in rows:
        if len(row) != len(header):
            raise ValueError(f"{path}, line {line}: {len(row)} fields, the header has {len(header)}")
        cells = dict(zip(header, row))
        if not cells["unit_id"] or long and not cells["sample"]:
            raise ValueError(f"{path}, line {line}: no unit or no sample")
        if long:
            samples.setdefault(cells["sample"], {})
            add(line, cells["sample"], cells["unit_id"], cells.get("abundance", "1"))
        else:
            for sample in header[1:]:
                add(line, sample, cells["unit_id"], cells[sample])
    if not samples:
        raise ValueError(f"{path}: no samples")
    return samples


def read_asvs(fasta: Path, table: Path) -> tuple[list[tuple[str, str]], dict[str, dict[str, float]]]:
    """The sequences, and sample -> ASV -> reads. ``timegraft.case_study check`` looks at both far more closely."""
    asvs = list(read_fasta(fasta))
    names = {name for name, _ in asvs}
    spelled: dict[str, str] = {}
    for name, _ in asvs:
        other = spelled.setdefault(name.lower(), name)
        if other != name:
            raise ValueError(f"{fasta}: {name} and {other} differ only in upper and lower case, which is one name to "
                             "the tree")
    if len(names) != len(asvs):
        twice = next(name for name, n in Counter(name for name, _ in asvs).items() if n > 1)
        raise ValueError(f"{fasta}: {twice} occurs twice")
    samples: dict[str, dict[str, float]] = defaultdict(dict)
    for line, row in enumerate(read_tsv(table), 2):
        try:
            sample, asv, reads = row["sample"], row["asv_id"], float(row["reads"])
        except (KeyError, TypeError, ValueError):
            raise ValueError(f"{table}, line {line}: needs sample, asv_id and a number of reads") from None
        if not (math.isfinite(reads) and reads >= 0):
            raise ValueError(f"{table}, line {line}: {reads} reads")
        if asv not in names:
            raise ValueError(f"{table}, line {line}: {asv} has no sequence in {fasta}")
        found = samples[sample]
        if reads:
            found[asv] = found.get(asv, 0.0) + reads
    if not samples:
        raise ValueError(f"{table}: no samples")
    return asvs, dict(samples)


def map_asvs(run: Run, tree: dendropy.Tree, asvs: list[tuple[str, str]], threads: int) -> list[dict]:
    """The rows of ``placements.tsv``, with the ASVs that match no unit placed on ``tree``: what the workflow's rule
    ``place_asvs`` does, from the output folder of a run that was not given the ASVs."""
    in_tree = tips(tree)
    unit_genus = {r["unit_id"]: r["genus"] for r in read_tsv(run.out / "units/representatives.tsv")}
    # a tree's namespace ignores case, and that of a replicate has the genera of the backbone too: an ASV with such a
    # name would get the spelling that is there
    taken = {name.lower(): name for name in {*unit_genus.values(), *unit_genus, *in_tree} if name}
    clash = sorted(f"{name} ({taken[name.lower()]})" for name, _ in asvs if name.lower() in taken)
    if clash:
        raise ValueError(f"ASVs have the names of units or genera, upper and lower case aside: {', '.join(clash[:5])}")
    cfg = run.placement
    record_unit, refs = {}, []
    for r in rows(run.out / "units/filtered.tsv", ("record_id", "unit_id", "sequence")):
        if r["unit_id"] in in_tree:
            record_unit[r["record_id"]] = r["unit_id"]
            refs.append((r["record_id"], r["sequence"]))
    hits = vsearch_hits(asvs, refs, min_identity=cfg["place_identity"], query_cov=cfg.get("query_cov", 0.9),
                        maxaccepts=cfg.get("maxaccepts", 20), threads=threads)
    found = classify(hits, [name for name, _ in asvs], record_unit, unit_genus, in_tree, cfg["match_identity"])
    placed = place_all(tree, found, height=cfg.get("height", "rate"), rate=run.rate,
                       terminal_fraction=cfg.get("terminal_fraction", 0.5))
    return [{k: "" if v is None else v for k, v in row.items()} for row in placed]


def rooted(tree: dendropy.Tree) -> dendropy.Tree:
    """``tree`` with its root edge as an edge like any other, under a new root, so that it counts in the measures."""
    old = tree.seed_node
    root = dendropy.Node()
    tree.seed_node = root
    root.add_child(old)
    root.edge.length = 0.0
    return tree


def coverage(samples: dict[str, dict[str, float]], reasons: dict[str, str]) -> tuple[list[dict], list[dict]]:
    """Per sample, the units and the abundance that are in the tree, and the units that are not (``reasons``)."""
    covered, missing = [], []
    for sample, units in sorted(samples.items()):
        total = sum(units.values())
        inside = {u: a for u, a in units.items() if u not in reasons}
        covered.append({"sample": sample, "units": len(units), "units_in_tree": len(inside),
                        "units_share": len(inside) / len(units) if units else "", "abundance": total,
                        "abundance_in_tree": sum(inside.values()),
                        "abundance_share": sum(inside.values()) / total if total else ""})
        missing += [{"sample": sample, "unit_id": u, "abundance": a, "abundance_share": a / total,
                     "reason": reasons[u]} for u, a in sorted(units.items()) if u in reasons]
    return covered, missing


def where_they_sit(samples: dict[str, dict[str, float]], tip_of: dict[str, str], placed_units: set[str],
                   placements: list[dict]) -> list[dict]:
    """Per sample and kind of place (``WHERE``), its units or ASVs and their abundance; every kind has a row."""
    status = {p["asv_id"]: p["status"] for p in placements}

    def kind(name: str) -> str:
        if name not in tip_of:
            return "not_in_tree"
        if status.get(name, "matched") != "matched":
            return {"matched_ambiguous": "ambiguous", "placed": "placed_asv"}[status[name]]
        return "placed_unit" if tip_of[name] in placed_units else "grafted_unit"

    table = []
    for sample, units in sorted(samples.items()):
        amounts: dict[str, list[float]] = {k: [] for k in WHERE}
        for name, amount in units.items():
            amounts[kind(name)].append(amount)
        total = sum(units.values())
        table += [{"sample": sample, "where": k, "units": len(found),
                   "units_share": len(found) / len(units) if units else "", "abundance": sum(found),
                   "abundance_share": sum(found) / total if total else ""} for k, found in amounts.items()]
    return table


def measure_samples(args: argparse.Namespace, out: Path) -> None:
    """What the command line ``args`` asks for, written in ``out``."""
    asvs, samples = (read_asvs(args.asvs, args.asv_table) if args.asvs
                     else ([], read_table(args.table, args.format)))
    given = {name: getattr(args, name) for name in ("table", "asvs", "asv_table")}
    write_rows(out / "inputs.tsv", [{"input": name, "sha256": _sha256(path)} for name, path in given.items() if path],
               INPUT_COLUMNS)
    run = Run.of(args)
    numbers = run.numbers(args.replicates)
    write_rows(out / "run.tsv", [{"what": "outdir", "value": args.outdir},
                                 {"what": "settings", "value": run.settings_from},
                                 {"what": "manifest_sha256", "value": _sha256(args.manifest) if args.manifest else ""},
                                 {"what": "replicates", "value": ",".join(map(str, numbers))}],
               RUN_COLUMNS)
    if not numbers:
        raise ValueError("no replicates: an interval needs a run with a tree set")
    point_tree = run.point()
    placed_units = run.placed_units()
    placements = []
    if args.asvs:
        placements = map_asvs(run, point_tree, asvs, args.threads)
        tip_of = {p["asv_id"]: p["tip"] for p in placements if p["tip"]}
        reasons = {p["asv_id"]: "no unit near enough" for p in placements if not p["tip"]}
    else:
        # the genera without units that a run can keep are tips too, but no units
        every = tips(point_tree)
        in_tree = every & (placed_units | {
            r["unit_id"] for r in read_tsv(run.out / "units/screened_representatives.tsv")})
        asked = {u for units in samples.values() for u in units}
        tip_of = {u: u for u in asked & in_tree}
        found = {r["name"]: r["reason"] or r["status"] for r in resolve(sorted(asked), run, in_tree, args.records)
                 if r["name"] not in in_tree and r["matched_as"] in ("unit", "")}
        reasons = {u: "a genus without units" if u in every else found.get(u, "not a unit id") for u in asked - in_tree}
    covered, missing = coverage(samples, reasons)
    write_rows(out / "coverage.tsv", covered, COVERAGE_COLUMNS)
    write_rows(out / "missing.tsv", missing, MISSING_COLUMNS)
    write_rows(out / "where.tsv", where_they_sit(samples, tip_of, placed_units, placements), WHERE_COLUMNS)
    if args.asvs:
        write_rows(out / "placements.tsv", placements, PLACEMENT_COLUMNS)
    empty = [r["sample"] for r in covered if not r["units_in_tree"]]
    if empty:
        log.warning("%d samples have no unit in the tree and no result: %s", len(empty), ", ".join(empty[:5]))
    on_tips: dict[str, dict[str, float]] = {}     # ASVs that match one unit add up
    for sample, units in samples.items():
        for unit, amount in units.items():
            if unit in tip_of:
                found_in = on_tips.setdefault(sample, {})
                found_in[tip_of[unit]] = found_in.get(tip_of[unit], 0.0) + amount
    samples = on_tips
    write_rows(out / "sample_tips.tsv", tip_rows(samples), TIP_COLUMNS)
    keep = {u for units in samples.values() for u in units}
    trees = {name: out / f"{name}.tre" for name in ("point", "replicates")} if args.trees else {}
    for path in trees.values():
        path.write_text("")
    if not keep:
        write_rows(out / "diversity.tsv", [], treeset.INTERVAL_COLUMNS)
        write_rows(out / "pd_ranks.tsv", [], treeset.RANK_COLUMNS)
        if args.modes:
            write_rows(out / "modes.tsv", [], modes.MODE_COLUMNS)
            write_rows(out / "modes_replicates.tsv.gz", [], modes.MODE_VALUE_COLUMNS)
        with RowWriter(out / "replicates.tsv.gz", VALUE_COLUMNS):
            return
    placements = [p for p in placements if p["status"] not in ("matched", "unplaced")]
    placed = {p["tip"] for p in placements} & keep
    if run.placement.get("height", "rate") == "rate":
        # an ASV joins at an age that follows from its identity alone, so those of no sample make no difference. With
        # height: terminal each shortens the edge that the next one joins, so all are replayed, in their order
        placements = [p for p in placements if p["tip"] in keep]
    # what a replicate has to hold: the units of the samples, and those that the placed ASVs are anchored to
    wanted = (keep - placed) | {u for p in placements for u in p["unit_id"].split(";")}
    log.info("%d samples, %d tips in the tree, %d of them placed ASVs; %d units or ASVs not in it", len(samples),
             len(keep), len(placed), len(reasons))

    def values_on(tree: dendropy.Tree, samples: dict[str, dict[str, float]]) -> dict[str, dict[tuple, float]]:
        a, b, _ = treeset.metrics(rooted(tree), samples)
        return {**{m: {(r["sample"],): r[m] for r in a} for m in treeset.ALPHA_METRICS},
                **{m: {(r["sample_a"], r["sample_b"]): r[m] for r in b} for m in treeset.BETA_METRICS}}

    ways = None
    if args.modes:
        ways = modes.for_samples(samples, tips(point_tree) - placed, run.placements, placements,
                                 read_tsv(run.out / "units/screened_representatives.tsv"), values_on,
                                 out / "mode_trees" if args.trees else None)
        wanted |= ways.needed - placed

    def measure(tree: dendropy.Tree, name: str) -> dict[str, dict[tuple, float]]:
        tree = prune(tree, keep)
        if trees:
            with open(trees[name], "a") as handle:
                handle.write(newick(tree).strip() + "\n")
        return values_on(tree, samples)

    if ways:
        ways.add(point_tree)
    point = measure(point_tree, "point")
    values = {m: defaultdict(list) for m in point}
    pd_by_sample: dict[str, dict[int, float]] = defaultdict(dict)
    with (TemporaryDirectory() as folder, RowWriter(out / "replicates.tsv.gz", VALUE_COLUMNS) as writer,
          RowWriter(out / "modes_replicates.tsv.gz", modes.MODE_VALUE_COLUMNS) if ways else nullcontext() as by_mode):
        for r, tree in run.replicates(numbers, Path(folder), None if args.whole else wanted):
            if placements:
                treeset.place_replicate(tree, placements, {}, run.settings, r, rate=run.rate,
                                        factor=rate_factor(run.settings, r)[0],
                                        height=run.placement.get("height", "rate"),
                                        terminal_fraction=run.placement.get("terminal_fraction", 0.5))
            lost = keep - tips(tree)
            if lost:
                raise ValueError(f"replicate {r} lacks {len(lost)} tips of the point tree: "
                                 f"{', '.join(sorted(lost)[:5])}")
            for row in ways.add(tree, r) if ways else ():
                by_mode.write(row)
            for metric, by_key in measure(tree, "replicates").items():
                for row in value_rows(metric, by_key, r):
                    writer.write(row)
                for key, value in by_key.items():
                    values[metric][key].append(value)
                    if metric == "faith_pd":
                        pd_by_sample[key[0]][r] = value
    table = []
    for metric, by_key in values.items():
        table += treeset.summarise(metric, by_key, {k: v for k, v in point[metric].items() if not math.isnan(v)})
    write_rows(out / "diversity.tsv", table, treeset.INTERVAL_COLUMNS)
    write_rows(out / "pd_ranks.tsv", treeset.rank_stability(pd_by_sample), treeset.RANK_COLUMNS)
    if ways:
        write_rows(out / "modes.tsv", ways.rows(), modes.MODE_COLUMNS)
        ways.write_folders()


@deep_trees()
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Diversity of samples on a run's trees, with intervals (#65).")
    add_run_arguments(parser)
    parser.add_argument("--table", type=Path, help="abundance of units per sample, long or wide")
    parser.add_argument("--format", choices=("long", "wide"), help="the form of --table, where its header fits both")
    parser.add_argument("--asvs", type=Path, help="instead of --table: sequences to map onto the tree (FASTA)")
    parser.add_argument("--asv-table", type=Path, help="with --asvs: sample, asv_id, reads")
    parser.add_argument("--out", type=Path, required=True, help="folder for the results, outside outdir")
    parser.add_argument("--replicates", default="all", help="all (default) or numbers such as 1,2,5-10")
    parser.add_argument("--records", type=Path, help="the record table the run read, to tell units it rejected from "
                                                     "units it never had")
    parser.add_argument("--trees", action="store_true", help="write the trees of the samples' tips too")
    parser.add_argument("--modes", action="store_true", help="measure without placed units, on polytomies and without "
                                                             "a tree as well (timegraft.modes); with --trees also the "
                                                             "trees of these ways")
    parser.add_argument("--threads", type=int, default=1, help="for the search of --asvs")
    parser.add_argument("--whole", action="store_true", help="assemble every replicate whole (see timegraft.subtree)")
    args = parser.parse_args(argv)
    if bool(args.table) == bool(args.asvs) or bool(args.asvs) != bool(args.asv_table):
        parser.error("give --table, or --asvs and --asv-table")
    if args.asvs and args.format:
        parser.error("--format is for --table")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    try:
        with publish(args.out, PRODUCTS) as out:
            measure_samples(args, out)
            record_outputs(out)
    except (Incomplete, ValueError, OSError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
