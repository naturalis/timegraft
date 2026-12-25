"""The quality report of a finished run (#153): is every unit accounted for, and does every replicate hold the same tips?

    python -m timegraft.quality RECORDS OUTDIR --out FOLDER [--genera-report genera.tsv] [--backbone FILE]

Reads the output folder of a run and never writes to it, asks no web service and runs no workflow, so it can be run
on the outputs of a frozen build. Two trees of a run hold different tips, and the report keeps them apart:

- ``grafted.tre``: the backbone with the genus subtrees. The replicate trees hold these tips and no others;
- ``timegraft.tre``: the same tree after ``place_units`` added the units without a usable genus and those set aside.
  Those units are in no replicate; ``treeset.place_replicate`` replays them where a replicate needs them (#146).

Every unit of the records is therefore given one status:

- ``grafted``: a tip of ``grafted.tre`` (and so of ``timegraft.tre`` and of every replicate);
- ``placed``: a tip of ``timegraft.tre`` only, with the row of ``units_placed.tsv`` that put it there;
- ``not_placed``: ``units_placed.tsv`` says it matched nothing well enough, or that placement was off;
- ``not_in_backbone``: its genus is in ``genera/missing_from_backbone.tsv``;
- ``rejected``: every one of its records is in ``units/rejected.tsv``;
- ``unaccounted``: none of these, or the tables and the trees disagree about it. Any such unit fails the report.

The replicates are checked from their stored parts (replicate backbones and genus tables), without assembling a tree.
Which genera were built, and why others were not, is the genus report of the build (#152, #244): its table is read
with ``--genera-report``, not worked out again here.

Writes ``quality_report.md``, ``quality_report.tsv`` (one row per check) and ``quality_units.tsv.gz`` (one row per
unit). Exits 0 if every check passes, 1 if one fails, 2 if the evidence is missing or malformed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Iterator

from timegraft.replicates import RowWriter

CHECK_COLUMNS = ("check", "result", "value", "detail")
UNIT_COLUMNS = ("unit_id", "genus", "status", "reason")
IN_TREE = ("placed", "genus_stem")             # statuses of units_placed.tsv that put a unit in timegraft.tre
NOT_PLACED = ("unplaced", "not_attempted")
SHOWN = 5                                      # examples named in a check's detail

# a tip label follows "(" or "," or starts the text (a tree of one tip); an internal label follows ")"
_TIP = re.compile(r"(?:^|[(,])\s*(?:'((?:[^']|'')*)'|([^\s'(),:;\[\]]+))")
_COMMENT = re.compile(r"\[[^\]]*\]")


class Incomplete(Exception):
    """A file the report needs is missing, lacks a column, or is malformed."""


def tip_labels(newick: str) -> list[str]:
    """The tip labels of a Newick string, in order, without parsing the tree (a release has over a million tips)."""
    if "[" in newick:
        newick = _COMMENT.sub("", newick)
    return [quoted.replace("''", "'") if quoted else plain for quoted, plain in _TIP.findall(newick.strip())]


def rows(path: Path, columns: tuple[str, ...]) -> Iterator[dict]:
    """The rows of a table (plain or gzipped), which must exist with ``columns`` and whole rows."""
    if not path.is_file():
        raise Incomplete(f"{path}: missing")
    csv.field_size_limit(sys.maxsize)
    try:
        with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            lacking = [c for c in columns if c not in (reader.fieldnames or ())]
            if lacking:
                raise Incomplete(f"{path}: lacks column(s) {', '.join(lacking)}")
            for row in reader:
                if None in row or None in row.values():
                    raise Incomplete(f"{path}, line {reader.line_num}: wrong number of fields (truncated?)")
                yield row
    except (EOFError, OSError) as err:  # a gzip file cut short
        raise Incomplete(f"{path}: {err}") from err


def read_tips(path: Path) -> list[str]:
    if not path.is_file():
        raise Incomplete(f"{path}: missing")
    text = path.read_text()
    if not text.rstrip().endswith(";"):
        raise Incomplete(f"{path}: does not end in ';' (truncated?)")
    return tip_labels(text)


def _some(names) -> str:
    names = sorted(names)
    return ", ".join(names[:SHOWN]) + (f" and {len(names) - SHOWN} more" if len(names) > SHOWN else "")


def _duplicates(labels: list[str]) -> list[str]:
    return [label for label, n in Counter(labels).items() if n > 1]


def _check(name: str, bad, value, detail: str = "") -> dict:
    return {"check": name, "result": "fail" if bad else "pass", "value": value, "detail": detail}


def account(records: Path, out: Path) -> tuple[list[dict], list[dict]]:
    """The status of every unit of ``records``, and the checks on them (see the module docstring)."""
    n_records: Counter = Counter()
    for row in rows(records, ("record_id", "unit_id")):
        n_records[row["unit_id"]] += 1
    if not n_records:
        raise Incomplete(f"{records}: no records")
    genus = {r["unit_id"]: r["genus"] for r in rows(out / "units/representatives.tsv", ("unit_id", "genus"))}
    unassigned = {r["unit_id"] for r in rows(out / "units/unassigned.tsv", ("unit_id",))}
    absent = {r["genus"] for r in rows(out / "genera/missing_from_backbone.tsv", ("genus",))}
    rejected: dict[str, dict[str, str]] = {}   # only for units that no later table explains
    for r in rows(out / "units/rejected.tsv", ("record_id", "unit_id", "reason")):
        if r["unit_id"] not in genus and r["unit_id"] not in unassigned and r["reason"]:
            rejected.setdefault(r["unit_id"], {})[r["record_id"]] = r["reason"]
    placement, repeated = {}, []
    for r in rows(out / "units_placed.tsv", ("unit_id", "reason", "status")):
        if r["unit_id"] in placement:
            repeated.append(r["unit_id"])
        placement[r["unit_id"]] = (r["status"], r["reason"])
    grafted_labels, final_labels = read_tips(out / "grafted.tre"), read_tips(out / "timegraft.tre")
    grafted, final = set(grafted_labels), set(final_labels)

    table = []
    for unit in sorted(n_records):
        status, reason = placement.get(unit, ("", ""))
        why = rejected.get(unit, {})
        if unit in grafted:
            if status:      # grafted and set aside at once
                found = ("unaccounted", f"in grafted.tre, but {status} in units_placed.tsv")
            else:
                found = ("grafted", "") if unit in final else ("unaccounted", "in grafted.tre, not in timegraft.tre")
        elif status in IN_TREE:
            found = ("placed", f"{status}: {reason}") if unit in final else (
                "unaccounted", f"{status} in units_placed.tsv, not in timegraft.tre")
        elif unit in final:
            found = ("unaccounted", "in timegraft.tre, with no placement that put it there")
        elif status in NOT_PLACED and reason:
            found = ("not_placed", f"{status}: {reason}")
        elif status:
            found = ("unaccounted", f"status {status!r} without a reason, or unknown")
        elif genus.get(unit) in absent:
            found = ("not_in_backbone", "genus not in the backbone")
        elif why and len(why) == n_records[unit]:
            found = ("rejected", "; ".join(sorted(set(why.values()))))
        else:
            found = ("unaccounted", "in no tree, and no table says why")
        table.append({"unit_id": unit, "genus": genus.get(unit, ""), "status": found[0], "reason": found[1]})

    lost = [r["unit_id"] for r in table if r["status"] == "unaccounted"]
    unknown = final.union(grafted, placement).difference(n_records)
    doubled = {*_duplicates(grafted_labels), *_duplicates(final_labels), *repeated}
    checks = [
        _check("units accounted for", lost, f"{len(table) - len(lost)} of {len(table)}", _some(lost)),
        _check("no tip or placement without records", unknown, len(unknown), _some(unknown)),
        _check("no unit twice in a tree or in units_placed.tsv", doubled, len(doubled), _some(doubled)),
    ]
    return table, checks


def check_replicates(out: Path, backbone: Path) -> list[dict]:
    """Whether every replicate, assembled from its parts, would hold exactly the tips of ``grafted.tre``."""
    folder = out / "replicates"
    seeds = [int(r["replicate"]) for r in rows(folder / "seeds.tsv", ("replicate", "seed"))]
    if not seeds or len(set(seeds)) != len(seeds):
        raise Incomplete(f"{folder / 'seeds.tsv'}: no replicates, or one twice")
    grafted = set(read_tips(out / "grafted.tre"))
    genera = set(read_tips(backbone))
    singles = {r["genus"]: r["unit_id"] for r in rows(out / "genera/singles.tsv", ("genus", "unit_id"))}
    shards = sorted((out / "subtrees").glob("shard_*.tsv"))
    if not shards:
        raise Incomplete(f"{out / 'subtrees'}: no shard tables")
    shard_of, point = {}, {}
    for path in shards:
        for r in rows(path, ("genus", "newick")):
            if r["genus"] in point:
                raise Incomplete(f"{path}: {r['genus']} is in two shards")
            point[r["genus"]] = frozenset(tip_labels(r["newick"]))
            shard_of[r["genus"]] = path.stem
    checks = []

    # the point tree is its parts, so that comparing a replicate's parts with the point's is comparing the trees
    parts = {unit for g in genera & point.keys() for unit in point[g]}
    parts |= {unit for g, unit in singles.items() if g in genera and g not in point}
    differ = parts ^ grafted
    checks.append(_check("grafted.tre holds the tips of its parts", differ, len(differ), _some(differ)))

    bad = []
    present = {int(p.stem): p for p in (folder / "backbone").glob("*.tre")}
    if set(present) != set(seeds):
        bad.append(f"backbones of replicates {_some(str(r) for r in set(present) ^ set(seeds))}")
    for r in sorted(set(present) & set(seeds)):
        labels = read_tips(present[r])
        if len(labels) != len(genera) or set(labels) != genera:
            bad.append(f"replicate {r}: {_some(set(labels) ^ genera) or 'a genus twice'}")
    checks.append(_check("every replicate backbone holds the genera of the point backbone", bad,
                         f"{len(seeds)} replicates, {len(genera)} genera", "; ".join(bad[:SHOWN])))

    wanted = set(seeds)
    bad, n_bad, n_rows = [], 0, 0
    for path in shards:
        mine = {g for g, shard in shard_of.items() if shard == path.stem}
        seen: Counter = Counter()
        for row in rows(folder / "genus" / f"{path.stem}.tsv.gz", ("replicate", "genus", "newick")):
            n_rows += 1
            r, g = int(row["replicate"]), row["genus"]
            seen[r, g] += 1
            labels = tip_labels(row["newick"])
            if g not in mine or r not in wanted or len(labels) != len(point[g]) or set(labels) != point[g]:
                n_bad += 1
                if len(bad) < SHOWN:
                    lost = _some(set(labels) ^ point.get(g, frozenset()))
                    bad.append(f"replicate {r}, {g}: {lost or 'a tip twice, or not of this tree set'}")
        # every genus once in every replicate: as many keys as there should be, each seen once, and none foreign
        short = len(mine) * len(wanted) - sum(1 for (r, g) in seen if g in mine and r in wanted)
        twice = sum(1 for n in seen.values() if n > 1)
        if short or twice:
            n_bad += short + twice
            if len(bad) < SHOWN:
                bad.append(f"{path.stem}: {short} genus replicates missing, {twice} repeated")
    checks.append(_check("every replicate holds the tips of every genus subtree", n_bad,
                         f"{n_rows - n_bad} of {len(point) * len(wanted)}", "; ".join(bad)))
    return checks


def check_genera(path: Path) -> tuple[Counter, dict]:
    """The reasons of the build's genus report (``genera_report.py`` of #244), and whether it explains every genus."""
    kinds: Counter = Counter(r["reason"].split(":")[0] for r in rows(path, ("genus", "built", "reason")))
    if not kinds:
        raise Incomplete(f"{path}: no genera")
    lost = kinds["unaccounted"] + kinds[""]
    total = sum(kinds.values())
    return kinds, _check("genera accounted for", lost, f"{total - lost} of {total}")


def _table(header: tuple[str, ...], body) -> list[str]:
    cell = lambda v: str(v).replace("|", "\\|")
    return ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |",
            *("| " + " | ".join(cell(v) for v in row) + " |" for row in body), ""]


def markdown(units: list[dict], checks: list[dict], kinds: Counter | None, notes: list[str]) -> str:
    failed = [c for c in checks if c["result"] == "fail"]
    status = Counter(r["status"] for r in units)
    n = len(units)
    lines = ["# Quality report", "",
             f"{len(failed)} of {len(checks)} checks failed." if failed else f"All {len(checks)} checks passed.", "",
             *(line for note in notes for line in (note, "")), "## Checks", "",
             *_table(("Check", "Result", "Value", "Detail"),
                     ([c[k] for k in CHECK_COLUMNS] for c in checks)),
             "## Units", "",
             "Replicate trees hold the `grafted` units only; `placed` units are in `timegraft.tre` and are replayed on a "
             "replicate where one is needed.", "",
             *_table(("Status", "Units", "Share"), ((k, v, f"{v / n:.1%}") for k, v in status.most_common()))]
    reasons = Counter((r["status"], r["reason"]) for r in units if r["status"] not in ("grafted", "unaccounted"))
    if reasons:
        lines += ["### Why a unit is not in `grafted.tre`", "",
                  *_table(("Status", "Reason", "Units"), ((*k, v) for k, v in reasons.most_common()))]
    if kinds:
        lines += ["## Genera", "", *_table(("Outcome", "Genera"), kinds.most_common())]
    return "\n".join(lines).rstrip() + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Quality report of a finished run (#153).")
    parser.add_argument("records", type=Path, help="the record table the run read (plain or gzipped)")
    parser.add_argument("outdir", type=Path, help="the output folder of the run; only read")
    parser.add_argument("--out", type=Path, required=True, help="folder for the report, outside outdir")
    parser.add_argument("--genera-report", type=Path, help="genera.tsv of the build's genera_report.py (#152)")
    parser.add_argument("--backbone", type=Path,
                        help="the point backbone (default: backbone/backbone.tre in outdir, if the run built it)")
    parser.add_argument("--point-only", action="store_true", help="accept a run without a tree set")
    args = parser.parse_args(argv)
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    kinds, notes = None, []
    try:
        units, checks = account(args.records, args.outdir)
        if (args.outdir / "replicates").is_dir():
            checks += check_replicates(args.outdir, args.backbone or args.outdir / "backbone/backbone.tre")
        elif args.point_only:
            notes.append("This run has no tree set, so no replicate was checked.")
        else:
            raise Incomplete(f"{args.outdir / 'replicates'}: missing (use --point-only for a run without a tree set)")
        if args.genera_report:
            kinds, check = check_genera(args.genera_report)
            checks.append(check)
        else:
            notes.append("No genus report was given, so the genera were not checked.")
    except (Incomplete, ValueError) as err:
        print(f"ERROR: incomplete evidence: {err}", file=sys.stderr)
        return 2
    args.out.mkdir(parents=True, exist_ok=True)
    for name, columns, body in (("quality_report.tsv", CHECK_COLUMNS, checks),
                                ("quality_units.tsv.gz", UNIT_COLUMNS, units)):
        with RowWriter(args.out / name, columns) as writer:
            for row in body:
                writer.write(row)
    (args.out / "quality_report.md").write_text(markdown(units, checks, kinds, notes))
    for c in checks:
        print(f"{c['result']}\t{c['check']}\t{c['value']}" + (f"\t{c['detail']}" if c["detail"] else ""))
    return 1 if any(c["result"] == "fail" for c in checks) else 0


if __name__ == "__main__":
    sys.exit(main())
