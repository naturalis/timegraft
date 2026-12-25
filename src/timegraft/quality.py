"""The quality report of a finished run (#153): is every unit accounted for, does every replicate hold them?

    python -m timegraft.quality RECORDS OUTDIR --out FOLDER [--genera-report genera.tsv] [--backbone FILE]
        (--manifest manifest.json | --replicates R | --exploratory | --point-only)

Reads the output folder of a run and never writes to it, asks no web service and runs no workflow, so it can be run
on the outputs of a frozen build. Two trees of a run hold different tips, and the report keeps them apart:

- ``grafted.tre``: the backbone with the genus subtrees. The replicate trees hold these tips and no others;
- ``timegraft.tre``: the same tree after ``place_units`` added the units without a usable genus and those set aside.
  Those units are in no replicate; ``treeset.place_replicate`` replays them where a replicate needs them (#146).

Every unit of the records is therefore given one status:

- ``grafted``: a tip of ``grafted.tre`` (and so of ``timegraft.tre`` and of every replicate);
- ``placed``: a tip of ``timegraft.tre`` only, with the row of ``units_placed.tsv`` that put it there;
- ``not_placed``: ``units_placed.tsv`` says it matched nothing well enough, or that placement was off;
- ``not_in_backbone``: its genus is in ``genera/missing_from_backbone.tsv``, and indeed not in the backbone;
- ``rejected``: every one of its records is in ``units/rejected.tsv``, by its own identifier;
- ``unaccounted``: none of these, or the tables and the trees disagree about it. Any such unit fails the report.

The replicates are checked from their stored parts (replicate backbones and genus tables), not from assembled trees. The
files and rows checked are those that ``timegraft.replicates`` would assemble, read as it reads them, and every tree is
checked to be well-formed Newick. How many replicates there should be cannot be told from the parts, so it has to be
given: by the manifest of the build (#244), which also has the checksums of the records and seeds, or as a number.
``--exploratory`` takes the number the run has, and the report then says that it validates no release.

Which genera were built, and why others were not, is the genus report of the build (#152, #244): its table is read
with ``--genera-report``, not worked out again here.

Writes ``quality_report.md``, ``quality_report.tsv`` (one row per check) and ``quality_units.tsv.gz`` (one row per
unit). Exits 0 if every check passes, 1 if one fails, 2 if the evidence is missing or malformed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Iterator

from timegraft.replicates import RowWriter
from timegraft.replicates import label as replicate_label

CHECK_COLUMNS = ("check", "result", "value", "detail")
UNIT_COLUMNS = ("unit_id", "genus", "status", "reason")
IN_TREE = ("placed", "genus_stem")             # statuses of units_placed.tsv that put a unit in timegraft.tre
NOT_PLACED = ("unplaced", "not_attempted")
SHOWN = 5                                      # examples named in a check's detail

_QUOTED = r"'(?:[^']|'')*'"
_LABEL = rf"(?:{_QUOTED}|[^\s'(),:;\[\]]+)\s*"
_LENGTH = r":\s*[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?\s*"
# A Newick string is a series of these: the brackets that open before a tip, the tip, the brackets that close after it
# (each with a label and a length, or without), and what separates it from the next tip. There is one way to match any
# string, so that a malformed one of a million tips fails as fast as a good one passes.
_TIP = re.compile(rf"((?:\(\s*)*)({_LABEL})({_LENGTH})?((?:\)\s*(?:{_LABEL})?(?:{_LENGTH})?)*)([,;])\s*")
_COMMENT = re.compile(rf"({_QUOTED})|\[[^\[\]]*\]")
_QUOTES = re.compile(_QUOTED)


class Incomplete(Exception):
    """A file the report needs is missing, lacks a column, or is malformed."""


def tip_labels(newick: str, dated: bool = False) -> list[str]:
    """The tip labels of a Newick string, in order. ``ValueError`` if it is not one whole, well-formed tree; with
    ``dated`` also if an edge below the root has no length. Reads tip by tip and builds no tree, as a release has over a
    million tips in each of its point trees and as many again in every few replicates."""
    text = newick.strip()
    if "[" in text:
        text = _COMMENT.sub(lambda m: m[1] or "", text)
    text = text.strip()
    labels, depth, at, end = [], 0, 0, ""
    while end != ";" and (m := _TIP.match(text, at)):
        at = m.end()
        opened, label, length, closing, end = m.groups()
        label = label.rstrip()
        depth += opened.count("(")
        if dated and depth and length is None:
            raise ValueError(f"tip {label} has no branch length")
        if closing:
            if "'" in closing:
                closing = _QUOTES.sub("x", closing)
            closed = closing.count(")")
            # all but the root have a length: the last bracket of the tree closes the root
            if dated and closing.count(":") < closed - (depth == closed):
                raise ValueError(f"a node above {label} has no branch length")
            depth -= closed
        if depth < 0 or (depth == 0) != (end == ";"):
            raise ValueError(f"unbalanced brackets at {label}")
        labels.append(label[1:-1].replace("''", "'") if label[0] == "'" else label)
    if end != ";" or at != len(text):
        raise ValueError(f"not a Newick tree at character {at + 1}: {text[at:at + 30]!r}")
    return labels


def rows(path: Path, columns: tuple[str, ...], quoting: int = csv.QUOTE_MINIMAL) -> Iterator[dict]:
    """The rows of a table (plain or gzipped), which must exist with ``columns`` and whole rows."""
    if not path.is_file():
        raise Incomplete(f"{path}: missing")
    csv.field_size_limit(sys.maxsize)
    try:
        with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t", quoting=quoting)
            lacking = [c for c in columns if c not in (reader.fieldnames or ())]
            if lacking:
                raise Incomplete(f"{path}: lacks column(s) {', '.join(lacking)}")
            for row in reader:
                if None in row or None in row.values():
                    raise Incomplete(f"{path}, line {reader.line_num}: wrong number of fields (truncated?)")
                yield row
    except (EOFError, OSError) as err:  # a gzip file cut short
        raise Incomplete(f"{path}: {err}") from err


def read_tips(path: Path, dated: bool = False) -> list[str]:
    if not path.is_file():
        raise Incomplete(f"{path}: missing")
    try:
        return tip_labels(path.read_text(), dated)
    except ValueError as err:
        raise Incomplete(f"{path}: {err}") from err


def _some(names) -> str:
    names = sorted(names)
    return ", ".join(names[:SHOWN]) + (f" and {len(names) - SHOWN} more" if len(names) > SHOWN else "")


def _duplicates(labels: list[str]) -> list[str]:
    return [label for label, n in Counter(labels).items() if n > 1]


def _check(name: str, bad, value, detail: str = "") -> dict:
    return {"check": name, "result": "fail" if bad else "pass", "value": value, "detail": detail}


def account(records: Path, out: Path, backbone: Path | None) -> tuple[list[dict], list[dict]]:
    """The status of every unit of ``records``, and the checks on them (see the module docstring). ``backbone`` is None
    if it is not at hand, and then nothing shows whether a genus said to be missing from it is."""
    n_records: Counter = Counter()
    for row in rows(records, ("record_id", "unit_id")):
        n_records[row["unit_id"]] += 1
    if not n_records:
        raise Incomplete(f"{records}: no records")
    genus = {r["unit_id"]: r["genus"] for r in rows(out / "units/representatives.tsv", ("unit_id", "genus"))}
    unassigned = {r["unit_id"] for r in rows(out / "units/unassigned.tsv", ("unit_id",))}
    absent = {r["genus"] for r in rows(out / "genera/missing_from_backbone.tsv", ("genus",))}
    present = absent.intersection(read_tips(backbone)) if backbone else set()
    rejected: dict[str, dict[str, str]] = {}   # unit -> record -> reason
    twice = set()
    for r in rows(out / "units/rejected.tsv", ("record_id", "unit_id", "reason")):
        found = rejected.setdefault(r["unit_id"], {})
        if r["record_id"] in found:
            twice.add(r["record_id"])
        found[r["record_id"]] = r["reason"]
    # a second pass, for the records of the units that lost any: a count of them says nothing of which they are
    foreign = {(unit, record) for unit, found in rejected.items() for record in found}
    kept = set()                               # units with a record that was not rejected, or not with a reason
    for r in rows(records, ("record_id", "unit_id")):
        if r["unit_id"] in rejected:
            foreign.discard((r["unit_id"], r["record_id"]))
            if not rejected[r["unit_id"]].get(r["record_id"]):
                kept.add(r["unit_id"])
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
        elif genus.get(unit) in present:
            found = ("unaccounted", "in no tree, and its genus is in the backbone")
        elif genus.get(unit) in absent:
            found = ("not_in_backbone", "genus not in the backbone")
        elif unit in rejected and unit not in kept and unit not in genus and unit not in unassigned:
            found = ("rejected", "; ".join(sorted(set(rejected[unit].values()))))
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
        _check("every rejection is of a record that was read, once", foreign or twice, len(foreign) + len(twice),
               _some({record for _, record in foreign} | twice)),
        _check("no genus of missing_from_backbone.tsv is in the backbone", present, len(present), _some(present)),
    ]
    if backbone is None:
        checks[-1].update(result="not verified", value="", detail="the backbone was not given (--backbone)")
    return table, checks


def read_manifest(path: Path) -> tuple[int, str, str]:
    """The number of replicates a build was configured for, and the checksums of its ``replicates/seeds.tsv`` and of
    the record table it read."""
    try:
        found = json.loads(path.read_text())
        n = found["configuration"]["effective"]["replicates"]["n"]
        seeds, records = found["configuration"]["seeds"]["seeds_tsv_sha256"], found["inputs"]["records"]["sha256"]
    except (OSError, ValueError, KeyError, TypeError) as err:
        raise Incomplete(f"{path}: no replicates, seeds and records in it ({err!r})") from err
    if not isinstance(n, int) or n < 1 or not seeds or not records:
        raise Incomplete(f"{path}: {n!r} replicates, seeds {seeds!r}, records {records!r}")
    return n, seeds, records


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def _wrong(row: dict, tips: frozenset[str]) -> str:
    """What keeps a row of a genus table from giving a subtree with ``tips``; empty if nothing does."""
    try:
        crown = float(row["crown_age"])
        labels = tip_labels(row["newick"], dated=True)
    except ValueError as err:
        return str(err)
    if not (math.isfinite(crown) and crown >= 0):
        return f"crown age {row['crown_age']}"
    if len(labels) != len(tips) or set(labels) != tips:
        return _some(set(labels) ^ tips) or "a tip twice"
    return ""


def check_replicates(out: Path, backbone: Path, expected: int | None, seeds_sha256: str | None = None) -> list[dict]:
    """Whether every replicate, assembled from its parts, would hold exactly the tips of ``grafted.tre``, and whether
    replicates 1 to ``expected`` are there (None: as many as the run says it has, which verifies nothing)."""
    folder = out / "replicates"
    seeds = [r["replicate"] for r in rows(folder / "seeds.tsv", ("replicate", "seed"))]
    n = len(seeds) if expected is None else expected
    if not n:
        raise Incomplete(f"{folder / 'seeds.tsv'}: no replicates")
    names = [str(r) for r in range(1, n + 1)]   # as assemble() compares them, so 01 is not 1
    bad = [f"replicates {_some(set(seeds) ^ set(names)) or 'twice'} in seeds.tsv"] if sorted(seeds) != sorted(names) \
        else []
    if seeds_sha256 and _sha256(folder / "seeds.tsv") != seeds_sha256:
        bad.append("seeds.tsv is not the one of the manifest")
    checks = [_check("the tree set has the replicates it should have", bad, f"{len(seeds)} of {n}", "; ".join(bad))]
    if expected is None and not bad:
        checks[0].update(result="not verified", detail="the expected number was not given")
    grafted = set(read_tips(out / "grafted.tre"))
    point_genera = read_tips(backbone, dated=True)
    genera = set(point_genera)
    if len(genera) != len(point_genera):
        raise Incomplete(f"{backbone}: a genus twice")
    singles: dict[str, str] = {}
    for r in rows(out / "genera/singles.tsv", ("genus", "unit_id")):
        if r["genus"] in singles:
            raise Incomplete(f"{out / 'genera/singles.tsv'}: {r['genus']} twice")
        singles[r["genus"]] = r["unit_id"]
    shards = sorted((out / "subtrees").glob("shard_*.tsv"))
    if not shards:
        raise Incomplete(f"{out / 'subtrees'}: no shard tables")
    shard_of, point = {}, {}
    parts: Counter = Counter()                 # how often a tree assembled from the point parts holds each unit
    for path in shards:
        for r in rows(path, ("genus", "newick")):
            if r["genus"] in point:
                raise Incomplete(f"{path}: {r['genus']} is in two shards")
            try:
                labels = tip_labels(r["newick"], dated=True)
            except ValueError as err:
                raise Incomplete(f"{path}: {r['genus']}: {err}") from err
            point[r["genus"]] = frozenset(labels)
            shard_of[r["genus"]] = path.stem
            if r["genus"] in genera:           # as graft() does: no other genus, and a subtree before a single
                parts.update(labels)
    parts.update(unit for g, unit in singles.items() if g in genera and g not in point)

    # the point tree is its parts, so that comparing a replicate's parts with the point's is comparing the trees
    differ = (parts.keys() ^ grafted) | {unit for unit, count in parts.items() if count > 1}
    checks.append(_check("grafted.tre holds the tips of its parts, each in one part", differ, len(differ),
                         _some(differ)))

    # the files that the assembler would read, which are all that match, and not only those that should be there
    bad = []
    present = {p.name for p in (folder / "backbone").glob("*.tre")}
    wanted = {f"{replicate_label(r, n)}.tre": r for r in range(1, n + 1)}
    tables = {p.name for p in (folder / "genus").glob("shard_*.tsv.gz")}
    for kind, there, should in (("backbones", present, set(wanted)),
                                ("genus tables", tables, {f"{path.stem}.tsv.gz" for path in shards})):
        for what, odd in (("missing", should - there), ("not of this tree set", there - should)):
            if odd:
                bad.append(f"{kind} {what}: {_some(odd)}")
    checks.append(_check("the files of the tree set are those of its replicates and shards", bad,
                         f"{len(present)} backbones, {len(tables)} genus tables", "; ".join(bad)))

    bad, n_bad = [], len(set(wanted) - present)
    for name in sorted(present & set(wanted)):
        try:
            labels = read_tips(folder / "backbone" / name, dated=True)
            wrong = "" if len(labels) == len(genera) and set(labels) == genera else (
                _some(set(labels) ^ genera) or "a genus twice")
        except Incomplete as err:
            wrong = str(err)
        if wrong:
            n_bad += 1
            bad.append(f"replicate {wanted[name]}: {wrong}")
    checks.append(_check("every replicate backbone holds the genera of the point backbone", n_bad,
                         f"{n - n_bad} of {n} replicates, {len(genera)} genera", "; ".join(bad[:SHOWN])))

    # every genus once in every replicate, with the tips of the point tree, and no other row
    known = set(names)
    good = missing = repeated = invalid = 0
    bad = []
    for path in shards:
        mine = {g for g, shard in shard_of.items() if shard == path.stem}
        seen: Counter = Counter()
        valid = set()
        for row in rows(folder / "genus" / f"{path.stem}.tsv.gz", ("replicate", "genus", "newick", "crown_age"),
                        csv.QUOTE_NONE):
            key = row["replicate"], row["genus"]
            seen[key] += 1
            wrong = "not of this tree set" if key[0] not in known or key[1] not in mine else _wrong(row, point[key[1]])
            if wrong:
                invalid += 1
                if len(bad) < SHOWN:
                    bad.append(f"replicate {key[0]}, {key[1]}: {wrong}")
            else:
                valid.add(key)
        good += sum(1 for key in valid if seen[key] == 1)
        repeated += sum(1 for count in seen.values() if count > 1)
        missing += len(mine) * n - sum(1 for r, g in seen if g in mine and r in known)
    counts = f"{missing} missing, {repeated} repeated, {invalid} rows invalid"
    failed = missing or repeated or invalid
    checks.append(_check("every replicate holds the tips of every genus subtree", failed,
                         f"{good} of {len(point) * n}", "; ".join([counts, *bad]) if failed else ""))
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
    open_ = [c for c in checks if c["result"] == "not verified"]
    passed = (f"{len(checks) - len(open_)} checks passed and {len(open_)} could not be verified." if open_ else
              f"All {len(checks)} checks passed.")
    lines = ["# Quality report", "", f"{len(failed)} of {len(checks)} checks failed." if failed else passed, "",
             *(line for note in notes for line in (note, "")), "## Checks", "",
             *_table(("Check", "Result", "Value", "Detail"),
                     ([c[k] for k in CHECK_COLUMNS] for c in checks)),
             "## Units", "",
             "Replicate trees hold the `grafted` units only; `placed` units are in `timegraft.tre` and are replayed on "
             "a replicate where one is needed.", "",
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
    size = parser.add_mutually_exclusive_group(required=True)
    size.add_argument("--manifest", type=Path,
                      help="manifest.json of the build: its number of replicates, seeds and records")
    size.add_argument("--replicates", type=int, metavar="R", help="the number of replicates the run should have")
    size.add_argument("--exploratory", action="store_true",
                      help="take the number of replicates the run has; validates no release")
    size.add_argument("--point-only", action="store_true", help="a run without a tree set; validates no release")
    args = parser.parse_args(argv)
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    if args.replicates is not None and args.replicates < 1:
        parser.error("--replicates must be at least 1")
    kinds, notes = None, []
    backbone = args.backbone or args.outdir / "backbone/backbone.tre"
    try:
        expected, seeds, checksum = read_manifest(args.manifest) if args.manifest else (args.replicates, None, None)
        units, checks = account(args.records, args.outdir, backbone if args.backbone or backbone.exists() else None)
        if checksum:
            other = _sha256(args.records) != checksum
            checks.insert(0, _check("the records are those of the manifest", other, "",
                                    f"{args.records} has another checksum" if other else ""))
        tree_set = args.outdir / "replicates"
        if args.point_only:
            if tree_set.exists():
                raise Incomplete(f"{tree_set}: this run has a tree set, so --point-only does not fit it")
            notes.append("**Not a release validation.** This run has no tree set, so no replicate was checked.")
        elif not tree_set.is_dir():
            raise Incomplete(f"{tree_set}: missing (use --point-only for a run without a tree set)")
        else:
            checks += check_replicates(args.outdir, backbone, expected, seeds)
            if args.exploratory:
                notes.append("**Exploratory, not a release validation.** How many replicates the run should have was "
                             "not given, so replicates that are missing altogether would not be noticed.")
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
