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

The point ages must lie at the centre of the replicates', by the measure of Gate 1's metric 2c (iii).

Per class of the records the report gives where the backbone ages and genus crowns come from, and the flag rates of
Gate 2's metric G2.4 (``data/gates/gate-1/GATE.md``). ``--baseline`` names the ``quality_classes.tsv`` of the Iberian
reference run, which G2.4 compares with; without it the rates are reported and no class is judged. A flagged class is
not an error: G2.4 asks for its cause to be recorded.

Which genera were built, and why others were not, is the genus report of the build (#152, #244): its table is read
with ``--genera-report``, not worked out again here.

Writes ``quality_report.md``, ``quality_report.tsv`` (one row per check), ``quality_classes.tsv`` (one row per class)
and ``quality_units.tsv.gz`` (one row per unit). Exits 0 if every check passes, 1 if one fails, 2 if the
evidence is missing or malformed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import math
import re
import statistics
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Iterator

from timegraft.replicates import RowWriter
from timegraft.replicates import label as replicate_label

CHECK_COLUMNS = ("check", "result", "value", "detail")
UNIT_COLUMNS = ("unit_id", "genus", "status", "reason")
log = logging.getLogger(__name__)

IN_TREE = ("placed", "genus_stem")             # statuses of units_placed.tsv that put a unit in timegraft.tre
NOT_PLACED = ("unplaced", "not_attempted")
CENTRE = (0.95, 1.05)                          # Gate 1, metric 2c (iii)
TOLERANCE = 1e-4                               # of the height, between the depths of tips: as read_backbone allows
MIN_UNITS = 1000                               # G2.4: smaller classes are reported and not flagged
FACTOR = 2                                     # G2.4: flagged above this many times the baseline
OTHER_NODE = ("wider", "narrower", "overlap", "mismatch")  # TimeTree dated another node than the one asked about
FLAGS = ("genera_flagged", "units_set_aside", "crowns_demoted", "timetree_flagged")
NODE_AGES = ("timetree", "reference_tree", "higher_taxa", "configured", "interpolated")
CROWNS = ("timetree", "midpoint", "barcode_cap", "other")
# the rates that decide, per 1,000 units of the class, and those over its units with a genus, which do not
RATES = (("_rate", "units", "flagged"), ("_rate_with_genus", "units_with_genus", "flagged_with_genus"))
CLASS_COLUMNS = ("class", "units", "units_with_genus", "units_genus_conflict", "genera", *FLAGS,
                 *(f + suffix for suffix, *_ in RATES for f in FLAGS),
                 "nodes", *(f"nodes_{k}" for k in NODE_AGES), "crowns", *(f"crowns_{k}" for k in CROWNS),
                 *(column for suffix, _, flagged in RATES for column in (f"baseline{suffix}", flagged)))
NO_CLASS, SPANNING, ALL = "(no class)", "(above class)", "(all)"
SHOWN = 5                                      # examples named in a check's detail

_TOKEN = re.compile(r"'(?:[^']|'')*'|[(),:;]|[^\s'(),:;]+")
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


def clades(newick: str, group: dict[str, str] | None = None) -> list[tuple[int, int, float, str]]:
    """The internal nodes of a tree in preorder: (key, number of tips, age, group).

    The key is the same for the same set of tips in any tree (128-bit digests of the labels, combined by XOR), so
    clades of two trees are compared without holding their sets of tips. The age is the height above the tips,
    which must all be equally far from the root (``ValueError``): a branch cut short would show in no other age. The
    group is that of every tip below the node (``group`` of its label), or ``SPANNING`` if they differ.
    """
    keys, sizes, groups, parent, length, is_tip = [], [], [], [], [], []
    stack: list[int] = []
    current, expect_length = None, False

    def new(key: int, size: int, name: str | None) -> int:
        keys.append(key), sizes.append(size), groups.append(name)
        parent.append(stack[-1] if stack else -1), length.append(None), is_tip.append(size == 1)
        return len(keys) - 1

    for token in _TOKEN.findall(_COMMENT.sub(lambda m: m[1] or "", newick) if "[" in newick else newick):
        if token == "(":
            stack.append(new(0, 0, None))
            current = None
        elif token == ",":
            current = None
        elif token == ")":
            current = stack.pop()
        elif token == ":":
            expect_length = True
        elif token == ";":
            break
        elif expect_length:
            length[current], expect_length = float(token), False
        elif current is None:
            label = token[1:-1].replace("''", "'") if token[0] == "'" else token
            digest = int.from_bytes(hashlib.blake2b(label.encode(), digest_size=16).digest(), "big")
            current = new(digest, 1, (group or {}).get(label, NO_CLASS))
        # else the label of an internal node, which is not needed
    if stack:
        raise ValueError("unbalanced brackets in a tree")
    depth = []
    for i, up in enumerate(parent):
        if up >= 0 and (length[i] is None or not math.isfinite(length[i]) or length[i] < 0):
            raise ValueError(f"branch length {length[i]!r} in a tree")
        depth.append(depth[up] + length[i] if up >= 0 else 0.0)
    for i in range(len(keys) - 1, 0, -1):   # children come after their parent, so each is complete here
        up = parent[i]
        keys[up] ^= keys[i]
        sizes[up] += sizes[i]
        groups[up] = groups[i] if groups[up] in (None, groups[i]) else SPANNING
    top = max(d for d, tip in zip(depth, is_tip) if tip)
    low = min(d for d, tip in zip(depth, is_tip) if tip)
    if top - low > TOLERANCE * max(1.0, top):
        raise ValueError(f"tips at different distances from the root of a dated tree, {low:.4f} to {top:.4f}")
    return [(keys[i], sizes[i], top - depth[i], groups[i]) for i in range(len(keys)) if not is_tip[i]]


def _some(names) -> str:
    names = sorted(names)
    return ", ".join(names[:SHOWN]) + (f" and {len(names) - SHOWN} more" if len(names) > SHOWN else "")


def _duplicates(labels: list[str]) -> list[str]:
    return [label for label, n in Counter(labels).items() if n > 1]


def _check(name: str, bad, value, detail: str = "") -> dict:
    return {"check": name, "result": "fail" if bad else "pass", "value": value, "detail": detail}


def account(records: Path, out: Path, backbone: Path) -> tuple[list[dict], list[dict]]:
    """The status of every unit of ``records``, and the checks on them (see the module docstring)."""
    n_records: Counter = Counter()
    for row in rows(records, ("record_id", "unit_id")):
        n_records[row["unit_id"]] += 1
    if not n_records:
        raise Incomplete(f"{records}: no records")
    genus = {r["unit_id"]: r["genus"] for r in rows(out / "units/representatives.tsv", ("unit_id", "genus"))}
    unassigned = {r["unit_id"] for r in rows(out / "units/unassigned.tsv", ("unit_id",))}
    absent = {r["genus"] for r in rows(out / "genera/missing_from_backbone.tsv", ("genus",))}
    present = absent.intersection(read_tips(backbone))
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
    return table, checks


def records_sha256(manifest: dict) -> str:
    """The checksum of the record table that a build read, by its manifest; empty if it is not there. A manifest pins
    the table itself or, since build 1 of the BOLD tree set, a ``records.json`` with that table, the records left out
    and the counts."""
    pinned = (manifest.get("inputs") or {}).get("records") or {}
    pinned = pinned["records"] or {} if "records" in pinned else pinned
    return pinned.get("sha256") or ""


def read_manifest(path: Path, out: Path | None = None) -> tuple[int, str, str]:
    """The number of replicates a build was configured for, and the checksums of its ``replicates/seeds.tsv`` and of
    the record table it read. ``out`` is the output folder that the manifest is taken for. The seeds are the same in
    every run with that seed and number of replicates, so if the build left its manifest there, as the launcher of the
    BOLD build does, it has to be this one; without ``out`` that is for the caller to see to."""
    own = out / "manifest.json" if out else None
    if own and not own.is_file():
        log.warning("%s has no manifest.json of its own: that %s is of this run shows only in its seeds and in what else "
                    "is compared", out, path)
    elif own and path.is_file() and _sha256(own) != _sha256(path):
        raise Incomplete(f"{path} is not the manifest of {out}, which has its own: this is another run")
    try:
        found = json.loads(path.read_text())
        n = found["configuration"]["effective"]["replicates"]["n"]
        seeds, records = found["configuration"]["seeds"]["seeds_tsv_sha256"], records_sha256(found)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as err:
        raise Incomplete(f"{path}: no replicates, seeds and records in it ({err!r})") from err
    if not isinstance(n, int) or n < 1 or not seeds or not records:
        raise Incomplete(f"{path}: {n!r} replicates, seeds {seeds!r}, records {records!r}")
    return n, seeds, records


def is_own_manifest(path: Path, out: Path) -> bool:
    """Whether ``path`` is the ``manifest.json`` that the build left in ``out``. Without one there, nothing shows that a
    manifest is of the run: the seeds, which ``read_manifest`` leaves to compare, are shared by other runs."""
    own = out / "manifest.json"
    return own.is_file() and _sha256(own) == _sha256(path)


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


def check_replicates(out: Path, backbone: Path, expected: int | None, seeds_sha256: str | None = None
                     ) -> tuple[list[dict], list[float]]:
    """Whether every replicate, assembled from its parts, would hold exactly the tips of ``grafted.tre``, and whether
    replicates 1 to ``expected`` are there (None: as many as the run says it has, which verifies nothing).
    Whether the point backbone's ages lie at the centre of the replicates' is checked too. Also returned, for the
    report only: per genus subtree, the median crown age of the replicates over the point crown age."""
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
    shard_of, point, point_crown = {}, {}, {}
    parts: Counter = Counter()                 # how often a tree assembled from the point parts holds each unit
    for path in shards:
        for r in rows(path, ("genus", "newick", "crown_age")):
            if r["genus"] in point:
                raise Incomplete(f"{path}: {r['genus']} is in two shards")
            try:
                labels = tip_labels(r["newick"], dated=True)
                point_crown[r["genus"]] = float(r["crown_age"])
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

    nodes = {key: age for key, _, age, _ in clades(backbone.read_text())}
    ratios: dict[int, list[float]] = {key: [] for key in nodes}
    lost_clades = 0
    bad, n_bad = [], len(set(wanted) - present)
    for name in sorted(present & set(wanted)):
        try:
            labels = read_tips(folder / "backbone" / name, dated=True)
            wrong = "" if len(labels) == len(genera) and set(labels) == genera else (
                _some(set(labels) ^ genera) or "a genus twice")
            ages = {key: age for key, _, age, _ in clades((folder / "backbone" / name).read_text())}
            for key, age in nodes.items():
                if key not in ages:
                    lost_clades += 1
                elif age > 0:
                    ratios[key].append(ages[key] / age)
        except (Incomplete, ValueError) as err:
            wrong = str(err)
        if wrong:
            n_bad += 1
            bad.append(f"replicate {wanted[name]}: {wrong}")
    checks.append(_check("every replicate backbone holds the genera of the point backbone", n_bad,
                         f"{n - n_bad} of {n} replicates, {len(genera)} genera", "; ".join(bad[:SHOWN])))

    checks.append(_check("every replicate backbone holds the clades of the point backbone", lost_clades,
                         f"{len(nodes)} nodes, {lost_clades} times missing"))
    medians = [statistics.median(v) for v in ratios.values() if v]
    centre = statistics.median(medians) if medians else math.nan
    checks.append(_check("point backbone ages at the centre of the replicates (Gate 1, 2c iii)",
                         not CENTRE[0] <= centre <= CENTRE[1], f"{centre:.4f}",
                         f"median over nodes of the median replicate age over the point age; pass {CENTRE[0]} to "
                         f"{CENTRE[1]}"))

    # every genus once in every replicate, with the tips of the point tree, and no other row
    known = set(names)
    good = missing = repeated = invalid = 0
    bad, crown_ratios = [], []
    for path in shards:
        mine = {g for g, shard in shard_of.items() if shard == path.stem}
        seen: Counter = Counter()
        valid = set()
        crowns: dict[str, list[float]] = {}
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
                crowns.setdefault(key[1], []).append(float(row["crown_age"]))
        crown_ratios += [statistics.median(v) / point_crown[g] for g, v in crowns.items() if point_crown[g] > 0]
        good += sum(1 for key in valid if seen[key] == 1)
        repeated += sum(1 for count in seen.values() if count > 1)
        missing += len(mine) * n - sum(1 for r, g in seen if g in mine and r in known)
    counts = f"{missing} missing, {repeated} repeated, {invalid} rows invalid"
    failed = missing or repeated or invalid
    checks.append(_check("every replicate holds the tips of every genus subtree", failed,
                         f"{good} of {len(point) * n}", "; ".join([counts, *bad]) if failed else ""))
    return checks, crown_ratios


def _node_age(source: str) -> str:
    """Where a backbone node's age comes from, by the ``source`` of ``node_ages.tsv``."""
    if source.startswith("timetree_tree"):     # also timetree_tree_fit and timetree_tree_fit_outlier
        return "reference_tree"
    if source == "configured":                 # the root, where no calibration dates it
        return "configured"
    if source.startswith("timetree_higher_taxa"):
        return "higher_taxa"
    if source.startswith("timetree"):
        return "timetree"
    if source.startswith(("interpolated", "dropped")):
        return "interpolated"
    raise Incomplete(f"unknown source {source!r} in node_ages.tsv")


def _crown(source: str) -> str:
    if source == "timetree":
        return "timetree"
    if source == "midpoint_barcode_max":
        return "barcode_cap"
    return "midpoint" if source.startswith("midpoint") else "other"


def by_class(records: Path, out: Path, units: list[dict], backbone: Path | None) -> list[dict]:
    """The counts and rates of every class, with a row for nodes that span classes and one for the whole run.

    A unit's class is the one most of its records name, a genus's that of ``genera/taxonomy.tsv``, and a backbone
    node's that of all genera below it. What G2.4 counts: genera with ``concordance_flag`` ``flag`` or re-anchored;
    units with a genus that a screen set aside; TimeTree crowns demoted to an upper bound (``implausible``); and
    TimeTree answers that date another node than intended, were not used as they are, or are outliers of the fit,
    with crowns not used because they are too young. The rates are per 1,000 units of the class, as G2.4 has it.
    Next to them are the rates per 1,000 of its units with a genus, the only ones that can be flagged, and the number
    of units set aside because their records name conflicting genera, which no screen did and G2.4 does not count.
    ``backbone`` is None for a run that was given its backbone, which has no table of nodes.
    """
    counts: dict[str, Counter] = {}
    add = lambda name, column: counts.setdefault(name or NO_CLASS, Counter()).update((column,))

    named: dict[str, str] = {}                 # the class of a unit whose records agree, as nearly all do
    mixed: dict[str, Counter] = {}
    for r in rows(records, ("unit_id", "class")):
        if r["class"] and named.setdefault(r["unit_id"], sys.intern(r["class"])) != r["class"]:
            mixed[r["unit_id"]] = Counter()
    if mixed:                                  # few, so counted in a second pass rather than all in the first
        for r in rows(records, ("unit_id", "class")):
            if r["class"] and r["unit_id"] in mixed:
                mixed[r["unit_id"]][r["class"]] += 1
        named.update((u, min(c, key=lambda k: (-c[k], k))) for u, c in mixed.items())
    for u in units:
        name = named.get(u["unit_id"], "")
        add(name, "units")
        if u["genus"]:
            add(name, "units_with_genus")
            if ": screen_" in u["reason"]:
                add(name, "units_set_aside")
        elif u["reason"].endswith(": genus_conflict"):
            add(name, "units_genus_conflict")

    class_of = {r["genus"]: r["class"] for r in rows(out / "genera/taxonomy.tsv", ("genus", "class"))}
    for r in rows(out / "provenance.tsv", ("genus", "crown_source", "crown_plausibility")):
        name = class_of.get(r["genus"], "")
        add(name, "genera")
        if r["crown_source"] not in ("", "single_unit"):   # the screen left one unit of the genus: no crown (#210)
            add(name, "crowns")
            add(name, f"crowns_{_crown(r['crown_source'])}")
        if r["crown_plausibility"] == "implausible":
            add(name, "crowns_demoted")
        elif r["crown_plausibility"] == "implausible_young":
            add(name, "timetree_flagged")
    if backbone is not None:
        for r in rows(out / "backbone/genera.tsv", ("genus", "concordance_flag", "placement_action")):
            if r["concordance_flag"] == "flag" or r["placement_action"] == "reanchored":
                add(class_of.get(r["genus"], ""), "genera_flagged")
        # the table lists the internal nodes in preorder and names none in the tree: matched by position, and checked
        nodes = clades(backbone.read_text(), {g: c or NO_CLASS for g, c in class_of.items()})
        table = list(rows(out / "backbone/node_ages.tsv", ("n_genera", "age", "source", "timetree_node_check",
                                                           "calibration_outlier")))
        if len(table) != len(nodes) or any(int(r["n_genera"]) != n or abs(float(r["age"]) - age) > 0.01
                                           for r, (_, n, age, _) in zip(table, nodes)):
            raise Incomplete(f"{out / 'backbone/node_ages.tsv'}: not the nodes of {backbone}")
        for r, (_, _, _, name) in zip(table, nodes):
            add(name, "nodes")
            add(name, f"nodes_{_node_age(r['source'])}")
            if (r["timetree_node_check"] in OTHER_NODE or r["calibration_outlier"] == "yes"
                    or r.get("timetree_check_use")):
                add(name, "timetree_flagged")

    counts[ALL] = sum(counts.values(), Counter())
    table = []
    for name in sorted(counts, key=lambda k: (k == ALL, k == SPANNING, k == NO_CLASS, k)):
        c = counts[name]
        row = dict.fromkeys(CLASS_COLUMNS, "") | {"class": name}
        row.update((k, c[k]) for k in CLASS_COLUMNS[1:] if "_rate" not in k and not k.startswith("flagged"))
        row.update((f + suffix, 1000 * c[f] / c[size]) for suffix, size, _ in RATES for f in FLAGS if c[size])
        table.append(row)
    return table


def _rates(row: dict, size: str) -> dict[str, Fraction]:
    """The rates of a class as exact numbers, from its counts: a rate that was rounded to be written is no measure of
    whether another is more than twice as high."""
    return {f: Fraction(row[f], row[size]) for f in FLAGS}


def judge(classes: list[dict], baseline: dict[str, dict] | None) -> None:
    """Flag classes by G2.4: a class of at least ``MIN_UNITS`` units is flagged for each rate above ``FACTOR`` times
    its rate in the reference run or, for a class that run lacks, times the median of the rate over all classes of this
    build of that size. ``flagged`` is the rule as written, over the units of the class. ``flagged_with_genus`` is the
    same rule over units with a genus, for the reader only: where most units of a class have none, as in BOLD, the
    first rates are low whatever happened to the others."""
    real = [r for r in classes if r["class"] not in (NO_CLASS, SPANNING, ALL)]
    for suffix, size, flagged in RATES:
        large = [_rates(r, size) for r in real if r[size] >= MIN_UNITS]
        for row in real:
            if row[size] < MIN_UNITS:
                row[flagged] = "not judged: small"
            elif baseline is None:
                row[flagged] = "not judged: no baseline"
            else:
                own = baseline.get(row["class"])
                own = _rates(own, size) if own and own[size] else None
                row[f"baseline{suffix}"] = "reference run" if own else "median of classes"
                limits = own or {f: statistics.median(rates[f] for rates in large) for f in FLAGS}
                row[flagged] = ";".join(f for f, rate in _rates(row, size).items() if rate > FACTOR * limits[f]) or "no"


def read_baseline(path: Path) -> dict[str, dict]:
    """The counts of the classes of a reference run, those it has units of."""
    table = {}
    columns = (*(size for _, size, _ in RATES), *FLAGS)
    for r in rows(path, ("class", *columns)):
        if r["class"] in table:
            raise Incomplete(f"{path}: {r['class']} twice")
        table[r["class"]] = {k: int(r[k]) for k in columns}
        if min(table[r["class"]].values()) < 0:
            raise Incomplete(f"{path}: a count of {r['class']} is below 0")
    table = {name: counts for name, counts in table.items() if counts["units"]}
    if not table:
        raise Incomplete(f"{path}: no classes")
    return table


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


def _share(row: dict, prefix: str, kinds: tuple[str, ...]) -> list[str]:
    n = row[prefix]
    return [str(n), *(f"{row[f'{prefix}_{k}'] / n:.0%}" if n else "" for k in kinds)]


def class_tables(classes: list[dict]) -> list[str]:
    words = lambda names: tuple(n.replace("_", " ") for n in names)
    rate = lambda v: f"{v:.2f}" if v != "" else ""
    return ["## Where the ages come from", "",
            f"Backbone nodes by the class of all genera below them; `{SPANNING}` are nodes that span classes.", "",
            *_table(("Class", "Nodes", *words(NODE_AGES)),
                    ((r["class"], *_share(r, "nodes", NODE_AGES)) for r in classes if r["nodes"])),
            "Genus crowns, for genera with at least two units.", "",
            *_table(("Class", "Crowns", *words(CROWNS)),
                    ((r["class"], *_share(r, "crowns", CROWNS)) for r in classes if r["crowns"])),
            "## Flag rates per class (Gate 2, G2.4)", "",
            "Per 1,000 units of the class, which is what G2.4 judges. In brackets, for information, per 1,000 of its "
            "units with a genus, the only ones that can be flagged. Units whose records name conflicting genera "
            "are listed and count for no rate.", "",
            *_table(("Class", "Units", "Units with a genus", "Genus conflicts", *words(FLAGS), "Flagged",
                     "Flagged if only units with a genus counted"),
                    ((r["class"], r["units"], r["units_with_genus"], r["units_genus_conflict"],
                      *(f"{rate(r[f + '_rate'])} ({rate(r[f + '_rate_with_genus'])})" for f in FLAGS),
                      *(r[flagged].replace("_", " ") for *_, flagged in RATES)) for r in classes if r["units"]))]


def markdown(units: list[dict], checks: list[dict], kinds: Counter | None, notes: list[str],
             classes: list[dict]) -> str:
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
    lines += class_tables(classes)
    return "\n".join(lines).rstrip() + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Quality report of a finished run (#153).")
    parser.add_argument("records", type=Path, help="the record table the run read (plain or gzipped)")
    parser.add_argument("outdir", type=Path, help="the output folder of the run; only read")
    parser.add_argument("--out", type=Path, required=True, help="folder for the report, outside outdir")
    parser.add_argument("--genera-report", type=Path, help="genera.tsv of the build's genera_report.py (#152)")
    parser.add_argument("--backbone", type=Path,
                        help="the point backbone (default: backbone/backbone.tre in outdir, if the run built it)")
    parser.add_argument("--baseline", type=Path,
                        help="quality_classes.tsv of the Iberian reference run, to judge the flag rates by (G2.4)")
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
    built = args.outdir / "backbone/backbone.tre"
    backbone = args.backbone or built
    try:
        expected, seeds, checksum = (read_manifest(args.manifest, args.outdir) if args.manifest
                                     else (args.replicates, None, None))
        if not args.backbone and not built.is_file():
            raise Incomplete(f"{built}: missing (use --backbone for a run that was given its backbone)")
        units, checks = account(args.records, args.outdir, backbone)
        if checksum:
            identity = _check("the manifest is that of the run", False, "the manifest.json of the output folder")
            if not is_own_manifest(args.manifest, args.outdir):
                identity.update(result="not verified", value="", detail="the output folder has no manifest.json")
                notes.append("**Not a release validation.** The run has no manifest of its own, and seeds and records "
                             "that fit the one given do not show that it is of this run: another run can share them.")
            other = _sha256(args.records) != checksum
            checks.insert(0, _check("the records are those of the manifest", other, "",
                                    f"{args.records} has another checksum" if other else ""))
            checks.insert(0, identity)
        tree_set = args.outdir / "replicates"
        if args.point_only:
            if tree_set.exists():
                raise Incomplete(f"{tree_set}: this run has a tree set, so --point-only does not fit it")
            notes.append("**Not a release validation.** This run has no tree set, so no replicate was checked.")
        elif not tree_set.is_dir():
            raise Incomplete(f"{tree_set}: missing (use --point-only for a run without a tree set)")
        else:
            more, crowns = check_replicates(args.outdir, backbone, expected, seeds)
            checks += more
            if crowns:
                low, mid, high = statistics.quantiles(crowns, n=4) if len(crowns) > 1 else crowns * 3
                notes.append(f"Median replicate crown age over the point crown age, over {len(crowns)} genera: median "
                             f"{mid:.3f}, quartiles {low:.3f} and {high:.3f} (reported, not judged).")
            if args.exploratory:
                notes.append("**Exploratory, not a release validation.** How many replicates the run should have was "
                             "not given, so replicates that are missing altogether would not be noticed.")
        if args.genera_report:
            kinds, check = check_genera(args.genera_report)
            checks.append(check)
        else:
            notes.append("No genus report was given, so the genera were not checked.")
        if args.backbone:
            notes.append("This run was given its backbone, so no source of its node ages is reported.")
        classes = by_class(args.records, args.outdir, units, None if args.backbone else built)
        judge(classes, read_baseline(args.baseline) if args.baseline else None)
        flagged = [r["class"] for r in classes if r["flagged"] and not r["flagged"].startswith("n")]
        if not args.baseline:
            notes.append("No reference run was given, so no class was judged by its flag rates.")
        elif flagged:
            notes.append(f"{len(flagged)} classes are flagged by their rates, and G2.4 asks for the cause of each: "
                         f"{', '.join(flagged)}.")
    except (Incomplete, ValueError) as err:
        print(f"ERROR: incomplete evidence: {err}", file=sys.stderr)
        return 2
    args.out.mkdir(parents=True, exist_ok=True)
    for name, columns, body in (("quality_report.tsv", CHECK_COLUMNS, checks),
                                ("quality_classes.tsv", CLASS_COLUMNS, classes),
                                ("quality_units.tsv.gz", UNIT_COLUMNS, units)):
        with RowWriter(args.out / name, columns) as writer:
            for row in body:
                writer.write(row)
    (args.out / "quality_report.md").write_text(markdown(units, checks, kinds, notes, classes))
    for c in checks:
        print(f"{c['result']}\t{c['check']}\t{c['value']}" + (f"\t{c['detail']}" if c["detail"] else ""))
    return 1 if any(c["result"] == "fail" for c in checks) else 0


if __name__ == "__main__":
    sys.exit(main())
