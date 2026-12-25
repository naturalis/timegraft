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

The replicates are checked from their stored parts (replicate backbones and genus tables), without assembling a tree:
their tips, and whether the point ages lie at the centre of theirs, by the measure of Gate 1's metric 2c (iii).

Per class of the records the report gives where the backbone ages and genus crowns come from, and the flag rates of
Gate 2's metric G2.4 (``data/gates/gate-1/GATE.md``). ``--baseline`` names the ``quality_classes.tsv`` of the Iberian
reference run, which G2.4 compares with; without it the rates are reported and no class is judged. A flagged class is
not an error: G2.4 asks for its cause to be recorded.

Which genera were built, and why others were not, is the genus report of the build (#152, #244): its table is read
with ``--genera-report``, not worked out again here.

Writes ``quality_report.md``, ``quality_report.tsv`` (one row per check), ``quality_classes.tsv`` (one row per class)
and ``quality_units.tsv.gz`` (one row per unit). Exits 0 if every check passes, 1 if one fails, 2 if the evidence is missing or malformed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import math
import re
import statistics
import sys
from collections import Counter
from pathlib import Path
from typing import Iterator

from timegraft.replicates import RowWriter

CHECK_COLUMNS = ("check", "result", "value", "detail")
UNIT_COLUMNS = ("unit_id", "genus", "status", "reason")
IN_TREE = ("placed", "genus_stem")             # statuses of units_placed.tsv that put a unit in timegraft.tre
NOT_PLACED = ("unplaced", "not_attempted")
CENTRE = (0.95, 1.05)                          # Gate 1, metric 2c (iii)
MIN_UNITS = 1000                               # G2.4: smaller classes are reported and not flagged
FACTOR = 2.0                                   # G2.4: flagged above this many times the baseline
OTHER_NODE = ("wider", "narrower", "overlap", "mismatch")  # TimeTree dated another node than the one asked about
FLAGS = ("genera_flagged", "units_set_aside", "crowns_demoted", "timetree_flagged")
NODE_AGES = ("timetree", "reference_tree", "higher_taxa", "interpolated")
CROWNS = ("timetree", "midpoint", "barcode_cap", "other")
CLASS_COLUMNS = ("class", "units", "units_with_genus", "genera", *FLAGS, *(f"{f}_rate" for f in FLAGS),
                 *(f"{f}_rate_all_units" for f in FLAGS), "nodes", *(f"nodes_{k}" for k in NODE_AGES),
                 "crowns", *(f"crowns_{k}" for k in CROWNS), "baseline", "flagged")
NO_CLASS, SPANNING, ALL = "(no class)", "(above class)", "(all)"
SHOWN = 5                                      # examples named in a check's detail

# a tip label follows "(" or "," or starts the text (a tree of one tip); an internal label follows ")"
_TIP = re.compile(r"(?:^|[(,])\s*(?:'((?:[^']|'')*)'|([^\s'(),:;\[\]]+))")
_TOKEN = re.compile(r"'(?:[^']|'')*'|[(),:;]|[^\s'(),:;]+")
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


def clades(newick: str, group: dict[str, str] | None = None) -> list[tuple[int, int, float, str]]:
    """The internal nodes of a tree in preorder: (key, number of tips, age, group).

    The key is the same for the same set of tips in any tree (128-bit digests of the labels, combined by XOR), so
    clades of two trees are compared without holding their sets of tips. The age is the height above the youngest
    tip. The group is that of every tip below the node (``group`` of its label), or ``SPANNING`` if they differ.
    """
    keys, sizes, groups, parent, length, is_tip = [], [], [], [], [], []
    stack: list[int] = []
    current, expect_length = None, False

    def new(key: int, size: int, name: str | None) -> int:
        keys.append(key), sizes.append(size), groups.append(name)
        parent.append(stack[-1] if stack else -1), length.append(None), is_tip.append(size == 1)
        return len(keys) - 1

    for token in _TOKEN.findall(_COMMENT.sub("", newick) if "[" in newick else newick):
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
    return [(keys[i], sizes[i], top - depth[i], groups[i]) for i in range(len(keys)) if not is_tip[i]]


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


def check_replicates(out: Path, backbone: Path) -> tuple[list[dict], list[float]]:
    """Whether every replicate, assembled from its parts, would hold exactly the tips of ``grafted.tre``, and whether
    the point backbone's ages lie at the centre of the replicates'. Also returned, for the report only: per genus
    subtree, the median crown age of the replicates over the point crown age."""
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
    shard_of, point, point_crown = {}, {}, {}
    for path in shards:
        for r in rows(path, ("genus", "newick", "crown_age")):
            if r["genus"] in point:
                raise Incomplete(f"{path}: {r['genus']} is in two shards")
            point[r["genus"]] = frozenset(tip_labels(r["newick"]))
            shard_of[r["genus"]] = path.stem
            point_crown[r["genus"]] = float(r["crown_age"])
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
    nodes = {key: age for key, _, age, _ in clades(backbone.read_text()) if age > 0}
    ratios: dict[int, list[float]] = {key: [] for key in nodes}
    lost_clades = 0
    for r in sorted(set(present) & set(seeds)):
        labels = read_tips(present[r])
        ages = {key: age for key, _, age, _ in clades(present[r].read_text())}
        for key, age in nodes.items():
            if key in ages:
                ratios[key].append(ages[key] / age)
            else:
                lost_clades += 1
        if len(labels) != len(genera) or set(labels) != genera:
            bad.append(f"replicate {r}: {_some(set(labels) ^ genera) or 'a genus twice'}")
    checks.append(_check("every replicate backbone holds the genera of the point backbone", bad,
                         f"{len(seeds)} replicates, {len(genera)} genera", "; ".join(bad[:SHOWN])))
    checks.append(_check("every replicate backbone holds the clades of the point backbone", lost_clades,
                         f"{len(nodes)} nodes, {lost_clades} times missing"))
    medians = [statistics.median(v) for v in ratios.values() if v]
    centre = statistics.median(medians) if medians else math.nan
    checks.append(_check("point backbone ages at the centre of the replicates (Gate 1, 2c iii)",
                         not CENTRE[0] <= centre <= CENTRE[1], f"{centre:.4f}",
                         f"median over nodes of the median replicate age over the point age; pass {CENTRE[0]} to "
                         f"{CENTRE[1]}"))

    wanted = set(seeds)
    crown_ratios = []
    bad, n_bad, n_rows = [], 0, 0
    for path in shards:
        mine = {g for g, shard in shard_of.items() if shard == path.stem}
        seen: Counter = Counter()
        crowns: dict[str, list[float]] = {}
        for row in rows(folder / "genus" / f"{path.stem}.tsv.gz", ("replicate", "genus", "newick", "crown_age")):
            n_rows += 1
            r, g = int(row["replicate"]), row["genus"]
            seen[r, g] += 1
            labels = tip_labels(row["newick"])
            crowns.setdefault(g, []).append(float(row["crown_age"]))
            if g not in mine or r not in wanted or len(labels) != len(point[g]) or set(labels) != point[g]:
                n_bad += 1
                if len(bad) < SHOWN:
                    lost = _some(set(labels) ^ point.get(g, frozenset()))
                    bad.append(f"replicate {r}, {g}: {lost or 'a tip twice, or not of this tree set'}")
        crown_ratios += [statistics.median(v) / point_crown[g] for g, v in crowns.items() if point_crown.get(g, 0) > 0]
        # every genus once in every replicate: as many keys as there should be, each seen once, and none foreign
        short = len(mine) * len(wanted) - sum(1 for (r, g) in seen if g in mine and r in wanted)
        twice = sum(1 for n in seen.values() if n > 1)
        if short or twice:
            n_bad += short + twice
            if len(bad) < SHOWN:
                bad.append(f"{path.stem}: {short} genus replicates missing, {twice} repeated")
    checks.append(_check("every replicate holds the tips of every genus subtree", n_bad,
                         f"{n_rows - n_bad} of {len(point) * len(wanted)}", "; ".join(bad)))
    return checks, crown_ratios


def _node_age(source: str) -> str:
    """Where a backbone node's age comes from, by the ``source`` of ``node_ages.tsv``."""
    if source == "timetree_tree":
        return "reference_tree"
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
    with crowns not used because they are too young. The rates are per 1,000 units with a genus, and also per 1,000
    units of any kind: only units with a genus can be flagged, so units without one would dilute the rate.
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

    class_of = {r["genus"]: r["class"] for r in rows(out / "genera/taxonomy.tsv", ("genus", "class"))}
    for r in rows(out / "provenance.tsv", ("genus", "crown_source", "crown_plausibility")):
        name = class_of.get(r["genus"], "")
        add(name, "genera")
        if r["crown_source"]:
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
        row = {"class": name, **{k: c[k] for k in CLASS_COLUMNS[1:] if not k.endswith(("_rate", "_rate_all_units"))}}
        for f in FLAGS:
            for suffix, n in (("_rate", c["units_with_genus"]), ("_rate_all_units", c["units"])):
                row[f + suffix] = 1000 * c[f] / n if n else ""
        table.append(row | {"baseline": "", "flagged": ""})
    return table


def judge(classes: list[dict], baseline: dict[str, dict] | None) -> None:
    """Fill in ``baseline`` and ``flagged`` by G2.4: a class of at least ``MIN_UNITS`` units is flagged for each rate
    above ``FACTOR`` times its rate in the reference run or, for a class that run lacks, times the median of the rate
    over all classes of this build of that size. Units with a genus count, for the size and the rates."""
    real = [r for r in classes if r["class"] not in (NO_CLASS, SPANNING, ALL)]
    large = [r for r in real if r["units_with_genus"] >= MIN_UNITS]
    for row in real:
        if row not in large:
            row["flagged"] = "not judged: small"
        elif baseline is None:
            row["flagged"] = "not judged: no baseline"
        else:
            own = baseline.get(row["class"])
            row["baseline"] = "reference run" if own else "median of classes"
            limits = {f: float(own[f"{f}_rate"]) if own else statistics.median(r[f"{f}_rate"] for r in large)
                      for f in FLAGS}
            row["flagged"] = ";".join(f for f in FLAGS if row[f"{f}_rate"] > FACTOR * limits[f]) or "no"


def read_baseline(path: Path) -> dict[str, dict]:
    """The classes of a reference run that have units with a genus, and so rates."""
    table = {r["class"]: r for r in rows(path, ("class", "units_with_genus", *(f"{f}_rate" for f in FLAGS)))
             if int(r["units_with_genus"])}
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
            "Per 1,000 units with a genus, and in brackets per 1,000 units with or without one.", "",
            *_table(("Class", "Units with a genus", "Units", *words(FLAGS), "Flagged"),
                    ((r["class"], r["units_with_genus"], r["units"],
                      *(f"{rate(r[f + '_rate'])} ({rate(r[f + '_rate_all_units'])})" for f in FLAGS),
                      r["flagged"].replace("_", " ")) for r in classes if r["units"]))]


def markdown(units: list[dict], checks: list[dict], kinds: Counter | None, notes: list[str],
             classes: list[dict]) -> str:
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
    parser.add_argument("--point-only", action="store_true", help="accept a run without a tree set")
    args = parser.parse_args(argv)
    if args.out.resolve() == args.outdir.resolve() or args.outdir.resolve() in args.out.resolve().parents:
        parser.error("--out must be outside outdir, which is only read")
    kinds, notes = None, []
    built = args.outdir / "backbone/backbone.tre"
    try:
        units, checks = account(args.records, args.outdir)
        if (args.outdir / "replicates").is_dir():
            more, crowns = check_replicates(args.outdir, args.backbone or built)
            checks += more
            if crowns:
                low, mid, high = statistics.quantiles(crowns, n=4) if len(crowns) > 1 else crowns * 3
                notes.append(f"Median replicate crown age over the point crown age, over {len(crowns)} genera: median "
                             f"{mid:.3f}, quartiles {low:.3f} and {high:.3f} (reported, not judged).")
        elif args.point_only:
            notes.append("This run has no tree set, so no replicate was checked.")
        else:
            raise Incomplete(f"{args.outdir / 'replicates'}: missing (use --point-only for a run without a tree set)")
        if args.genera_report:
            kinds, check = check_genera(args.genera_report)
            checks.append(check)
        else:
            notes.append("No genus report was given, so the genera were not checked.")
        if not args.backbone and not built.is_file():
            raise Incomplete(f"{built}: missing (use --backbone for a run that was given its backbone)")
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
