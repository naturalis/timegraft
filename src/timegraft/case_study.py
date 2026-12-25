"""The data of a case study: conversion, checks, and whether the tree can make a difference (#185).

    python -m timegraft.case_study convert TABLE --out FOLDER [--format wide|dada2|dwc] [--fasta asvs.fasta] ...
    python -m timegraft.case_study check FOLDER [--design cbma|edentity] [--genera genera.txt]
    python -m timegraft.case_study share FOLDER OUTDIR

The plan (``docs/science/case-studies.md``) fixes three files per case, in one folder: ``asvs.fasta``,
``asv_table.tsv`` (``sample``, ``asv_id``, ``reads``) and ``samples.tsv``.

``convert`` makes the first two from a table as other programs write it: ``wide``, a row per ASV and a column per sample
(also what ``biom convert --to-tsv`` writes, for BIOM files and QIIME 2 feature tables); ``dada2``, a row per sample and
a column per ASV; or ``dwc``, Darwin Core with a row per occurrence and the sequence in ``DNA_sequence``. ``samples.tsv``
is for the people who took the samples to fill in.

``check`` reads the three files and reports errors (the data cannot be used as they are) and warnings (someone who knows
the data should look), and holds the design against the minimum of the plan. It changes nothing.

``share`` measures criterion 2 of the plan on a finished run (``OUTDIR``) that was given the ASVs. It writes
``share.tsv`` in the current folder or ``--out``.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

from timegraft.replicates import write_rows
from timegraft.seqio import read_tsv, write_fasta

TABLE_COLUMNS = ("sample", "asv_id", "reads")
SAMPLE_COLUMNS = ("sample", "site", "position", "replicate", "date", "marker", "primers", "batch")
# the minimum of the plan; for a contrast of two levels eDentity needs 10 replicates of each
DESIGNS = {"cbma": {"levels": 4, "replicates": 3, "samples": 15}, "edentity": {"levels": 3, "replicates": 3, "samples": 20}}
QUARTER = 0.25                               # criterion 2
IUPAC = frozenset("ACGTRYSWKMBDHVN")
STOPS = ("TAA", "TAG")                       # in every mitochondrial code of animals but a few that lack one of them
SHOWN = 5


def _some(names) -> str:
    names = [str(n) for n in names]
    return ", ".join(names[:SHOWN]) + (f" and {len(names) - SHOWN} more" if len(names) > SHOWN else "")


def _open(path: Path):
    return gzip.open(path, "rt", newline="", encoding="utf-8-sig") if path.suffix == ".gz" else open(
        path, newline="", encoding="utf-8-sig")


def _rows(path: Path) -> list[list[str]]:
    """The rows of a tab- or (by its name) comma-separated file, all as long as the header."""
    delimiter = "," if path.name.removesuffix(".gz").endswith(".csv") else "\t"
    with _open(path) as handle:
        rows = [[c.strip() for c in row] for row in csv.reader(handle, delimiter=delimiter) if any(c.strip() for c in row)]
    if rows and rows[0][0].startswith("# Constructed from biom"):
        rows = rows[1:]
    if len(rows) < 2:
        raise ValueError(f"{path}: no rows")
    header = rows[0]
    if len(rows[1]) == len(header) + 1:      # R writes no name for the column of row names
        header.insert(0, "")
    twice = [c for c, n in Counter(header).items() if n > 1]
    if twice:
        raise ValueError(f"{path}: columns twice: {_some(twice)}")
    for i, row in enumerate(rows[1:], 2):
        if len(row) != len(header):
            raise ValueError(f"{path}, row {i}: {len(row)} fields, the header has {len(header)}")
    return rows


def read_sequences(path: Path) -> list[tuple[str, str]]:
    """The records of a FASTA file, in order, repeated names included; the name ends at the first space."""
    out: list[tuple[str, list[str]]] = []
    with _open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                out.append(((line[1:].split() or [""])[0], []))
            elif line and not out:
                raise ValueError(f"{path}: does not start with '>'")
            elif line:
                out[-1][1].append(line.upper())
    if not out:
        raise ValueError(f"{path}: no sequences")
    return [(name, "".join(parts)) for name, parts in out]


def _reads(text: str, where: str) -> int:
    try:
        value = float(text or 0)
    except ValueError:
        raise ValueError(f"{where}: {text!r} is not a number of reads (a column that is no sample? name it with --drop)")
    if not (math.isfinite(value) and value >= 0 and value == int(value)):
        raise ValueError(f"{where}: {text!r} is not a whole number of reads (relative or rarefied by weights?)")
    return int(value)


def convert(path: Path, form: str, drop: list[str], sequence_column: str | None, fasta: Path | None
            ) -> tuple[list[tuple[str, str]], list[dict]]:
    """The sequences and the long table of ``path``. ASVs keep their names; where a sequence serves as the name
    (as DADA2 does), or there is none (Darwin Core), they are called asv_1, asv_2, ... in the order they occur."""
    rows = _rows(path)
    header, body = rows[0], rows[1:]
    lacking = [c for c in [*drop, *([sequence_column] if sequence_column else [])] if c not in header]
    if lacking:
        raise ValueError(f"{path}: no column {_some(lacking)}")
    cells: dict[tuple[str, str], int] = defaultdict(int)       # (sample, ASV) -> reads
    sequence: dict[str, str] = {}
    if form == "dwc":
        need = ("eventID", "DNA_sequence", "organismQuantity", "organismQuantityType")
        lacking = [c for c in need if c not in header]
        if lacking:
            raise ValueError(f"{path}: lacks {_some(lacking)}")
        for i, row in enumerate(body, 2):
            r = dict(zip(header, row))
            if "reads" not in r["organismQuantityType"].lower():
                raise ValueError(f"{path}, row {i}: organismQuantityType is {r['organismQuantityType']!r}, not reads")
            if not r["DNA_sequence"] or not r["eventID"]:
                raise ValueError(f"{path}, row {i}: no DNA_sequence or no eventID")
            cells[r["eventID"], r["DNA_sequence"].upper()] += _reads(r["organismQuantity"], f"{path}, row {i}")
    else:
        if form == "dada2":                                    # turned round, so that a row is an ASV
            rows = [list(column) for column in zip(*rows)]
            header, body = rows[0], rows[1:]
        names = [row[0] for row in body]
        twice = [n for n, k in Counter(names).items() if k > 1]
        if twice:
            raise ValueError(f"{path}: ASVs twice: {_some(twice)}")
        for row in body:
            for column, text in zip(header[1:], row[1:]):
                if column == sequence_column:
                    sequence[row[0]] = text.upper()
                elif column not in drop:
                    cells[column, row[0]] += _reads(text, f"{path}, {row[0]}, column {column}")
    asvs = list(dict.fromkeys(a for _, a in cells))
    if fasta is not None:
        records = read_sequences(fasta)
        sequence = dict(records)
        if len(sequence) != len(records):
            raise ValueError(f"{fasta}: a name occurs twice")
        rename = {a: a for a in asvs}
    elif sequence:
        rename = {a: a for a in asvs}
    elif all(len(a) >= 50 and set(a.upper()) <= IUPAC for a in asvs):   # the names are the sequences
        rename = {a: f"asv_{i}" for i, a in enumerate(asvs, 1)}
        sequence = {f"asv_{i}": a.upper() for i, a in enumerate(asvs, 1)}
    else:
        raise ValueError("no sequences: give --fasta, or --sequence-column if the table has them")
    without = [a for a in asvs if not sequence.get(rename[a])]
    if without:
        raise ValueError(f"{len(without)} ASVs have no sequence: {_some(without)}")
    table = [{"sample": s, "asv_id": rename[a], "reads": n} for (s, a), n in cells.items() if n]
    used = {r["asv_id"] for r in table}
    return [(rename[a], sequence[rename[a]]) for a in asvs if rename[a] in used], table


class Findings:
    def __init__(self) -> None:
        self.rows: list[tuple[str, str]] = []

    def error(self, text: str) -> None:
        self.rows.append(("error", text))

    def warn(self, text: str) -> None:
        self.rows.append(("warning", text))

    def note(self, text: str) -> None:
        self.rows.append(("note", text))


def _open_frame(seq: str) -> bool:
    return any(all(seq[i:i + 3] not in STOPS for i in range(frame, len(seq) - 2, 3)) for frame in range(3))


def check_sequences(path: Path, found: Findings) -> set[str]:
    records = read_sequences(path)
    names = Counter(name for name, _ in records)
    if "" in names:
        found.error("asvs.fasta: a sequence has no name")
    twice = [n for n, k in names.items() if k > 1]
    if twice:
        found.error(f"asvs.fasta: names twice (a name ends at the first space): {_some(twice)}")
    bad = [n for n, seq in records if not seq or not set(seq) <= IUPAC]
    if bad:
        found.error(f"asvs.fasta: empty, or with other characters than IUPAC bases (gaps?): {_some(bad)}")
    by_sequence: dict[str, list[str]] = defaultdict(list)
    for name, seq in records:
        by_sequence[seq].append(name)
    same = ["=".join(v) for v in by_sequence.values() if len(v) > 1]
    if same:
        found.warn(f"asvs.fasta: {len(same)} sequences under more than one name: {_some(same)}")
    lengths = [len(seq) for _, seq in records]
    found.note(f"asvs.fasta: {len(records)} sequences, {min(lengths)} to {max(lengths)} bases, median "
               f"{statistics.median(lengths):g}")
    return set(names)


def check_reading_frame(path: Path, found: Findings) -> None:
    """For COI. Matching looks at the strand as given, so a sequence on the other strand would match nothing."""
    records = read_sequences(path)
    turn = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
    reverse, closed = [], []
    for name, seq in records:
        if not _open_frame(seq):
            (reverse if _open_frame(seq.translate(turn)[::-1]) else closed).append(name)
    if reverse:   # a few may be damaged sequences that are open the other way round by chance
        report = found.error if len(reverse) > len(records) / 2 else found.warn
        report(f"asvs.fasta: {len(reverse)} sequences have an open reading frame only when reversed, so they may "
               f"be on the other strand: {_some(reverse)}")
    if closed:
        found.warn(f"asvs.fasta: {len(closed)} sequences have no open reading frame on either strand (pseudogenes, "
                   f"errors, or not COI): {_some(closed)}")


def _columns(path: Path, columns: tuple[str, ...]) -> list[dict[str, str]]:
    rows = _rows(path)
    lacking = [c for c in columns if c not in rows[0]]
    if lacking:
        raise ValueError(f"{path}: lacks the columns {_some(lacking)}")
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def check_table(path: Path, asvs: set[str], found: Findings) -> set[str]:
    rows = _columns(path, TABLE_COLUMNS)
    pairs = Counter((r["sample"], r["asv_id"]) for r in rows)
    twice = [f"{s}/{a}" for (s, a), k in pairs.items() if k > 1]
    if twice:
        found.error(f"asv_table.tsv: a sample and ASV on more than one row: {_some(twice)}")
    if any(not s or not a for s, a in pairs):
        found.error("asv_table.tsv: a row without a sample or an ASV")
    total: Counter = Counter()
    bad, zero, counts = [], 0, set()
    for i, r in enumerate(rows, 2):
        try:
            n = _reads(r["reads"], "") if r["reads"] else -1
        except ValueError:
            n = -1
        if n < 0:
            bad.append(f"row {i} ({r['reads']!r})")
            continue
        zero += n == 0
        counts.add(n)
        total[r["sample"]] += n
    if bad:
        found.error(f"asv_table.tsv: reads that are no whole number of at least 0: {_some(bad)}")
    elif counts <= {0, 1}:
        found.warn("asv_table.tsv: all reads are 0 or 1: presence and absence, not reads?")
    elif len(total) > 1 and len(set(total.values())) == 1:
        found.warn("asv_table.tsv: every sample has the same number of reads: rarefied?")
    if zero:
        found.warn(f"asv_table.tsv: {zero} rows with 0 reads")
    empty = [s for s in {r['sample'] for r in rows} if not total[s]]
    if empty and not bad:
        found.error(f"asv_table.tsv: samples without reads: {_some(sorted(empty))}")
    used = {r["asv_id"] for r in rows}
    if used - asvs:
        found.error(f"asv_table.tsv: {len(used - asvs)} ASVs without a sequence: {_some(sorted(used - asvs))}")
    if asvs - used:
        found.warn(f"asvs.fasta: {len(asvs - used)} sequences that no sample has: {_some(sorted(asvs - used))}")
    if total:
        found.note(f"asv_table.tsv: {len(total)} samples, {len(used)} ASVs, {min(total.values())} to "
                   f"{max(total.values())} reads per sample")
    return {r["sample"] for r in rows}


def check_samples(path: Path, sampled: set[str], found: Findings) -> list[dict[str, str]]:
    rows = _columns(path, SAMPLE_COLUMNS)
    names = Counter(r["sample"] for r in rows)
    twice = [n for n, k in names.items() if k > 1]
    if twice:
        found.error(f"samples.tsv: samples twice: {_some(twice)}")
    for column in SAMPLE_COLUMNS:
        blank = [r["sample"] or f"row {i}" for i, r in enumerate(rows, 2) if not r[column]]
        if blank:
            found.error(f"samples.tsv: no {column} for {_some(blank)}")
    if sampled - set(names):
        found.error(f"samples in asv_table.tsv and not in samples.tsv: {_some(sorted(sampled - set(names)))}")
    if set(names) - sampled:
        found.error(f"samples in samples.tsv and not in asv_table.tsv: {_some(sorted(set(names) - sampled))}")
    dates = []
    for r in rows:
        try:
            datetime.date.fromisoformat(r["date"])
        except ValueError:
            dates.append(r["date"])
    if dates:
        found.error(f"samples.tsv: dates not written as 2027-01-31: {_some(dict.fromkeys(dates))}")
    again = Counter((r["site"], r["position"], r["date"], r["replicate"]) for r in rows)
    if any(k > 1 for k in again.values()):
        found.warn("samples.tsv: two samples with the same site, position, date and replicate: "
                   + _some("/".join(key) for key, k in again.items() if k > 1))
    for column in ("marker", "primers"):
        values = {r[column] for r in rows if r[column]}
        if len(values) > 1:
            found.error(f"samples.tsv: more than one value for {column}: {_some(sorted(values))}; a case has one")
    positions = defaultdict(set)
    for r in rows:
        positions[r["batch"]].add(r["position"])
    if len(positions) > 1 and all(len(p) == 1 for p in positions.values()):
        found.warn("samples.tsv: every batch holds one position, so an effect of the batch cannot be told from one of the "
                   "position")
    return rows


def check_design(rows: list[dict[str, str]], design: str, found: Findings) -> None:
    """The minimum of the plan (criterion 6). ``position`` is the level; for CBMA it is the distance along the stream
    from the farm, which is 0, with upstream negative."""
    need = DESIGNS[design]
    levels = Counter(r["position"] for r in rows)
    wanted = 10 if design == "edentity" and len(levels) == 2 else need["replicates"]
    if len(rows) < need["samples"]:
        found.error(f"design: {len(rows)} samples, the minimum is {need['samples']}")
    if len(levels) < need["levels"] and wanted != 10:
        found.error(f"design: {len(levels)} positions, the minimum is {need['levels']}")
    few = [f"{p} ({n})" for p, n in levels.items() if n < wanted]
    if few:
        found.error(f"design: positions with fewer than {wanted} replicates: {_some(few)}")
    if design == "cbma":
        try:
            where = [float(p) for p in levels]
        except ValueError:
            found.error("design: positions have to be distances from the farm in numbers, upstream negative")
            return
        for ok, what in ((any(p < 0 for p in where), "upstream of the farm (below 0)"), (0.0 in where, "at the farm (0)"),
                         (sum(p > 0 for p in where) >= 2, "at two distances downstream (above 0)")):
            if not ok:
                found.error(f"design: no position {what}")
    found.note(f"design: {len(rows)} samples at {len(levels)} positions, "
               f"{min(levels.values())} to {max(levels.values())} replicates each")


def check_genera(path: Path, found: Findings) -> None:
    with _open(path) as handle:
        names = [line.strip() for line in handle]
    names = [n for n in names if n]
    twice = [n for n, k in Counter(names).items() if k > 1]
    odd = [n for n in dict.fromkeys(names) if not re.fullmatch(r"[A-Z][a-zë]+(-[a-z]+)?", n)]
    if not names:
        found.error(f"{path.name}: no genera")
    if twice:
        found.warn(f"{path.name}: genera twice: {_some(twice)}")
    if odd:
        found.error(f"{path.name}: {len(odd)} names that are not written as a genus: {_some(odd)}")
    found.note(f"{path.name}: {len(set(names))} names; whether they are accepted is not checked here")


def check(folder: Path, design: str | None, genera: Path | None) -> Findings:
    found = Findings()
    asvs = check_sequences(folder / "asvs.fasta", found)
    sampled = check_table(folder / "asv_table.tsv", asvs, found)
    rows = check_samples(folder / "samples.tsv", sampled, found)
    if {r["marker"].upper() for r in rows} <= {"COI", "COI-5P", "COX1", "CO1"}:
        check_reading_frame(folder / "asvs.fasta", found)
    if design:
        check_design(rows, design, found)
    if genera:
        check_genera(genera, found)
    return found


def share(folder: Path, out: Path) -> list[dict]:
    """Criterion 2: the share of ASVs that, in some sample, either belong to a genus with at least two units or matched
    ASVs in that sample, or match no genus and are placed.

    An ASV belongs to a genus if it matched a unit of that genus. One below the matching identity counts as placed,
    whatever the genus of its nearest unit. Two ASVs matched to one unit make the genus count, as the plan says units
    or matched ASVs. By reads, those of the ASV in the samples where it qualifies count.
    """
    placed = {r["asv_id"]: r for r in read_tsv(out / "placement/placements.tsv")}
    reads: dict[str, dict[str, int]] = defaultdict(dict)
    for r in _columns(folder / "asv_table.tsv", TABLE_COLUMNS):
        n = _reads(r["reads"], "asv_table.tsv")
        if n:
            reads[r["sample"]][r["asv_id"]] = n
    asvs = {a for table in reads.values() for a in table}
    if asvs - placed.keys():
        raise ValueError(f"the run was not given {len(asvs - placed.keys())} of the ASVs: "
                         f"{_some(sorted(asvs - placed.keys()))}")
    kinds = {"congeners": set(), "placed": set()}
    by_reads: Counter = Counter()
    total = 0
    for table in reads.values():
        genus_of = {a: placed[a]["genus"] for a in table if placed[a]["status"].startswith("matched")}
        size = Counter(genus_of.values())
        for asv, n in table.items():
            total += n
            kind = "placed" if placed[asv]["status"] == "placed" else (
                "congeners" if genus_of.get(asv) and size[genus_of[asv]] > 1 else None)
            if kind:
                kinds[kind].add(asv)
                by_reads[kind] += n
    rows = [{"part": kind, "asvs": len(found), "asv_share": len(found) / len(asvs), "read_share": by_reads[kind] / total}
            for kind, found in kinds.items()]
    either = kinds["congeners"] | kinds["placed"]
    rows.append({"part": "either", "asvs": len(either), "asv_share": len(either) / len(asvs),
                 "read_share": by_reads.total() / total})
    unplaced = [a for a in asvs if placed[a]["status"] == "unplaced"]
    rows.append({"part": "not in the tree", "asvs": len(unplaced), "asv_share": len(unplaced) / len(asvs),
                 "read_share": sum(t.get(a, 0) for t in reads.values() for a in unplaced) / total})
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="The data of a case study (#185).")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("convert", help="make asvs.fasta and asv_table.tsv from another program's table")
    p.add_argument("table", type=Path, help="tab-separated, or comma-separated if its name ends in .csv")
    p.add_argument("--out", type=Path, required=True, help="folder of the case")
    p.add_argument("--format", choices=("wide", "dada2", "dwc"), default="wide")
    p.add_argument("--fasta", type=Path, help="the sequences, by ASV name")
    p.add_argument("--sequence-column", help="the column of a wide table that holds the sequences")
    p.add_argument("--drop", nargs="+", default=[], metavar="COLUMN", help="columns that are no samples (taxonomy)")
    p = sub.add_parser("check", help="check the three files of a case")
    p.add_argument("folder", type=Path)
    p.add_argument("--design", choices=sorted(DESIGNS), help="hold the design against the plan's minimum")
    p.add_argument("--genera", type=Path, help="the case's list of genera, one per line")
    p = sub.add_parser("share", help="criterion 2, from a run that was given the ASVs")
    p.add_argument("folder", type=Path)
    p.add_argument("outdir", type=Path, help="the output folder of the run; only read")
    p.add_argument("--out", type=Path, default=Path("."), help="folder for share.tsv")
    args = parser.parse_args(argv)
    try:
        if args.command == "convert":
            present = [n for n in ("asvs.fasta", "asv_table.tsv") if (args.out / n).exists()]
            if present:
                raise ValueError(f"{args.out} already has {_some(present)}")
            sequences, table = convert(args.table, args.format, args.drop, args.sequence_column, args.fasta)
            write_fasta(args.out / "asvs.fasta", sequences)
            write_rows(args.out / "asv_table.tsv", table, TABLE_COLUMNS)
            print(f"{len(sequences)} ASVs in {len({r['sample'] for r in table})} samples, "
                  f"{sum(r['reads'] for r in table)} reads")
            return 0
        if args.command == "check":
            found = check(args.folder, args.design, args.genera)
            for level, text in sorted(found.rows, key=lambda r: ("error", "warning", "note").index(r[0])):
                print(f"{level}\t{text}")
            return 1 if any(level == "error" for level, _ in found.rows) else 0
        rows = share(args.folder, args.outdir)
        write_rows(args.out / "share.tsv", rows, ("part", "asvs", "asv_share", "read_share"))
        for r in rows:
            print(f"{r['part']}\t{r['asvs']}\t{r['asv_share']:.1%} of ASVs\t{r['read_share']:.1%} of reads")
        met = rows[2]["asv_share"] >= QUARTER
        print(f"criterion 2 (at least a quarter of the ASVs): {'met' if met else 'not met'}")
        return 0
    except (ValueError, OSError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
