"""The data of a case study: conversion, checks, and whether the tree can make a difference (#185).

    python -m timegraft.case_study convert TABLE --out FOLDER [--format wide|dada2|dwc] [--fasta asvs.fasta]
        [--sequence-column COLUMN] [--drop COLUMN ...] [--blank-is-zero]
    python -m timegraft.case_study check FOLDER [--design cbma|edentity] [--genera genera.txt]
    python -m timegraft.case_study share FOLDER PLACEMENTS [--out FOLDER]
    python -m timegraft.case_study positions FOLDER DIVERSITY [--out FOLDER]

The plan (``docs/science/case-studies.md``) fixes three files per case, in one folder: ``asvs.fasta``,
``asv_table.tsv`` (``sample``, ``asv_id``, ``reads``) and ``samples.tsv``.

``convert`` makes the first two from a table as other programs write it: ``wide``, a row per ASV and a column per
sample (also what ``biom convert --to-tsv`` writes, for BIOM files and QIIME 2 feature tables); ``dada2``, a row per
sample and a column per ASV; or ``dwc``, Darwin Core with a row per occurrence and the sequence in ``DNA_sequence``.
``samples.tsv`` is for the people who took the samples to fill in. A count has to be a whole number, and an empty cell
is an error unless ``--blank-is-zero`` says that the program leaves zeros out. Whether whole numbers are raw reads
cannot be seen in all cases (rarefied counts are whole numbers too): that is for whoever made the table to confirm.

``check`` reads the three files and reports errors (the data cannot be used as they are) and warnings (someone who
knows the data should look), and holds the design against the minimum of the plan. It changes nothing. Replicates are
counted, not rows: libraries of one site, position, date and replicate are one sample, and a replicate that is sampled
again on another date is one replicate of its position. Positions and replicates written differently (``100`` and
``100.0``) are one.

``share`` measures criterion 2 of the plan from where the ASVs went: ``PLACEMENTS`` is a ``placements.tsv``, the folder
that ``timegraft.sample_pd --asvs`` wrote, or the output folder of a run that was given the ASVs. It writes
``share.tsv`` in ``FOLDER`` or ``--out``, never in the folder it reads from.

``positions`` compares the positions by what their libraries consist of (#265), from the ``where.tsv`` in the folder that
``timegraft.sample_pd --asvs`` wrote for the same ``asvs.fasta`` and ``asv_table.tsv``. It makes sure of that by their
checksums, and by the ASVs and reads of every library. It gives the median, lowest and highest share over the libraries of a
position of ASVs that are units of a genus subtree, are units that were only placed, and so on. Where these differ
between positions, so may PD, whatever lives there. It writes ``positions.tsv`` where ``share`` writes, and judges
nothing. The shares describe libraries, which are not all replicates, so they are not to be tested as such:
``libraries`` counts those in ``samples.tsv``, and ``sampled`` what was sampled, with technical replicates counted once,
as ``check`` does (blank if ``samples.tsv`` does not say). A library without reads has no shares. ``with_reads`` and
``sampled_with_reads`` count the others, and a position without any has a row with blank shares.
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

from timegraft.quality import _sha256
from timegraft.replicates import write_rows
from timegraft.sample_pd import INPUT_COLUMNS, WHERE, WHERE_COLUMNS
from timegraft.seqio import read_tsv, write_fasta

TABLE_COLUMNS = ("sample", "asv_id", "reads")
POSITION_COLUMNS = ("share_of", "where", "position", "libraries", "with_reads", "sampled", "sampled_with_reads",
                    "median", "lowest", "highest")
SAMPLE_COLUMNS = ("sample", "site", "position", "replicate", "date", "marker", "primers", "batch")
# the minimum of the plan; for a contrast of two levels eDentity needs 10 replicates of each
DESIGNS = {"cbma": {"levels": 4, "replicates": 3, "samples": 15, "marker": "COI"},
           "edentity": {"levels": 3, "replicates": 3, "samples": 20, "marker": "ITS2"}}
MARKERS = {"COI": {"COI", "COI-5P", "COX1", "CO1"}, "ITS2": {"ITS2", "ITS-2"}}
READ_TYPES = {"dna sequence reads", "sequence reads", "reads"}   # organismQuantityType of Darwin Core for raw reads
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
        rows = [[c.strip() for c in row] for row in csv.reader(handle, delimiter=delimiter)
                if any(c.strip() for c in row)]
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


def _key(text: str) -> float | str:
    """What a position, site or replicate is compared by: its number, or else its text without regard to case."""
    try:
        value = float(text)
    except ValueError:
        return text.casefold()
    return value + 0.0 if math.isfinite(value) else text.casefold()      # -0 is 0


def _differ_in_case(names) -> list[str]:
    """Names that are one name to the tree: it does not tell upper from lower case."""
    spelled: dict[str, set[str]] = defaultdict(set)
    for name in names:
        spelled[name.lower()].add(name)
    return ["/".join(sorted(v)) for v in spelled.values() if len(v) > 1]


def _reads(text: str, where: str, blank_is_zero: bool = False) -> int:
    if not text:
        if blank_is_zero:
            return 0
        raise ValueError(f"{where}: no number of reads (if the table leaves zeros out: --blank-is-zero)")
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"{where}: {text!r} is not a number of reads (a column that is no sample? name it with "
                         "--drop)")
    if not (math.isfinite(value) and value >= 0 and value == int(value)):
        raise ValueError(f"{where}: {text!r} is not a whole number of reads (relative or rarefied by weights?)")
    return int(value)


def convert(path: Path, form: str, drop: list[str], sequence_column: str | None, fasta: Path | None,
            blank_is_zero: bool = False) -> tuple[list[tuple[str, str]], list[dict]]:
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
            if " ".join(r["organismQuantityType"].lower().split()) not in READ_TYPES:
                raise ValueError(f"{path}, row {i}: organismQuantityType is {r['organismQuantityType']!r}, and "
                                 f"raw reads are {', '.join(sorted(READ_TYPES))}")
            if not r["DNA_sequence"] or not r["eventID"]:
                raise ValueError(f"{path}, row {i}: no DNA_sequence or no eventID")
            cell = r["eventID"], r["DNA_sequence"].upper()
            if cell in cells:
                raise ValueError(f"{path}, row {i}: the same sequence again for {r['eventID']}")
            cells[cell] = _reads(r["organismQuantity"], f"{path}, row {i}", blank_is_zero)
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
                    cells[column, row[0]] += _reads(text, f"{path}, {row[0]}, column {column}", blank_is_zero)
    asvs = list(dict.fromkeys(a for _, a in cells))
    if fasta is not None:
        records = read_sequences(fasta)
        sequence = dict(records)
        if len(sequence) != len(records):
            raise ValueError(f"{fasta}: a name occurs twice")
        if differ := _differ_in_case(sequence):
            raise ValueError(f"{fasta}: names that differ only in upper and lower case: {_some(differ)}")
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
    if not table:
        raise ValueError(f"{path}: no reads in it")
    if differ := _differ_in_case({r["asv_id"] for r in table}):
        raise ValueError(f"{path}: ASVs that differ only in upper and lower case: {_some(differ)}")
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
    if differ := _differ_in_case(names):
        found.error(f"asvs.fasta: names that differ only in upper and lower case, which is one name to the tree: "
                    f"{_some(differ)}")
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
    again = defaultdict(list)
    for r in rows:
        again[_sampled(r)].append(r["sample"])
    if any(len(k) > 1 for k in again.values()):
        found.warn("samples.tsv: samples of the same site, position, date and replicate, which count once: "
                   + _some("=".join(k) for k in again.values() if len(k) > 1))
    for column in ("marker", "primers"):
        values = {r[column] for r in rows if r[column]}
        if len(values) > 1:
            found.error(f"samples.tsv: more than one value for {column}: {_some(sorted(values))}; a case has one")
    positions = defaultdict(set)
    for r in rows:
        positions[r["batch"]].add(_key(r["position"]))
    if len(positions) > 1 and all(len(p) == 1 for p in positions.values()):
        found.warn("samples.tsv: every batch holds one position, so an effect of the batch cannot be told from one of "
                   "the position")
    return rows


def _sampled(row: dict[str, str]) -> tuple:
    """What was sampled: libraries that share it are technical replicates."""
    return tuple(_key(row[c]) for c in ("site", "position", "date", "replicate"))


def check_marker(rows: list[dict[str, str]], wanted: str, found: Findings) -> None:
    """``ITS`` says too little by itself; with the primer pair ITS3/ITS4 it is ITS2."""
    for marker, primers in sorted({(r["marker"], r["primers"]) for r in rows if r["marker"]}):
        name = marker.upper()
        between = wanted == "ITS2" and name == "ITS" and all(p in primers.upper() for p in ("ITS3", "ITS4"))
        if name not in MARKERS[wanted] and not between:
            found.error(f"design: the marker is {marker} (primers {primers or 'not given'}), and for this case it is "
                        f"{wanted}")


def check_design(rows: list[dict[str, str]], design: str, found: Findings) -> None:
    """The minimum of the plan (criterion 6). ``position`` is the level; for CBMA it is the distance along the stream
    from the farm, which is 0, with upstream negative. A sample is what was taken at one site, position, date and
    replicate, and a replicate of a position is a site and replicate, on however many dates."""
    need = DESIGNS[design]
    check_marker(rows, need["marker"], found)
    libraries = len(rows)
    rows = list({_sampled(r): r for r in reversed(rows) if r["position"] and r["replicate"]}.values())
    if not rows:
        found.error("design: no samples with a position and a replicate")
        return
    replicates = defaultdict(set)
    spelled = {}
    for r in reversed(rows):
        replicates[_key(r["position"])].add((_key(r["site"]), _key(r["replicate"])))
        spelled.setdefault(_key(r["position"]), r["position"])
    levels = {p: len(v) for p, v in replicates.items()}
    wanted = 10 if design == "edentity" and len(levels) == 2 else need["replicates"]
    if len(rows) < need["samples"]:
        found.error(f"design: {len(rows)} samples, the minimum is {need['samples']}")
    if len(levels) < need["levels"] and wanted != 10:
        found.error(f"design: {len(levels)} positions, the minimum is {need['levels']}")
    few = [f"{spelled[p]} ({n})" for p, n in levels.items() if n < wanted]
    if few:
        found.error(f"design: positions with fewer than {wanted} replicates: {_some(few)}")
    if design == "cbma":
        where = list(levels)
        if not all(isinstance(p, float) for p in where):
            found.error("design: positions have to be distances from the farm in numbers, upstream negative")
            return
        for ok, what in ((any(p < 0 for p in where), "upstream of the farm (below 0)"),
                         (0.0 in where, "at the farm (0)"),
                         (sum(p > 0 for p in where) >= 2, "at two distances downstream (above 0)")):
            if not ok:
                found.error(f"design: no position {what}")
    found.note(f"design: {len(rows)} samples in {libraries} libraries at {len(levels)} positions, "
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
    if {r["marker"].upper() for r in rows} <= MARKERS["COI"]:
        check_reading_frame(folder / "asvs.fasta", found)
    if design:
        check_design(rows, design, found)
    if genera:
        check_genera(genera, found)
    return found


def find_placements(source: Path) -> tuple[Path, Path]:
    """``placements.tsv`` and the folder it belongs to, from the file, from the folder that ``sample_pd`` wrote, or from
    the output folder of a run that was given the ASVs."""
    if source.is_file():
        return source, source.parent.parent if source.parent.name == "placement" else source.parent
    found = [p for p in (source / "placements.tsv", source / "placement/placements.tsv") if p.is_file()]
    if len(found) != 1:
        raise ValueError(f"{source} has {'two tables' if found else 'no table'} of placements: give the path of a "
                         "placements.tsv")
    return found[0], source


def reads_per_sample(folder: Path) -> dict[str, dict[str, int]]:
    """sample -> ASV -> reads of the case, without the ASVs of 0 reads; a sample of nothing else is empty."""
    reads: dict[str, dict[str, int]] = defaultdict(dict)
    for i, r in enumerate(_columns(folder / "asv_table.tsv", TABLE_COLUMNS), 2):
        if r["asv_id"] in reads[r["sample"]]:
            raise ValueError(f"asv_table.tsv, row {i}: {r['asv_id']} again for {r['sample']}")
        reads[r["sample"]][r["asv_id"]] = _reads(r["reads"], f"asv_table.tsv, row {i}")
    return {s: {a: n for a, n in table.items() if n} for s, table in reads.items()}


def share(folder: Path, placements: Path) -> list[dict]:
    """Criterion 2: the share of ASVs that, in some sample, either belong to a genus with at least two units or matched
    ASVs in that sample, or match no genus and are placed.

    An ASV belongs to a genus if it matched a unit of that genus and no equally near unit of another. Two ASVs matched
    to one unit make the genus count, as the plan says units or matched ASVs. ``placed`` stands in for "matches no genus
    and is placed": it holds every ASV below the identity at which one counts as a unit, also where its nearest unit
    leaves little doubt about the genus. ASVs matched to units of several genera, or to units without a genus, count for
    neither part and are given separately. By reads, those of the ASV in the samples where it qualifies count.
    """
    rows = read_tsv(placements)
    placed = {r["asv_id"]: r for r in rows}
    if len(placed) != len(rows):
        raise ValueError(f"{placements}: an ASV is on more than one row")
    known = {"matched", "matched_ambiguous", "placed", "unplaced"}
    if odd := {r["status"] for r in rows} - known:
        raise ValueError(f"{placements}: status {_some(sorted(odd))}")
    reads = reads_per_sample(folder)
    asvs = {a for table in reads.values() for a in table}
    if not asvs:
        raise ValueError("asv_table.tsv: no reads in it")
    if asvs - placed.keys():
        raise ValueError(f"{placements} lacks {len(asvs - placed.keys())} of the ASVs: "
                         f"{_some(sorted(asvs - placed.keys()))}")

    def part_of(asv: str) -> str:
        """The part an ASV is in by itself; for one of a single genus, that depends on the sample."""
        status, genus = placed[asv]["status"], placed[asv]["genus"]
        if not status.startswith("matched"):
            return "placed" if status == "placed" else "not in the tree"
        return "matched, several genera" if ";" in genus else "one genus" if genus else "matched, no genus"

    kinds: dict[str, set[str]] = {k: set() for k in ("congeners", "placed", "matched, several genera",
                                                     "matched, no genus", "not in the tree")}
    by_reads: Counter = Counter()
    for table in reads.values():
        size = Counter(placed[a]["genus"] for a in table if part_of(a) == "one genus")
        for asv, n in table.items():
            kind = part_of(asv)
            if kind == "one genus":
                if size[placed[asv]["genus"]] < 2:
                    continue
                kind = "congeners"
            kinds[kind].add(asv)
            by_reads[kind] += n
    kinds["either"] = kinds["congeners"] | kinds["placed"]
    by_reads["either"] = by_reads["congeners"] + by_reads["placed"]
    total = sum(n for table in reads.values() for n in table.values())
    return [{"part": kind, "asvs": len(kinds[kind]), "asv_share": len(kinds[kind]) / len(asvs),
             "read_share": by_reads[kind] / total}
            for kind in ("congeners", "placed", "either", "matched, several genera", "matched, no genus",
                         "not in the tree")]


def _amount(text: str, where: str) -> float:
    try:
        value = float(text)
    except ValueError:
        value = math.nan
    if not (math.isfinite(value) and value >= 0):
        raise ValueError(f"{where}: {text!r} is not a number of at least 0")
    return value


def shares_of(where: Path, reads: dict[str, dict[str, int]]) -> dict[str, dict[str, tuple[float, float]]]:
    """sample -> kind of place -> share of its ASVs and of its reads, computed from the numbers in ``where``, which have to
    add up to the samples of ``reads`` and agree with the shares there. A sample without reads has none."""
    amounts: dict[str, dict[str, tuple[float, float]]] = defaultdict(dict)
    said: dict[tuple[str, str], tuple[str, str]] = {}
    for i, r in enumerate(_columns(where, WHERE_COLUMNS), 2):
        row = f"{where}, row {i}"
        if r["where"] not in WHERE:
            raise ValueError(f"{row}: {r['where']!r} is not one of {', '.join(WHERE)}")
        if r["sample"] not in reads:
            raise ValueError(f"{row}: {r['sample']} is not in asv_table.tsv")
        if r["where"] in amounts[r["sample"]]:
            raise ValueError(f"{row}: {r['where']} again for {r['sample']}")
        asvs, amount = _amount(r["units"], row), _amount(r["abundance"], row)
        if asvs != int(asvs) or amount != int(amount) or amount < asvs or amount and not asvs:
            raise ValueError(f"{row}: {r['units']} ASVs with {r['abundance']} reads")
        amounts[r["sample"]][r["where"]] = asvs, amount
        said[r["sample"], r["where"]] = r["units_share"], r["abundance_share"]
    shares: dict[str, dict[str, tuple[float, float]]] = {}
    for sample, table in reads.items():
        found = amounts.get(sample, {})
        if found.keys() != set(WHERE):
            raise ValueError(f"{where}: not one row of {sample} for every kind of place")
        total = len(table), sum(table.values())
        if any(abs(sum(a[i] for a in found.values()) - total[i]) > 1e-3 for i in (0, 1)):
            raise ValueError(f"{where}: the ASVs and reads of {sample} do not add up to the {total[0]} and {total[1]} of "
                             "asv_table.tsv: these are results of other data")
        shares[sample] = {k: (a[0] / total[0], a[1] / total[1]) for k, a in found.items()} if total[0] else {}
        for kind in WHERE:
            for i, text in enumerate(said[sample, kind]):
                right = shares[sample][kind][i] if total[0] else None
                if text if right is None else not text or _amount(text, str(where)) > 1 or (
                        abs(float(text) - right) > 2e-6):
                    raise ValueError(f"{where}: share {text!r} of {kind} for {sample} is not that of its numbers")
    return shares


def positions(folder: Path, diversity: Path) -> list[dict]:
    """Per kind of place, by share of ASVs and of reads, the libraries of each position: every position has a row."""
    rows = _columns(folder / "samples.tsv", ("sample", "position"))
    if len({r["sample"] for r in rows}) != len(rows):
        raise ValueError("samples.tsv: a sample is on more than one row")
    if nowhere := [r["sample"] for r in rows if not r["position"]]:
        raise ValueError(f"samples.tsv: no position for {_some(nowhere)}")
    reads = reads_per_sample(folder)
    if unknown := sorted(reads.keys() - {r["sample"] for r in rows}):
        raise ValueError(f"samples.tsv lacks samples of asv_table.tsv: {_some(unknown)}")
    given = _columns(diversity / "inputs.tsv", INPUT_COLUMNS)
    for name, file in (("asv_table", "asv_table.tsv"), ("asvs", "asvs.fasta")):
        if [r["sha256"] for r in given if r["input"] == name] != [_sha256(folder / file)]:
            raise ValueError(f"{diversity} was not made from {file} as it is now: run timegraft.sample_pd again")
    shares = shares_of(diversity / "where.tsv", reads)
    at: dict[float | str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        at[_key(r["position"])].append(r)
    unit = ("site", "position", "date", "replicate")

    def sampled(libraries: list[dict[str, str]]) -> int | str:
        return len({_sampled(r) for r in libraries}) if all(r.get(c) for r in libraries for c in unit) else ""

    out = []
    for i, share_of in enumerate(("asvs", "reads")):
        for kind in WHERE:
            for p in sorted(at, key=lambda p: (isinstance(p, str), p)):
                # a library without any row in asv_table.tsv has no reads either: ``convert`` leaves zeros out
                filled = [r for r in at[p] if shares.get(r["sample"])]
                values = [shares[r["sample"]][kind][i] for r in filled]
                out.append({"share_of": share_of, "where": kind, "position": at[p][-1]["position"],
                            "libraries": len(at[p]), "with_reads": len(filled), "sampled": sampled(at[p]),
                            "sampled_with_reads": sampled(filled) if sampled(at[p]) else "",
                            "median": statistics.median(values) if values else "",
                            "lowest": min(values, default=""), "highest": max(values, default="")})
    return out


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
    p.add_argument("--blank-is-zero", action="store_true", help="an empty cell is 0 reads; without this it is an error")
    p = sub.add_parser("check", help="check the three files of a case")
    p.add_argument("folder", type=Path)
    p.add_argument("--design", choices=sorted(DESIGNS), help="hold the design against the plan's minimum")
    p.add_argument("--genera", type=Path, help="the case's list of genera, one per line")
    p = sub.add_parser("share", help="criterion 2, from where the ASVs went")
    p.add_argument("folder", type=Path)
    p.add_argument("placements", type=Path, help="placements.tsv, the folder sample_pd --asvs wrote, or the output "
                   "folder of a run that was given the ASVs; only read")
    p.add_argument("--out", type=Path, help="folder for share.tsv (default: the folder of the case)")
    p = sub.add_parser("positions", help="what the samples of each position consist of")
    p.add_argument("folder", type=Path)
    p.add_argument("diversity", type=Path, help="the folder sample_pd --asvs wrote; only read")
    p.add_argument("--out", type=Path, help="folder for positions.tsv (default: the folder of the case)")
    args = parser.parse_args(argv)
    try:
        if args.command == "convert":
            present = [n for n in ("asvs.fasta", "asv_table.tsv") if (args.out / n).exists()]
            if present:
                raise ValueError(f"{args.out} already has {_some(present)}")
            sequences, table = convert(args.table, args.format, args.drop, args.sequence_column, args.fasta,
                                       args.blank_is_zero)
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
        if args.command == "positions":
            out = args.out or args.folder
            if args.diversity.resolve() in (out.resolve(), *out.resolve().parents):
                raise ValueError(f"{out} is in {args.diversity}, which is only read: give another folder with --out")
            if (out / "positions.tsv").exists():
                raise ValueError(f"{out} already has positions.tsv")
            rows = positions(args.folder, args.diversity)
            write_rows(out / "positions.tsv", rows, POSITION_COLUMNS)
            print("share of\twhere\tposition: median")
            for share_of, kind in dict.fromkeys((r["share_of"], r["where"]) for r in rows):
                print(f"{share_of}\t{kind}\t" + ", ".join(
                    f"{r['position']}: " + (f"{r['median']:.1%}" if r["with_reads"] else "no reads") for r in rows
                    if (r["share_of"], r["where"]) == (share_of, kind)))
            return 0
        placements, source = find_placements(args.placements)
        out = args.out or args.folder
        if source.resolve() in (out.resolve(), *out.resolve().parents):
            raise ValueError(f"{out} is in {source}, which is only read: give another folder with --out")
        if (out / "share.tsv").exists():
            raise ValueError(f"{out} already has share.tsv")
        rows = share(args.folder, placements)
        write_rows(out / "share.tsv", rows, ("part", "asvs", "asv_share", "read_share"))
        for r in rows:
            print(f"{r['part']}\t{r['asvs']}\t{r['asv_share']:.1%} of ASVs\t{r['read_share']:.1%} of reads")
        met = next(r for r in rows if r["part"] == "either")["asv_share"] >= QUARTER
        print(f"criterion 2 (at least a quarter of the ASVs), with every placed ASV as one that matches no genus: "
              f"{'met' if met else 'not met'}")
        return 0
    except (ValueError, OSError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
