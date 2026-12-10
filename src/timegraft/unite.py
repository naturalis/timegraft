"""Turn a UNITE release (FASTA with UNITE headers) into a timegraft record table (#113).

UNITE's general FASTA releases name each sequence as

    >Boletus_edulis|MT345678|SH1234567.10FU|refs|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Boletales;f__Boletaceae;g__Boletus;s__Boletus_edulis

that is: name, accession, species hypothesis (SH), whether the sequence represents its SH (``refs`` or
``reps``; other releases leave it out), and the classification. The SH becomes the ``unit_id``, the accession
the ``record_id``, and the classification fills the rank columns of the record table. Ranks UNITE leaves open
(``g__Fungi_gen_Incertae_sedis``, ``unidentified``) are left empty, so such records have no genus and are not
grafted on a genus (they are listed among the unassigned units). Usable from the workflow (rule
``unite_records``) or on its own:

    python -m timegraft.unite sh_general_release_dynamic_19.02.2025.fasta records.tsv --taxon order=Boletales

The input may be plain, gzipped, or a zip archive holding one FASTA file.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
import zipfile
from pathlib import Path

from .bcdm import OUT_COLUMNS

RANKS = {"k": "kingdom", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
OPEN = re.compile(r"(^unidentified$|_(gen|fam|ord|cls|phy)_Incertae_sedis$|^Incertae_sedis$)", re.IGNORECASE)
SH = re.compile(r"^SH\d+\.\d+FU$")
SOURCE_COLUMNS = ("key", "value")


def parse_header(header: str) -> dict[str, str]:
    """The record of one UNITE header (without ``>``): record_id, unit_id and the ranks.

    Raises ``ValueError`` for a header that does not have UNITE's fields, so that a FASTA file of another kind is
    not read as UNITE by mistake.
    """
    fields = header.strip().split("|")
    sh_index = next((i for i, f in enumerate(fields) if SH.match(f)), None)
    if sh_index is None or sh_index < 2 or not fields[-1].startswith("k__"):
        raise ValueError(f"not a UNITE header (name|accession|SH|...|k__...): {header[:120]!r}")
    record = {"record_id": fields[sh_index - 1], "unit_id": fields[sh_index]}
    for part in fields[-1].split(";"):
        prefix, _, value = part.partition("__")
        rank = RANKS.get(prefix)
        if rank is None:
            continue
        record[rank] = "" if (not value or OPEN.search(value)) else value
    species = record.get("species", "")
    # "Boletus_sp" names no species; "Boletus_edulis" becomes "Boletus edulis", as in BOLD
    record["species"] = "" if (not species or species.endswith("_sp")) else species.replace("_", " ")
    return record


def _open_text(path: Path):
    if zipfile.is_zipfile(path):
        archive = zipfile.ZipFile(path)
        names = [n for n in archive.namelist() if n.lower().endswith((".fasta", ".fa", ".fas"))]
        if len(names) != 1:
            raise ValueError(f"{path}: expected one FASTA file in the archive, found {names}")
        return io.TextIOWrapper(archive.open(names[0]), encoding="utf-8")
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def _fasta(handle):
    header, chunks = None, []
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:], []
        else:
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def release_of(path: str | Path) -> str:
    """The release date in a UNITE file name (``..._19.02.2025.fasta`` gives ``19.02.2025``), or ``""``."""
    match = re.search(r"(\d{2}\.\d{2}\.\d{4})", Path(path).name)
    return match.group(1) if match else ""


def sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def convert(source: str | Path, target: str | Path, taxa: dict[str, set[str]] | None = None,
            max_per_unit: int | None = None) -> dict[str, int]:
    """Write the record table of the UNITE records whose ranks match ``taxa`` (rank: names; all must match).

    ``max_per_unit`` keeps the first that many records of each SH, in file order. Returns counts: ``read``,
    ``kept``, ``filtered_out`` (by taxa), ``over_max`` (beyond ``max_per_unit``) and ``no_genus`` (kept records
    whose genus UNITE leaves open).
    """
    taxa = {rank: set(names) for rank, names in (taxa or {}).items()}
    unknown = set(taxa) - set(RANKS.values())
    if unknown:
        raise ValueError(f"unknown ranks in taxa: {sorted(unknown)}; UNITE has {sorted(RANKS.values())}")
    counts = {"read": 0, "kept": 0, "filtered_out": 0, "over_max": 0, "no_genus": 0}
    per_unit: dict[str, int] = {}
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    with _open_text(Path(source)) as src, open(target, "w", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(OUT_COLUMNS)
        for header, sequence in _fasta(src):
            counts["read"] += 1
            record = parse_header(header)
            if any(record.get(rank, "") not in names for rank, names in taxa.items()):
                counts["filtered_out"] += 1
                continue
            seen = per_unit.get(record["unit_id"], 0)
            if max_per_unit and seen >= max_per_unit:
                counts["over_max"] += 1
                continue
            per_unit[record["unit_id"]] = seen + 1
            record["sequence"] = sequence.upper().replace("U", "T")
            record["country"] = ""
            writer.writerow([record.get(c, "") for c in OUT_COLUMNS])
            counts["kept"] += 1
            counts["no_genus"] += not record.get("genus")
    return counts


def write_source(path: str | Path, source: str | Path, release: str, counts: dict[str, int]) -> None:
    """Record which UNITE file a run read (``units/source.tsv``): file name, release, checksum and counts."""
    rows = [("source", "UNITE"), ("file", Path(source).name), ("release", release or release_of(source)),
            ("sha256", sha256(source))] + [(k, str(v)) for k, v in counts.items()]
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(SOURCE_COLUMNS)
        writer.writerows(rows)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("source")
    ap.add_argument("target")
    ap.add_argument("--taxon", action="append", default=[], help="rank=name[,name...]; repeatable")
    ap.add_argument("--max-per-unit", type=int, default=None)
    a = ap.parse_args(argv)
    taxa = {}
    for spec in a.taxon:
        rank, _, names = spec.partition("=")
        taxa[rank] = set(names.split(","))
    print(convert(a.source, a.target, taxa, a.max_per_unit), file=sys.stderr)


if __name__ == "__main__":
    main()
