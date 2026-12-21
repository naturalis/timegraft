"""Turn a BOLD data package (BCDM, as TSV or Parquet) into a timegraft record table.

Streams TSV, so a full BOLD dump can be filtered without loading it. Parquet
is filtered with DuckDB, which reads only the columns and row groups it
needs, so it is much faster on a full dump.
Usable from the workflow (rule ``bcdm_records``) or on its own:

    python -m timegraft.bcdm BOLD_Public.parquet records.tsv \\
        --taxon phylum=Annelida,Mollusca,Arthropoda --country Portugal,Spain
"""

from __future__ import annotations

import argparse
import csv
import heapq
import sys
from pathlib import Path

from .filters import BARCODE_LENGTH_CAP, MAX_AMBIGUOUS, MIN_LENGTH, barcode_key

RANKS = ("phylum", "class", "order", "family", "subfamily", "genus", "species")
OUT_COLUMNS = ("record_id", "unit_id", "genus", "family", "order", "class", "phylum", "species", "country", "sequence")

# BCDM column names, with variants seen in older exports
COLUMN_OPTIONS = {
    "record_id": ["processid"],
    "unit_id": ["bin_uri", "bin"],
    "sequence": ["nuc", "nucleotides"],
    "marker": ["marker_code", "markercode"],
    "country": ["country/ocean", "country", "country_ocean"],
}


def _resolve(fieldnames: list[str]) -> dict[str, str | None]:
    lower = {name.lower(): name for name in fieldnames}
    out = {}
    for key, options in COLUMN_OPTIONS.items():
        out[key] = next((lower[o] for o in options if o in lower), None)
    for rank in RANKS:
        out[rank] = lower.get(rank)
    for key in ("record_id", "unit_id", "sequence"):
        if out[key] is None:
            raise ValueError(f"column for {key} not found; looked for {COLUMN_OPTIONS[key]}")
    return out


def _clean(value: str | None) -> str:
    value = (value or "").strip()
    return "" if value.lower() in ("none", "na", "null") else value


def _convert_parquet(source, target, marker, taxa, countries, exclude, max_per_unit) -> dict[str, int]:
    import duckdb

    con = duckdb.connect()
    names = [r[0] for r in con.execute("DESCRIBE SELECT * FROM read_parquet(?)", [str(source)]).fetchall()]
    cols = _resolve(names)

    def q(name: str) -> str:
        return '"' + name.replace('"', '""') + '"'

    def clean(name: str | None) -> str:
        if not name:
            return "''"
        return (f"CASE WHEN lower(trim(CAST({q(name)} AS VARCHAR))) IN ('none', 'na', 'null') THEN '' "
                f"ELSE coalesce(trim(CAST({q(name)} AS VARCHAR)), '') END")

    where, params = [], []
    if marker and cols["marker"]:
        where.append(f"{clean(cols['marker'])} = ?")
        params.append(marker)
    for rank, allowed in taxa.items():
        if not cols.get(rank):
            raise ValueError(f"no column for rank {rank!r} in {source}")
        where.append(f"{clean(cols[rank])} IN ({', '.join('?' for _ in allowed)})")
        params.extend(sorted(allowed))
    for rank, banned in exclude.items():
        if not cols.get(rank):
            raise ValueError(f"no column for rank {rank!r} in {source}")
        where.append(f"{clean(cols[rank])} NOT IN ({', '.join('?' for _ in banned)})")
        params.extend(sorted(banned))
    if countries:
        if not cols["country"]:
            raise ValueError(f"no country column in {source}")
        where.append(f"{clean(cols['country'])} IN ({', '.join('?' for _ in countries)})")
        params.extend(sorted(countries))
    where.append(f"{clean(cols['unit_id'])} <> ''")
    where.append(f"{clean(cols['sequence'])} <> ''")
    base = f"FROM read_parquet(?) WHERE " + " AND ".join(where)
    if max_per_unit:
        # the best records of each BIN (#210), as filters.barcode_key orders them: those that pass the length and
        # ambiguity checks first, then longest by unambiguous bases up to the cap, then fewest ambiguous bases,
        # then fewest bases beyond the cap, then record id
        seq = f"regexp_replace(upper({clean(cols['sequence'])}), '[-.]', '', 'g')"
        acgt = f"length(regexp_replace({seq}, '[^ACGT]', '', 'g'))"
        compliant = (f"CASE WHEN {acgt} >= {int(MIN_LENGTH)} AND length({seq}) - {acgt} <= "
                     f"{float(MAX_AMBIGUOUS)} * length({seq}) THEN 0 ELSE 1 END")
        base += (f" QUALIFY row_number() OVER (PARTITION BY {clean(cols['unit_id'])} "
                 f"ORDER BY {compliant}, least({acgt}, {BARCODE_LENGTH_CAP}) DESC, length({seq}) - {acgt}, "
                 f"greatest({acgt} - {BARCODE_LENGTH_CAP}, 0), "
                 f"{clean(cols['record_id'])}) <= {int(max_per_unit)}")
    read = con.execute(f"SELECT count(*) FROM read_parquet(?)", [str(source)]).fetchone()[0]
    selected = con.execute(f"SELECT count(*) FROM (SELECT 1 {base})", [str(source), *params]).fetchone()[0]

    select = ", ".join(
        [f"{clean(cols['record_id'])} AS record_id", f"{clean(cols['unit_id'])} AS unit_id"]
        + [f"{clean(cols.get(r))} AS {q(r)}" for r in ("genus", "family", "order", "class", "phylum", "species")]
        + [f"{clean(cols['country'])} AS country", f"upper({clean(cols['sequence'])}) AS sequence"]
    )
    rows = con.execute(f"SELECT {select} {base}", [str(source), *params])
    counts = {"read": read, "kept": 0, "filtered_out": read - selected}
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(OUT_COLUMNS)
        while True:
            batch = rows.fetchmany(10000)
            if not batch:
                break
            for record in batch:
                values = dict(zip(("record_id", "unit_id", "genus", "family", "order", "class", "phylum",
                                   "species", "country", "sequence"), record))
                writer.writerow([values[c] for c in OUT_COLUMNS])
                counts["kept"] += 1
    return counts


def convert(
    source: str | Path,
    target: str | Path,
    marker: str = "COI-5P",
    taxa: dict[str, set[str]] | None = None,
    countries: set[str] | None = None,
    exclude: dict[str, set[str]] | None = None,
    max_per_unit: int | None = None,
) -> dict[str, int]:
    """Filter ``source`` and write ``target``; returns counts of kept and skipped records.

    ``taxa`` keeps records whose rank values are all in the given sets;
    ``exclude`` drops records with a rank value in its sets; ``max_per_unit``
    keeps at most that many records per unit, the best by
    :func:`timegraft.filters.barcode_key` (records that pass the filter's length and ambiguity checks first,
    then longest by unambiguous bases up to the cap, then fewest ambiguous bases, then record id; #210), which is
    plenty for choosing a representative and keeps the table small. With a cap,
    the TSV route holds the kept records of every unit in memory until the end.
    For Parquet input, all removed records are counted as ``filtered_out``.
    """
    taxa = taxa or {}
    exclude = exclude or {}
    if str(source).lower().endswith((".parquet", ".pq")):
        return _convert_parquet(source, target, marker, taxa, countries, exclude, max_per_unit)
    counts = {"read": 0, "kept": 0, "other_marker": 0, "no_unit": 0, "no_sequence": 0, "taxon": 0, "country": 0,
              "unit_cap": 0}
    # with a cap: per unit, a heap of the best records so far, the worst on top (#210)
    per_unit: dict[str, list] = {}
    order = 0
    csv.field_size_limit(sys.maxsize)
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    with open(source, newline="", encoding="utf-8", errors="replace") as src, open(target, "w", newline="") as dst:
        reader = csv.DictReader(src, delimiter="\t", quoting=csv.QUOTE_NONE)
        cols = _resolve(reader.fieldnames or [])
        writer = csv.DictWriter(dst, fieldnames=OUT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            counts["read"] += 1
            if marker and cols["marker"] and _clean(row.get(cols["marker"])) != marker:
                counts["other_marker"] += 1
                continue
            unit = _clean(row.get(cols["unit_id"]))
            if not unit:
                counts["no_unit"] += 1
                continue
            seq = _clean(row.get(cols["sequence"])).upper()
            if not seq:
                counts["no_sequence"] += 1
                continue
            values = {rank: _clean(row.get(cols[rank])) if cols[rank] else "" for rank in RANKS}
            if any(values.get(rank) not in allowed for rank, allowed in taxa.items()) or any(
                values.get(rank) in banned for rank, banned in exclude.items()
            ):
                counts["taxon"] += 1
                continue
            country = _clean(row.get(cols["country"])) if cols["country"] else ""
            if countries and country not in countries:
                counts["country"] += 1
                continue
            out = {"record_id": _clean(row.get(cols["record_id"])), "unit_id": unit, "country": country,
                   "sequence": seq, **{k: values[k] for k in ("genus", "family", "order", "class", "phylum", "species")}}
            if not max_per_unit:
                writer.writerow(out)
                counts["kept"] += 1
                continue
            # heapq is a min-heap: store the negated key so the worst record kept is on top
            neg = tuple(-x if isinstance(x, int) else _Desc(x) for x in barcode_key(out["record_id"], seq))
            heap = per_unit.setdefault(unit, [])
            item = (neg, order, out)
            order += 1
            if len(heap) < max_per_unit:
                heapq.heappush(heap, item)
            else:
                counts["unit_cap"] += 1
                if item[0] > heap[0][0]:
                    heapq.heapreplace(heap, item)
        if max_per_unit:
            kept = sorted((item for heap in per_unit.values() for item in heap), key=lambda item: item[1])
            for _, _, out in kept:
                writer.writerow(out)
            counts["kept"] = len(kept)
    return counts


class _Desc(str):
    """A string that sorts in reverse, for the record id in a negated key."""

    def __lt__(self, other):
        return str.__gt__(self, other)

    def __gt__(self, other):
        return str.__lt__(self, other)

    def __le__(self, other):
        return str.__ge__(self, other)

    def __ge__(self, other):
        return str.__le__(self, other)


def _parse_taxa(items: list[str]) -> dict[str, set[str]]:
    taxa: dict[str, set[str]] = {}
    for item in items:
        rank, _, names = item.partition("=")
        if rank not in RANKS or not names:
            raise SystemExit(f"--taxon and --exclude expect rank=Name1,Name2 with rank one of {RANKS}")
        if names.startswith("@"):
            # rank=@file: one name per line
            names = ",".join(line.strip() for line in Path(names[1:]).read_text().splitlines())
        taxa.setdefault(rank, set()).update(n.strip() for n in names.split(",") if n.strip())
    return taxa


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("source", help="BCDM TSV or Parquet from a BOLD data package")
    parser.add_argument("target", help="record table to write")
    parser.add_argument("--marker", default="COI-5P", help="marker code to keep (empty for all)")
    parser.add_argument("--taxon", action="append", default=[],
                        help="keep: rank=Name1,Name2 or rank=@file (one name per line); repeatable")
    parser.add_argument("--exclude", action="append", default=[],
                        help="drop: rank=Name1,Name2 or rank=@file; repeatable")
    parser.add_argument("--country", default="", help="comma-separated country/ocean values to keep")
    parser.add_argument("--max-per-unit", type=int, default=None,
                        help="keep at most this many records per BIN: the longest unambiguous ones (#210)")
    args = parser.parse_args(argv)
    countries = {c.strip() for c in args.country.split(",") if c.strip()} or None
    counts = convert(args.source, args.target, args.marker, _parse_taxa(args.taxon), countries,
                     exclude=_parse_taxa(args.exclude), max_per_unit=args.max_per_unit)
    print("\t".join(f"{k}={v}" for k, v in counts.items()))


if __name__ == "__main__":
    main()
