"""Which species names the records of each BIN of the mappings have: ``data/validation/bin_names.tsv`` (#157).

    python data/validation/scripts/bin_names.py BOLD_Public.30-Oct-2026.parquet

``score_trees.py`` lets a BIN stand for a species only if more than half of its records with a species name have that
species' name. The mappings cannot tell: they count the records of the species in the dated trees and of no other. Both
sides of that comparison come from this table, so that they follow the same rule for what a name is:

- a name is a genus and an epithet of at least two letters (``Aus io``); a subgenus in brackets and anything after the
  epithet are dropped, so a subspecies counts for its species;
- a placeholder is no name (``Aus sp. 1``, ``Aus cf. bus``, ``Aus BOLD1234``), nor is a hybrid (``Aus bus x cus``);
- a name that the mappings use is always one.

Column ``records`` has the records of a name by these rules, and ``exact`` those whose species field is that name to the
letter, which is what ``map_tips.py`` counted. The package must be the one the mappings were made with, by the checksum
that ``map_tips.py`` left in ``mappings/summary.tsv``, and ``exact`` must agree with the mappings for every BIN; nothing
is written otherwise. ``bin_names.json`` next to the table has the checksums of the package
and of the table. Takes one pass over three columns, and one over the file for its checksum.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scoring_inventory import read, sha256  # noqa: E402

BASE = Path(__file__).resolve().parents[1]
COLUMNS = ("unit", "name", "records", "exact")
NO_EPITHET = {"sp", "spp", "ssp", "subsp", "cf", "aff", "nr", "near", "indet", "gen", "nov", "var", "group", "complex",
              "undescribed", "unidentified", "unknown", "new", "species"}


def binomial(text: str | None) -> str:
    """The species that a species field names; empty if it names none."""
    words = re.sub(r"\([^)]*\)", " ", text or "").split()
    if len(words) < 2 or not re.fullmatch(r"[A-Z][^\W\d_]+(-[^\W\d_]+)*", words[0]):
        return ""
    if not re.fullmatch(r"[^\W\d_]+(-[^\W\d_]+)*", words[1]) or words[1] != words[1].lower() or len(words[1]) < 2:
        return ""
    if words[1] in NO_EPITHET or {"x", "\u00d7"} & {w.lower() for w in words[2:]}:
        return ""
    return f"{words[0]} {words[1]}"


def units_in(text: str) -> dict[str, int]:
    """Unit -> records, of the column ``units`` of a mapping."""
    return {unit: int(n) for unit, n in re.findall(r"([^;()]+)\((\d+)\)", text)}


def names_in(row: dict[str, str]) -> set[str]:
    """The names whose records ``map_tips.py`` counted for a row of a mapping."""
    return {name for name in (row.get("query_name"), row["name"]) if name}


def table_of(path: Path) -> dict[str, dict[str, tuple[int, int]]]:
    """unit -> name -> (records, exact)."""
    out: dict[str, dict[str, tuple[int, int]]] = defaultdict(dict)
    for r in read(path):
        if not 0 <= int(r["exact"]) <= int(r["records"]):
            raise ValueError(f"{path}: {r['exact']} of {r['records']} records of {r['name']} in {r['unit']}")
        out[r["unit"]][r["name"]] = int(r["records"]), int(r["exact"])
    return dict(out)


def shares(row: dict[str, str], table: dict[str, dict[str, tuple[int, int]]]) -> dict[str, tuple[int, int]]:
    """unit -> (records with the species' names, records with any name), for the units of a row of a mapping."""
    out = {}
    for unit, n in units_in(row["units"]).items():
        names = table.get(unit, {})
        own = {name: names[name] for name in names_in(row) if name in names}
        if sum(exact for _, exact in own.values()) != n:
            raise ValueError(f"{unit} has {n} records of {' or '.join(sorted(names_in(row)))} in the mapping and "
                             f"{sum(exact for _, exact in own.values())} in the table of names: they are not from the "
                             "same BOLD package")
        out[unit] = sum(records for records, _ in own.values()), sum(records for records, _ in names.values())
    return out


def tally(found: Iterable[tuple[str, str, int]], mapped: set[str]) -> list[dict]:
    """The table from (unit, species field, records)."""
    counts: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for unit, text, n in found:
        name = text if text in mapped else binomial(text)
        if name:
            counts[unit, name][0] += n
            counts[unit, name][1] += n * (text == name)
    return [dict(zip(COLUMNS, (*key, *value))) for key, value in sorted(counts.items())]


def about_mappings(base: Path, package_sha256: str) -> list[str]:
    """Why the mappings are not all known to be made with the BOLD package of that checksum; empty if they are. Every
    mapping needs one row in ``mappings/summary.tsv``, and that of a COI tree the checksum of the package and of the
    mapping as it is now."""
    summary = base / "mappings/summary.tsv"
    if not summary.is_file():
        return ["there is no mappings/summary.tsv"]
    listed = defaultdict(list)
    for row in read(summary):
        listed[row["id"]].append(row)
    out = []
    files = {path.stem: path for path in (base / "mappings").glob("*.tsv") if path != summary}
    for name in sorted(files.keys() | listed.keys()):
        found = listed.get(name, [])
        if len(found) != 1:
            out.append(f"{name} has {len(found)} rows in mappings/summary.tsv")
        elif name not in files:
            out.append(f"{name} is in mappings/summary.tsv and has no mapping")
        elif found[0]["marker"] != "COI":
            if any(row["units"].startswith("BOLD:") for row in read(files[name])):
                out.append(f"{name} has BINs and is not a COI mapping in mappings/summary.tsv")
        elif not package_sha256 or found[0].get("unit_source_sha256") != package_sha256:
            out.append(f"{name} was not made with this BOLD package")
        elif found[0].get("mapping_sha256") != sha256(files[name]):
            out.append(f"{name} is not the mapping that mappings/summary.tsv describes")
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Species names per BIN of the mappings.")
    parser.add_argument("package", type=Path, help="the BOLD package, as parquet")
    parser.add_argument("--base", type=Path, default=BASE, help="the folder of mappings/ and of the table")
    args = parser.parse_args(argv)
    digest = sha256(args.package)
    if not digest:
        print(f"ERROR: no {args.package}", file=sys.stderr)
        return 1
    if wrong := about_mappings(args.base, digest):
        print(f"ERROR: {'; '.join(wrong)}. Run map_tips.py --bcdm {args.package} first", file=sys.stderr)
        return 1
    import duckdb
    mappings = [row for path in sorted((args.base / "mappings").glob("*.tsv"))
                if path.name != "summary.tsv" for row in read(path)
                if row["units"].startswith("BOLD:")]
    con = duckdb.connect()
    con.execute("SET threads TO 2")
    con.execute("CREATE TEMP TABLE wanted AS SELECT DISTINCT unnest(?::VARCHAR[]) AS unit",
                [[unit for row in mappings for unit in units_in(row["units"])]])
    found = con.execute(
        "SELECT bin_uri, species, count(*) FROM read_parquet(?) WHERE marker_code = 'COI-5P' AND species IS NOT NULL "
        "AND bin_uri IN (SELECT unit FROM wanted) GROUP BY bin_uri, species", [str(args.package)]).fetchall()
    out = args.base / "bin_names.tsv"
    part = out.with_suffix(".part")
    with open(part, "w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(tally(found, {name for row in mappings for name in names_in(row)}))
    try:
        table = table_of(part)
        for row in mappings:
            shares(row, table)
    except ValueError as err:
        part.unlink()
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    part.replace(out)
    out.with_suffix(".json").write_text(json.dumps({
        "package": args.package.name, "package_sha256": digest, "bin_names_sha256": sha256(out)},
        indent=2) + "\n")
    print(f"{len(table)} BINs, {sum(len(names) > 1 for names in table.values())} with more than one species name")
    return 0


if __name__ == "__main__":
    sys.exit(main())
