"""How many records with a species name each BIN of the mappings has: ``data/validation/bin_names.tsv`` (#157).

    python data/validation/scripts/bin_names.py BOLD_Public.30-Oct-2026.parquet [--out data/validation/bin_names.tsv]

``score_trees.py`` lets a BIN stand for a species only if more than half of these records carry that species' name. The
mappings cannot tell: they count the records of the species in the dated trees and of no other. Give the BOLD package
the mappings were made with (``map_tips.py --bcdm``). A name counts if it is a binomial; ``Aus sp. 1`` or
``Aus cf. bus`` names no species. Takes one pass over three columns and reads nothing else.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
COLUMNS = ("unit", "named_records", "n_species")
BINOMIAL = r"^[A-Z][a-z-]+ [a-z-]{3,}( [a-z-]{3,})?$"     # with or without a subspecies


def bins_of(mappings: Path) -> list[str]:
    """The BINs that the mappings name."""
    found: set[str] = set()
    for path in sorted(mappings.glob("cand*.tsv")):
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                found.update(re.findall(r"(BOLD:[A-Z0-9]+)\(\d+\)", row["units"]))
    return sorted(found)


def count(package: Path, bins: list[str]) -> list[dict]:
    import duckdb
    con = duckdb.connect()
    con.execute("SET threads TO 2")
    con.execute("CREATE TEMP TABLE wanted AS SELECT unnest(?::VARCHAR[]) AS unit", [bins])
    rows = con.execute(
        "SELECT unit, count(species), count(DISTINCT regexp_extract(species, '^[^ ]+ [^ ]+')) FROM wanted LEFT JOIN "
        "(SELECT bin_uri, species FROM read_parquet(?) WHERE marker_code = 'COI-5P' AND regexp_matches(species, ?)) "
        "ON unit = bin_uri GROUP BY unit ORDER BY unit", [str(package), BINOMIAL]).fetchall()
    return [dict(zip(COLUMNS, row)) for row in rows]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Records with a species name per BIN of the mappings.")
    parser.add_argument("package", type=Path, help="the BOLD package, as parquet")
    parser.add_argument("--mappings", type=Path, default=BASE / "mappings")
    parser.add_argument("--out", type=Path, default=BASE / "bin_names.tsv")
    args = parser.parse_args(argv)
    found = count(args.package, bins_of(args.mappings))
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(found)
    print(f"{len(found)} BINs, {sum(r['n_species'] > 1 for r in found)} with more than one species name")
    return 0


if __name__ == "__main__":
    sys.exit(main())
