"""Samples for the example of the diversity measures on the Iberian run (#65).

    python make_samples.py records.tsv.gz samples.tsv [--order Amphipoda] [--countries Portugal Spain ...]

A sample is a country: the BINs of one order with a record from it in the record table of the run, each once. The
table holds records from all over the world of genera that occur in western Iberia, so this is no fauna of a country.
"""

import argparse
import csv
import gzip

COUNTRIES = ["Portugal", "Spain", "France", "Italy", "Slovenia", "Norway"]


def main():
    parser = argparse.ArgumentParser(description="BINs of an order per country, as samples (#65).")
    parser.add_argument("records")
    parser.add_argument("out")
    parser.add_argument("--order", default="Amphipoda")
    parser.add_argument("--countries", nargs="+", default=COUNTRIES)
    args = parser.parse_args()
    csv.field_size_limit(10**9)
    found = {country: set() for country in args.countries}
    with (gzip.open if args.records.endswith(".gz") else open)(args.records, "rt", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["order"] == args.order and r["country"] in found:
                found[r["country"]].add(r["unit_id"])
    if empty := [country for country, units in found.items() if not units]:
        raise SystemExit(f"no {args.order} from {', '.join(empty)}")
    with open(args.out, "x") as handle:
        handle.write("sample\tunit_id\n")
        handle.writelines(f"{country}\t{unit}\n" for country, units in found.items() for unit in sorted(units))
    print(", ".join(f"{country} {len(units)}" for country, units in found.items()))


if __name__ == "__main__":
    main()
