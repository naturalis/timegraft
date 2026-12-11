"""Units per genus in a BOLD data package, for the cost estimate of #150.

    python data/compute/genus_sizes.py BOLD_Public.<date>.parquet genus_sizes.tsv [--marker COI-5P]

Counts the distinct BINs per genus among the records with a BIN, a genus and a sequence of the marker, with
DuckDB, which reads only the columns it needs. Writes ``genus``, ``n_units`` (BINs) and ``n_records``. The
filter of the workflow (length, ambiguity, open reading frame) and screening remove some records and units, so
these counts are an upper bound on what a release builds.
"""
import argparse
import csv

import duckdb

ap = argparse.ArgumentParser()
ap.add_argument("package")
ap.add_argument("out")
ap.add_argument("--marker", default="COI-5P")
a = ap.parse_args()
con = duckdb.connect()
cols = {c.lower(): c for c in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{a.package}')").fetchdf()["column_name"]}
bin_col = cols.get("bin_uri") or cols.get("bin")
marker_col = cols.get("marker_code") or cols.get("markercode")
seq_col = cols.get("nuc") or cols.get("nucleotides")
genus_col = cols["genus"]
where = [f'"{bin_col}" IS NOT NULL', f'"{bin_col}" <> \'\'', f'"{genus_col}" IS NOT NULL', f'"{genus_col}" <> \'\'',
         f'"{seq_col}" IS NOT NULL']
if marker_col:
    where.append(f"\"{marker_col}\" = '{a.marker}'")
rows = con.execute(f"""
    SELECT "{genus_col}" AS genus, COUNT(DISTINCT "{bin_col}") AS n_units, COUNT(*) AS n_records
    FROM read_parquet('{a.package}') WHERE {' AND '.join(where)}
    GROUP BY 1 ORDER BY 2 DESC""").fetchall()
with open(a.out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["genus", "n_units", "n_records"])
    w.writerows(rows)
print(f"{len(rows)} genera, {sum(r[1] for r in rows)} BINs, largest {rows[0][0]} with {rows[0][1]}")
