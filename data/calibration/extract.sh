#!/usr/bin/env bash
# Extract the COI-5P records of the calibration groups' genera (#83) from the BOLD data package.
#
#   bash data/calibration/extract.sh /path/to/BOLD_Public.30-Oct-2026.parquet
#
# Run from the repository root with the timegraft environment (needs duckdb). Uses the same data package as
# the tip mappings of #24, so that units and mappings agree. Writes data/calibration/records_<Phylum>.tsv.gz,
# at most 20 records per BIN (enough to choose a representative). Takes a few minutes on a laptop.
set -euo pipefail
parquet=$1
here=data/calibration
for phylum in Arthropoda Chordata; do
    PYTHONPATH=src python -m timegraft.bcdm "$parquet" "$here/records_$phylum.tsv" \
        --taxon "phylum=$phylum" --taxon "genus=@$here/genera_$phylum.txt" --max-per-unit 20
    gzip -f "$here/records_$phylum.tsv"
done
ls -l "$here"/records_*.tsv.gz
