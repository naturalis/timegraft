"""Representatives of the calibration genera (#83), for the screening benchmark of #55.

    PYTHONPATH=src python data/calibration/representatives.py data/calibration OUT

Reads records_*.tsv.gz, picks one medoid per BIN and decides its genus as the pipeline does
(``timegraft.units.representatives`` at its defaults), and writes OUT/representatives.tsv and OUT/records.tsv.gz
(all records, for the taxonomy of each representative), the two inputs of
``data/iberia/consistency/screening/benchmark.py``.
"""
import csv
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from timegraft.units import REPRESENTATIVE_COLUMNS, representatives  # noqa: E402

folder, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
records = []
for path in sorted(folder.glob("records_*.tsv.gz")):
    with gzip.open(path, "rt") as fh:
        records += list(csv.DictReader(fh, delimiter="\t"))
reps, unassigned = representatives(records)
with open(out / "representatives.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, REPRESENTATIVE_COLUMNS, delimiter="\t", extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(reps)
with gzip.open(out / "records.tsv.gz", "wt", newline="") as fh:
    w = csv.DictWriter(fh, list(records[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(records)
print(f"{len(records)} records, {len(reps)} representatives, {len(unassigned)} units without a genus")
