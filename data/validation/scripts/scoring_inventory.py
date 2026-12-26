"""What the dated trees are scored from, with checksums: writes ``data/validation/inventory.tsv`` (#157 to #159).

    python data/validation/scripts/scoring_inventory.py [--check]

One row per dated tree of ``scoring.tsv``, with the SHA-256 of its tree, its mapping and its calibrations, and one per
COI candidate of ``split.tsv`` that is not in that table (``scored`` is ``no``), so that the table is not taken for the
whole of the declared split. Reads no run and computes no score. The file is committed: ``score_trees.py`` refuses
inputs that differ from it, and a verdict counts for Gate 2 only with it. ``--check`` compares and writes nothing.
"""

from __future__ import annotations

import csv
import hashlib
import sys
from pathlib import Path

COLUMNS = ("id", "part", "set", "scored", "phylum", "file", "schema", "unit_ma", "tree_sha256", "mapping_sha256",
           "calibrations_sha256", "bin_names_sha256", "note")


def sha256(path: Path) -> str:
    """The checksum of a file; empty if there is none."""
    if not path.is_file():
        return ""
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def reference(base: Path, row: dict[str, str]) -> dict[str, str]:
    """A row of ``scoring.tsv`` with the checksums of what it is scored from."""
    return {**{c: row[c] for c in ("id", "part", "set", "phylum", "file", "schema", "unit_ma")}, "scored": "yes",
            "tree_sha256": sha256(base / row["file"]),
            "mapping_sha256": sha256(base / f"mappings/{row['id']}.tsv"),
            "calibrations_sha256": sha256(base / f"calibrations/{row['id']}.tsv"),
            "bin_names_sha256": sha256(base / "bin_names.tsv"), "note": ""}


def inventory(base: Path) -> list[dict[str, str]]:
    out = [reference(base, row) for row in read(base / "scoring.tsv")]
    listed = {r["id"] for r in out}
    for row in read(base / "split.tsv"):
        if row["marker_test"] == "COI" and row["status"] != "dropped" and row["id"] not in listed:
            out.append({**dict.fromkeys(COLUMNS, ""), "id": row["id"], "set": row["set"], "scored": "no",
                        "phylum": row["phylum"], "note": f"no dated tree to score; {row['status']}"})
    return out


def main(argv: list[str]) -> int:
    base = Path(__file__).resolve().parents[1]
    found, path = inventory(base), base / "inventory.tsv"
    if "--check" in argv:
        same = path.is_file() and read(path) == found
        print(f"{path} {'is up to date' if same else 'differs from the files'}")
        return 0 if same else 1
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(found)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
