"""Ties the files of a finished run to its manifest: the checksums of all that ``score_trees.py`` reads (#157 to #159).

    python data/validation/scripts/run_files.py OUTDIR MANIFEST > data/builds/<build>/run_files.json

A manifest names the settings, the records and the seeds of a build, but not its results, and two builds can have the
same seeds. Run this when a build has ended, before anything else is done in its folder, and commit the result.
``score_trees.py --run-files`` then checks the folder against it; without it no verdict is official. Only reads.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scoring_inventory import sha256  # noqa: E402

READ = ("grafted.tre", "timegraft.tre", "units_placed.tsv", "provenance.tsv", "genera/singles.tsv",
        "units/representatives.tsv", "units/screened_representatives.tsv", "backbone/backbone.tre",
        "backbone/node_ages.tsv", "replicates/seeds.tsv", "replicates/draws/backbone.tsv",
        "replicates/backbone/*.tre", "replicates/genus/shard_*.tsv.gz")


def run_files(out: Path, manifest: Path) -> dict:
    """The checksum of the manifest and of every file of the run that is there."""
    found = sorted(path for pattern in READ for path in out.glob(pattern))
    return {"manifest_sha256": sha256(manifest), "files": {str(p.relative_to(out)): sha256(p) for p in found}}


if __name__ == "__main__":
    if len(sys.argv) != 3 or not (Path(sys.argv[1]) / "grafted.tre").is_file() or not Path(sys.argv[2]).is_file():
        sys.exit("usage: run_files.py OUTDIR MANIFEST, of a finished run")
    json.dump(run_files(Path(sys.argv[1]), Path(sys.argv[2])), sys.stdout, indent=2)
    print()
