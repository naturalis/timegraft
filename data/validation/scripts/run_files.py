"""Ties the files of a finished run to its manifest: the checksums of all that ``score_trees.py`` reads (#157 to #159).

    python data/validation/scripts/run_files.py OUTDIR MANIFEST > data/builds/<build>/run_files.json

A manifest names the settings, the records and the seeds of a build, but not its results, and two builds can have the
same seeds. Run this when a build has ended, before anything else is done in its folder, and commit the result. A
backbone that the build was given (``backbone_build.enabled: false``) is listed by its place in the folder of the run,
or as ``configured backbone`` if it is outside it. ``score_trees.py --run-files`` then checks the folder against it;
without it no verdict is official. Only reads.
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


def backbone_of(out: Path, manifest: Path) -> Path:
    """The backbone the run was built on; a relative path is taken from the current folder, as the workflow does."""
    cfg = json.loads(manifest.read_text())["configuration"]["effective"]
    built = (cfg.get("backbone_build") or {}).get("enabled")
    return out / "backbone/backbone.tre" if built else Path(cfg["backbone"])


def run_files(out: Path, manifest: Path, backbone: Path) -> dict:
    """The checksum of the manifest, of every file of the run that is there, and of its backbone."""
    files = {str(p.relative_to(out)): sha256(p) for p in sorted(p for pattern in READ for p in out.glob(pattern))}
    if not backbone.is_file():
        raise SystemExit(f"no backbone {backbone}")
    place, folder = backbone.resolve(), out.resolve()
    files[str(place.relative_to(folder)) if place.is_relative_to(folder) else "configured backbone"] = sha256(backbone)
    return {"manifest_sha256": sha256(manifest), "files": files}


if __name__ == "__main__":
    if len(sys.argv) != 3 or not (Path(sys.argv[1]) / "grafted.tre").is_file() or not Path(sys.argv[2]).is_file():
        sys.exit("usage: run_files.py OUTDIR MANIFEST, of a finished run")
    run, of_build = Path(sys.argv[1]), Path(sys.argv[2])
    json.dump(run_files(run, of_build, backbone_of(run, of_build)), sys.stdout, indent=2)
    print()
