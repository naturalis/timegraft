"""The provenance manifest of a build (#152; milestone 1, comment of 22 December 2026).

    python data/builds/bold-coi-1/manifest.py WORK OUTDIR CONFIG.yaml [CONFIG.yaml ...] > manifest.json

Reads what run_build.sh left in WORK (``inputs.tsv``: role, path and SHA-256 of every input it recorded;
``start_cache.json`` facts; ``run.json`` from monitor.py; ``genera.txt``) and the build's output folder, and
writes one JSON document with:

- ``code``: the commit the build ran from, the tag it descends from and the commit of that tag, whether
  tracked files were modified, and the files changed since the tag;
- ``inputs``: the BOLD data package (file name, the date in its name, size and checksum), the record table cut
  from it, the OTT and synthesis releases and the checksums of their files, the Catalogue of Life release;
- ``calibration``: the TimeTree and ChecklistBank cache at the start and at the end (path, entries, checksum),
  the reference tree setting, and the table of crown ages;
- ``configuration``: the overlays with their checksums, the effective configuration as Snakemake merges them,
  and the seeds (run seed, number of replicates, checksum of ``replicates/seeds.tsv``);
- ``run``: wall time and peak memory, the host, the tool versions, and the genus counts of the report.
"""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import yaml

TAG = "gate-1"


def sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git(*args: str) -> str:
    return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout.strip()


def merge(a: dict, b: dict) -> dict:
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


def cache_facts(path: Path) -> dict:
    facts = {"path": str(path), "sha256": sha256(path), "entries": None}
    if path.is_file():
        try:
            facts["entries"] = len(json.loads(path.read_text()))
        except (ValueError, UnicodeDecodeError):
            facts["entries"] = "unreadable"
    return facts


def read_tsv(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:] if line]


def manifest(work: Path, out: Path, configs: list[Path]) -> dict:
    cfg: dict = {}
    for c in configs:
        cfg = merge(cfg, yaml.safe_load(c.read_text()) or {})
    inputs = {r["role"]: {"path": r["path"], "sha256": r["sha256"]} for r in read_tsv(work / "inputs.tsv")}
    package = inputs.get("bold_package")
    if package:
        name = Path(package["path"]).name
        date = re.search(r"\d{1,2}-[A-Za-z]{3}-\d{4}", name)
        package.update(file=name, date=date.group(0) if date else None,
                       bytes=Path(package["path"]).stat().st_size if Path(package["path"]).exists() else None)
    bb = cfg.get("backbone_build") or {}
    otol_dir = Path(bb.get("otol_dir", "resources/otol"))
    otol_files = {str(p): sha256(p) for p in sorted(otol_dir.rglob("*")) if p.is_file()} if otol_dir.exists() else {}
    tag_commit = git("rev-list", "-n", "1", TAG)
    head = git("rev-parse", "HEAD")
    reps = cfg.get("replicates") or {}
    run = json.loads((work / "run.json").read_text()) if (work / "run.json").is_file() else None
    genera = {}
    for line in (work / "genera.txt").read_text().splitlines() if (work / "genera.txt").is_file() else []:
        key, _, value = line.partition("\t")
        genera[key] = int(value) if value.isdigit() else value
    return {
        "build": "bold-coi-1",
        "code": {
            "commit": head,
            "tag": TAG,
            "tag_commit": tag_commit,
            "descends_from_tag": subprocess.run(["git", "merge-base", "--is-ancestor", tag_commit, head]).returncode == 0,
            "changed_since_tag": git("diff", "--name-only", tag_commit, head).splitlines(),
            "tracked_files_modified": bool(git("status", "--porcelain", "--untracked-files=no")),
        },
        "inputs": {
            "bold_package": package,
            "records": inputs.get("records"),
            "backbone": {"built": bool(bb.get("enabled")), "file": None if bb.get("enabled") else cfg.get("backbone")},
            "otol": {"synthesis": bb.get("synthesis"), "taxonomy": bb.get("taxonomy"), "files": otol_files}
            if bb.get("enabled") else None,
            "catalogue_of_life": {"checklistbank_dataset": (bb.get("col") or {}).get("release")},
        },
        "calibration": {
            "cache_start": json.loads((work / "start_cache.json").read_text()) if (work / "start_cache.json").is_file() else None,
            "cache_end": cache_facts(Path(bb.get("cache", "resources/api_cache.json"))),
            "reference_tree": (bb.get("reference") or {}).get("mode"),
            "crown_ages": {"path": cfg.get("crown_ages"),
                           "sha256": sha256(Path(cfg["crown_ages"])) if cfg.get("crown_ages") else None},
        },
        "configuration": {
            "overlays": [{"path": str(c), "sha256": sha256(c)} for c in configs],
            "effective": cfg,
            "seeds": {"run_seed": reps.get("seed"), "replicates": reps.get("n"),
                      "seeds_tsv_sha256": sha256(out / "replicates" / "seeds.tsv")},
        },
        "run": {"monitor": run, "host": inputs.get("host", {}).get("path"),
                "tools": (work / "tools.txt").read_text().splitlines() if (work / "tools.txt").is_file() else [],
                "genera": genera},
    }


def main(argv: list[str]) -> int:
    if len(argv) < 3:
        print("usage: manifest.py WORK OUTDIR CONFIG.yaml [CONFIG.yaml ...]", file=sys.stderr)
        return 2
    doc = manifest(Path(argv[0]), Path(argv[1]), [Path(c) for c in argv[2:]])
    json.dump(doc, sys.stdout, indent=2, sort_keys=False, default=str)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
