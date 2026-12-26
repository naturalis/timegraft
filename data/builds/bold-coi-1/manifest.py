"""The provenance manifest of a build (#152; milestone 1, comment of 22 December 2026).

    python data/builds/bold-coi-1/manifest.py WORK OUTDIR STATE CONFIG.yaml [CONFIG.yaml ...] > manifest.json

Reads the state folder of the build (STATE: ``identity.json``, ``records.json``, ``attempts.jsonl``, the
starting and final cache snapshots, ``assemble_001.json``; see build_state.py), what the last attempt left in
WORK (``tools.txt``, ``genera.txt``) and the build's output folder, and writes one JSON document with:

- ``code``: the commit the build ran from, the tag it descends from and the commit of that tag, whether
  tracked files were modified, and the files changed since the tag;
- ``inputs``: the BOLD data package (file name, the date in its name, size and checksum), the record table cut
  from it, the OTT and synthesis releases and the checksums of their files, the Catalogue of Life release;
- ``calibration``: the TimeTree and ChecklistBank cache at the start and at the end (path, entries, checksum),
  the reference tree setting, and the table of crown ages;
- ``configuration``: the overlays with their checksums, the effective configuration as Snakemake merges them,
  and the seeds (run seed, number of replicates, checksum of ``replicates/seeds.tsv``);
- ``run``: every attempt in order (start, end, exit status, wall time, peak memory, cache entries before and
  after), the build's wall time summed over attempts and the largest peak memory of any attempt, the cost of
  assembling one replicate from the parts, the tool versions, and the genus counts of the report.
"""
import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import yaml

TAG = "gate-1"
DROPPED_COLUMNS = ["record_id", "unit_id", "genus", "phylum", "letters"]  # build_state.py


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


def attempts(state: Path) -> list[dict]:
    """The attempts of the build in order, each from its start and end entries; an attempt without an end
    entry was interrupted (the launcher itself was stopped)."""
    runs: list[dict] = []
    path = state / "attempts.jsonl"
    for line in path.read_text().splitlines() if path.is_file() else []:
        e = json.loads(line)
        if e["phase"] == "start":
            runs.append({"work": e["work"], "started": e["time"], "cache_before": e["cache"], "ended": None,
                         "exit": None, "cache_after": None, "seconds": None, "peak_rss_mb": None})
        elif runs and runs[-1]["work"] == e["work"] and runs[-1]["ended"] is None:
            m = e.get("monitor") or {}
            runs[-1].update(ended=e["time"], exit=e["exit"], cache_after=e["cache"], seconds=m.get("seconds"),
                            peak_rss_mb=m.get("peak_rss_mb"))
    for r in runs:
        r["status"] = "interrupted" if r["ended"] is None else ("completed" if r["exit"] == 0 else "failed")
    return runs


def dropped_records(path: Path, records: dict | None) -> dict:
    """The records the sort left out because their sequence is not nucleotide codes: the list must be the one
    the first attempt pinned in ``records.json``, read as the csv it was written as; otherwise no manifest."""
    pinned = (records or {}).get("dropped_records")
    if not pinned:
        sys.exit(f"manifest refused: records.json pins no list of records left out")
    if not path.is_file() or sha256(path) != pinned["sha256"]:
        sys.exit(f"manifest refused: {path} is missing or differs from the list pinned in records.json")
    csv.field_size_limit(sys.maxsize)
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows or rows[0] != DROPPED_COLUMNS or any(len(r) != len(DROPPED_COLUMNS) for r in rows[1:]):
        sys.exit(f"manifest refused: {path} is not a list of records left out ({DROPPED_COLUMNS})")
    if len(rows) - 1 != pinned["count"]:
        sys.exit(f"manifest refused: {path} lists {len(rows) - 1} records, records.json {pinned['count']}")
    return {"path": str(path), "sha256": pinned["sha256"], "count": pinned["count"],
            "record_ids": [r[0] for r in rows[1:]]}


def snapshot(path: Path) -> dict | None:
    return {"path": str(path), "sha256": sha256(path)} if path.is_file() else None


def manifest(work: Path, out: Path, state: Path, configs: list[Path]) -> dict:
    cfg: dict = {}
    for c in configs:
        cfg = merge(cfg, yaml.safe_load(c.read_text()) or {})
    identity = json.loads((state / "identity.json").read_text())
    records = json.loads((state / "records.json").read_text()) if (state / "records.json").is_file() else None
    package = dict(identity["package"])
    name = Path(package["path"]).name
    date = re.search(r"\d{1,2}-[A-Za-z]{3}-\d{4}", name)
    package.update(file=name, date=date.group(0) if date else None)
    bb = cfg.get("backbone_build") or {}
    head = git("rev-parse", "HEAD")
    reps = cfg.get("replicates") or {}
    runs = attempts(state)
    timed = [r for r in runs if r["seconds"] is not None]
    genera = {}
    for line in (work / "genera.txt").read_text().splitlines() if (work / "genera.txt").is_file() else []:
        key, _, value = line.partition("\t")
        genera[key] = int(value) if value.isdigit() else value
    assemble = state / "assemble_001.json"
    return {
        "build": "bold-coi-1",
        "code": {
            "commit": head,
            "commit_at_first_attempt": identity["commit"],
            "tag": TAG,
            "tag_commit": identity["tag_commit"],
            "descends_from_tag": subprocess.run(["git", "merge-base", "--is-ancestor", identity["tag_commit"], head]).returncode == 0,
            "changed_since_tag": git("diff", "--name-only", identity["tag_commit"], head).splitlines(),
            "tracked_files_modified": bool(git("status", "--porcelain", "--untracked-files=no")),
        },
        "inputs": {
            "bold_package": package,
            "records": records,
            "phyla_kept": {"path": "data/builds/bold-coi-1/animal_phyla.txt",
                           "names": Path("data/builds/bold-coi-1/animal_phyla.txt").read_text().split()},
            "records_dropped_not_nucleotides": dropped_records(state / "dropped_records.tsv", records),
            "backbone": identity["backbone"],
            "catalogue_of_life": {"checklistbank_dataset": (bb.get("col") or {}).get("release")},
        },
        "calibration": {
            "cache_source": identity["cache_source"],
            "cache_start_snapshot": snapshot(state / "cache_start.json.gz"),
            "cache_end": cache_facts(Path(bb.get("cache", "resources/api_cache.json"))) if bb.get("enabled") else None,
            "cache_end_snapshot": snapshot(state / "cache_end.json.gz"),
            "reference_tree": (bb.get("reference") or {}).get("mode"),
            "crown_ages": {"path": cfg.get("crown_ages"),
                           "sha256": sha256(Path(cfg["crown_ages"])) if cfg.get("crown_ages") else None},
        },
        "configuration": {
            "overlays": identity["overlays"],
            "effective": cfg,
            "seeds": {"run_seed": reps.get("seed"), "replicates": reps.get("n"),
                      "seeds_tsv_sha256": sha256(out / "replicates" / "seeds.tsv")},
        },
        "run": {
            "attempts": runs,
            "build_seconds_summed": sum(r["seconds"] for r in timed) if timed else None,
            "build_seconds_definition": "wall time of the Snakemake run, summed over the attempts that ended "
                                        "(an interrupted attempt has no time recorded)",
            "peak_rss_mb_max": max((r["peak_rss_mb"] for r in timed if r["peak_rss_mb"] is not None), default=None),
            "assemble_one_replicate": json.loads(assemble.read_text()) if assemble.is_file() else None,
            "tools": (work / "tools.txt").read_text().splitlines() if (work / "tools.txt").is_file() else [],
            "genera": genera,
        },
    }


def main(argv: list[str]) -> int:
    if len(argv) < 4:
        print("usage: manifest.py WORK OUTDIR STATE CONFIG.yaml [CONFIG.yaml ...]", file=sys.stderr)
        return 2
    doc = manifest(Path(argv[0]), Path(argv[1]), Path(argv[2]), [Path(c) for c in argv[3:]])
    json.dump(doc, sys.stdout, indent=2, sort_keys=False, default=str)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
