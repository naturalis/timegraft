"""The state of a build that outlives each attempt (#152; review of PR 244): its identity, its starting cache
and the log of its attempts. Called by run_build.sh; every command exits 2 with a message on a mismatch.

    python build_state.py check-cache CACHE [SHA256]          facts of a cache (JSON); exit 2 if it is not a
                                                               JSON object, or if SHA256 is given and differs
    python build_state.py identity STATE PACKAGE CACHE OTOL CONFIG...
                                                               the identity of the build: write it to
                                                               STATE/identity.json if it is not there, else
                                                               compare and exit 2 on any difference
    python build_state.py records STATE RECORDS DROPPED.tsv [KEPT]
                                                               with KEPT (after a complete ingest): pin the
                                                               checksums of the records and of the list of
                                                               records left out, and the counts, which must add
                                                               up to KEPT; without it (a resume): check both
                                                               files and exit 2 on any difference
    python build_state.py sort-records UNSORTED SORTED KEPT DROPPED.tsv
                                                               the record table sorted, as logical records (a
                                                               quoted field may hold a tab or a newline):
                                                               the header must be the converter's, every
                                                               record must have its ten fields, and there must
                                                               be exactly KEPT records (the ingest's count);
                                                               records whose sequence holds a letter that is
                                                               not a nucleotide code (IUPAC, or a gap) are left
                                                               out and listed in DROPPED.tsv (always written,
                                                               only its header if none); SORTED is written
                                                               only if all of that holds
    python build_state.py attempt STATE WORK start|end [EXIT]  append to STATE/attempts.jsonl: when, WORK, the
                                                               cache at that moment, and at the end the exit
                                                               status and WORK/run.json

The identity holds the commit, the tag's commit, the package, the source cache, the OToL files (or the
backbone file of the toy) and the overlays, each with its SHA-256. The starting cache is kept as
STATE/cache_start.json.gz, so the answers the build started from can be recovered after the build has added
to its copy.
"""
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def die(message: str) -> None:
    print(f"refusing: {message}", file=sys.stderr)
    sys.exit(2)


def cache_facts(path: Path, expected: str | None = None) -> dict:
    if not path.is_file():
        die(f"cache {path} not found")
    try:
        data = json.loads(path.read_bytes())
    except (ValueError, UnicodeDecodeError) as e:
        die(f"cache {path} is not valid JSON ({e})")
    if not isinstance(data, dict):
        die(f"cache {path} is not a JSON object")
    digest = sha256(path)
    if expected and digest != expected:
        die(f"cache {path} has sha256 {digest}, expected {expected}")
    return {"path": str(path), "sha256": digest, "entries": len(data), "bytes": path.stat().st_size}


RECORD_COLUMNS = ["record_id", "unit_id", "genus", "family", "order", "class", "phylum", "species", "country",
                  "sequence"]  # timegraft.bcdm.OUT_COLUMNS at gate-1


NUCLEOTIDES = set("ACGTURYKMSWBDHVN-.")  # IUPAC codes and gaps; MAFFT refuses anything else (#152: 'I')


DROPPED_COLUMNS = ["record_id", "unit_id", "genus", "phylum", "letters"]


def read_dropped(path: Path) -> list[list[str]]:
    """The logical rows of the list of left-out records (``dropped_records.tsv``), which must exist, with its
    header and five fields a row; read with the csv module, as it was written, so that a quoted field (a
    newline in an identifier, say) is one field of one row."""
    csv.field_size_limit(sys.maxsize)
    if not path.is_file():
        die(f"{path} not found: the list of records left out is part of the build's records")
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        if next(reader, None) != DROPPED_COLUMNS:
            die(f"{path}: header is not {DROPPED_COLUMNS}")
        rows = list(reader)
    for i, row in enumerate(rows, 2):
        if len(row) != len(DROPPED_COLUMNS):
            die(f"{path}, row {i}: {len(row)} fields, not {len(DROPPED_COLUMNS)}")
    return rows


def count_records(path: Path) -> int:
    """The number of logical records in a record table, after checking its header and fields."""
    csv.field_size_limit(sys.maxsize)
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        if next(reader, None) != RECORD_COLUMNS:
            die(f"{path}: header is not {RECORD_COLUMNS}")
        n = 0
        for row in reader:
            if len(row) != len(RECORD_COLUMNS):
                die(f"{path}, line {reader.line_num}: {len(row)} fields, not {len(RECORD_COLUMNS)}")
            n += 1
    return n


def file_facts(path: Path) -> dict:
    return {"path": str(path), "sha256": sha256(path), "bytes": path.stat().st_size}


def records_state(records: Path, dropped: Path) -> dict:
    if not records.is_file():
        die(f"{records} not found")
    return {"records": file_facts(records),
            "dropped_records": dict(file_facts(dropped) if dropped.is_file() else {}, count=len(read_dropped(dropped)))}


def sort_records(unsorted: Path, target: Path, kept: int, dropped: Path) -> dict:
    """Sort the ingest's table by its records' fields (bytewise, UTF-8), checking it on the way; leave out the
    records whose sequence is not nucleotide codes, listing them in ``dropped`` (always written, with only its
    header when none is left out); write the rest with the converter's own dialect to a temporary file and
    rename it to ``target`` only at the end."""
    csv.field_size_limit(sys.maxsize)
    if not unsorted.is_file():
        die(f"{unsorted} not found")
    with open(unsorted, newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if header != RECORD_COLUMNS:
            die(f"{unsorted}: header {header} is not {RECORD_COLUMNS}")
        records = []
        for row in reader:
            if len(row) != len(RECORD_COLUMNS):
                die(f"{unsorted}, line {reader.line_num}: {len(row)} fields, not {len(RECORD_COLUMNS)}")
            records.append(row)
        physical = reader.line_num
    if len(records) != kept:
        die(f"{unsorted}: {len(records)} records, but the ingest reported kept={kept}")
    seq = RECORD_COLUMNS.index("sequence")
    bad = [row for row in records if not set(row[seq].upper()) <= NUCLEOTIDES]
    if bad:
        records = [row for row in records if set(row[seq].upper()) <= NUCLEOTIDES]
    records.sort(key=lambda row: [f.encode("utf-8") for f in row])
    bad.sort(key=lambda row: [f.encode("utf-8") for f in row])
    with open(dropped, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(DROPPED_COLUMNS)
        for row in bad:
            letters = "".join(sorted(set(row[seq].upper()) - NUCLEOTIDES))
            writer.writerow([row[0], row[1], row[2], row[RECORD_COLUMNS.index("phylum")], letters])
    tmp = target.with_name(target.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(RECORD_COLUMNS)
        writer.writerows(records)
    tmp.rename(target)
    return {"ingest_kept": kept, "records": len(records), "dropped_not_nucleotides": len(bad), "physical_lines": physical,
            "extra_physical_lines": physical - 1 - len(records) - len(bad)}


def merge(a: dict, b: dict) -> dict:
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


def git(*args: str) -> str:
    return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout.strip()


def identity(package: Path, cache: Path | None, otol: Path | None, configs: list[Path]) -> dict:
    cfg: dict = {}
    for c in configs:
        cfg = merge(cfg, yaml.safe_load(c.read_text()) or {})
    bb = cfg.get("backbone_build") or {}
    if bb.get("enabled"):
        names = [f"{bb.get('synthesis')}/labelled_supertree.tre", f"{bb.get('taxonomy')}/taxonomy.tsv",
                 f"{bb.get('synthesis')}/annotations.json"]
        for n in names:  # all three must be in place, so that no download changes them between attempts
            if not otol or not (otol / n).is_file() or (otol / n).stat().st_size == 0:
                die(f"OToL file {n} missing or empty in {otol}")
        files = {n: sha256(otol / n) for n in names}
        backbone = {"otol": {"synthesis": bb.get("synthesis"), "taxonomy": bb.get("taxonomy"), "files": files}}
    else:
        backbone = {"file": cfg.get("backbone"), "sha256": sha256(Path(cfg["backbone"]))}
    return {
        "commit": git("rev-parse", "HEAD"),
        "tag_commit": git("rev-list", "-n", "1", "gate-1"),
        "package": {"path": str(package), "sha256": sha256(package), "bytes": package.stat().st_size},
        "cache_source": cache_facts(cache) if cache else None,
        "backbone": backbone,
        "overlays": [{"path": str(c), "sha256": sha256(c)} for c in configs],
    }


def main(argv: list[str]) -> None:
    cmd, args = argv[0], argv[1:]
    if cmd == "check-cache":
        print(json.dumps(cache_facts(Path(args[0]), args[1] if len(args) > 1 and args[1] else None)))
    elif cmd == "identity":
        state, package, cache, otol, configs = Path(args[0]), Path(args[1]), args[2], args[3], args[4:]
        now = identity(package, Path(cache) if cache else None, Path(otol) if otol else None,
                       [Path(c) for c in configs])
        target = state / "identity.json"
        if not target.exists():
            state.mkdir(parents=True, exist_ok=True)
            target.write_text(json.dumps(now, indent=2) + "\n")
            if cache:
                with open(cache, "rb") as src, gzip.open(state / "cache_start.json.gz", "wb") as dst:
                    shutil.copyfileobj(src, dst)
            print(f"identity recorded in {target}")
            return
        before = json.loads(target.read_text())
        diff = [k for k in now if now[k] != before.get(k)]
        if diff:
            for k in diff:
                print(f"{k}: recorded {json.dumps(before.get(k))}\n{k}: now      {json.dumps(now[k])}", file=sys.stderr)
            die(f"the build's identity changed since its first attempt ({', '.join(diff)})")
        if cache:   # the snapshot of the starting cache, recreated from the source if an attempt broke it off
            snap = state / "cache_start.json.gz"
            try:
                with gzip.open(snap, "rb") as fh:
                    ok = hashlib.sha256(fh.read()).hexdigest() == before["cache_source"]["sha256"]
            except (OSError, EOFError):
                ok = False
            if not ok:
                with open(cache, "rb") as src, gzip.open(snap, "wb") as dst:
                    shutil.copyfileobj(src, dst)
                print(f"cache snapshot recreated from {cache}")
        print("identity unchanged")
    elif cmd == "records":
        # records STATE RECORDS DROPPED [KEPT]: at the first attempt (with the ingest's KEPT count) pin the sorted
        # records, the list of records left out and their counts, which must add up to KEPT; at a later attempt
        # (without KEPT) refuse any difference in either file.
        state, records, dropped = Path(args[0]), Path(args[1]), Path(args[2])
        kept = int(args[3]) if len(args) > 3 else None
        target = state / "records.json"
        now = records_state(records, dropped)
        if not target.exists():
            if kept is None:
                die(f"{target} is missing: no first attempt recorded the records")
            retained, left_out = count_records(records), now["dropped_records"]["count"]
            if retained + left_out != kept:
                die(f"{retained} records kept and {left_out} left out, but the ingest kept {kept}")
            now["counts"] = {"ingest_kept": kept, "retained": retained, "dropped_not_nucleotides": left_out}
            target.write_text(json.dumps(now, indent=2) + "\n")
            print(f"records recorded in {target}: {json.dumps(now['counts'])}")
            return
        before = json.loads(target.read_text())
        for key in ("records", "dropped_records"):
            if before.get(key) != now[key]:
                die(f"{now[key]['path'] if 'path' in now[key] else key} differs from the {key} of the first attempt ({target})")
        counts = before.get("counts") or {}
        if counts.get("retained", -1) + counts.get("dropped_not_nucleotides", -1) != counts.get("ingest_kept"):
            die(f"{target}: the recorded counts do not add up ({counts})")
        if kept is not None and kept != counts["ingest_kept"]:
            die(f"the ingest kept {kept} records, the first attempt {counts['ingest_kept']}")
        print("records unchanged")
    elif cmd == "sort-records":
        print(json.dumps(sort_records(Path(args[0]), Path(args[1]), int(args[2]), Path(args[3]))))
    elif cmd == "attempt":
        state, work, phase = Path(args[0]), Path(args[1]), args[2]
        cfg_cache = Path("resources/api_cache.json")
        entry = {"phase": phase, "time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "work": str(work),
                 "cache": cache_facts(cfg_cache) if cfg_cache.exists() else None}
        if phase == "end":
            entry["exit"] = int(args[3])
            run = work / "run.json"
            entry["monitor"] = json.loads(run.read_text()) if run.is_file() else None
        with open(state / "attempts.jsonl", "a") as fh:
            fh.write(json.dumps(entry) + "\n")
    else:
        die(f"unknown command {cmd}")


if __name__ == "__main__":
    main(sys.argv[1:])
