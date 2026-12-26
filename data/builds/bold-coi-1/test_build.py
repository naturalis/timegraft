"""Tests of build 1's genus report, state and manifest (run with pytest from the repository root).

The launcher itself is tested end to end by test_launcher.sh (toy runs: a complete build, an interrupted and
resumed one, and every refusal)."""
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write(path: Path, header: list[str], rows: list[list]):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header] + rows) + "\n")


def build_outputs(tmp_path: Path) -> tuple[Path, Path]:
    records = tmp_path / "records.tsv"
    write(records, ["record_id", "unit_id", "genus", "sequence"],
          [["r1", "U1", "Built", "A"], ["r2", "U2", "Rejected", "A"], ["r3", "U3", "Screened", "A"],
           ["r4", "U4", "Missing", "A"], ["r5", "U5", "Pruned", "A"], ["r6", "U6", "Lost", "A"],
           ["r7", "U7", "Conflict", "A"], ["r8", "U1", "Minority", "A"], ["r9", "U9", "Vanished", "A"]])
    out = tmp_path / "out"
    write(out / "units" / "representatives.tsv", ["unit_id", "genus"],
          [["U1", "Built"], ["U3", "Screened"], ["U4", "Missing"], ["U5", "Pruned"], ["U6", "Lost"]])
    write(out / "units" / "screened_representatives.tsv", ["unit_id", "genus"],
          [["U1", "Built"], ["U4", "Missing"], ["U5", "Pruned"], ["U6", "Lost"]])
    write(out / "units" / "rejected.tsv", ["record_id", "unit_id", "genus", "reason"], [["r2", "U2", "Rejected", "too_short"]])
    write(out / "units" / "unassigned.tsv", ["unit_id", "reason", "genera"], [["U7", "conflicting_genera", "Conflict,Other"]])
    write(out / "units" / "screened_unassigned.tsv", ["unit_id", "reason", "genera"], [["U3", "other_genus_closer", "Screened"]])
    write(out / "genera" / "missing_from_backbone.tsv", ["genus", "n_units"], [["Missing", 1]])
    write(out / "provenance.tsv", ["genus", "status"], [["Built", "subtree"], ["Pruned", "pruned"]])
    return records, out


def test_every_genus_gets_a_reason_from_evidence(tmp_path):
    records, out = build_outputs(tmp_path)
    table = {r["genus"]: (r["built"], r["reason"]) for r in load("genera_report").report(records, out)}
    assert table == {
        "Built": ("yes", "subtree"),
        "Rejected": ("no", "no_unit: rejected too_short (1)"),
        "Conflict": ("no", "no_unit: conflicting_genera (1)"),
        "Minority": ("no", "no_unit: assigned to another genus by majority (1)"),
        "Screened": ("no", "screened_out: other_genus_closer (1)"),
        "Missing": ("no", "not_in_backbone"),
        "Pruned": ("no", "pruned"),
        "Lost": ("no", "unaccounted"),      # past every step, but no status in provenance.tsv
        "Vanished": ("no", "unaccounted"),  # its unit is in no table at all
    }


def test_a_unit_needs_every_record_rejected(tmp_path):
    """The case of review 6507494765: two records of one unit, only one rejected."""
    records = tmp_path / "records.tsv"
    write(records, ["record_id", "unit_id", "genus", "sequence"], [["r1", "U1", "GenusA", "A"], ["r2", "U1", "GenusA", "A"]])
    out = tmp_path / "out"
    for name, cols in load("genera_report").TABLES.items():
        write(out / name, list(cols), [])
    write(out / "units" / "rejected.tsv", ["record_id", "unit_id", "genus", "reason"], [["r1", "U1", "GenusA", "too_short"]])
    report = load("genera_report")
    assert [r["reason"] for r in report.report(records, out)] == ["unaccounted"]
    assert report.main([str(records), str(out), str(tmp_path / "g.tsv")]) == 1
    write(out / "units" / "rejected.tsv", ["record_id", "unit_id", "genus", "reason"],
          [["r1", "U1", "GenusA", "too_short"], ["r2", "U1", "GenusA", "stop_codon"]])
    assert [r["reason"] for r in report.report(records, out)] == ["no_unit: rejected too_short (1); rejected stop_codon (1)"] \
        or [r["reason"] for r in report.report(records, out)] == ["no_unit: rejected stop_codon (1); rejected too_short (1)"]
    write(out / "units" / "rejected.tsv", ["record_id", "unit_id", "genus", "reason"],
          [["r1", "U1", "GenusA", "too_short"], ["r2", "U1", "GenusA", ""]])
    assert [r["reason"] for r in report.report(records, out)] == ["unaccounted"]  # a blank reason explains nothing


def test_blank_status_explains_nothing(tmp_path):
    records, out = build_outputs(tmp_path)
    (out / "provenance.tsv").write_text("genus\tstatus\nBuilt\t\nPruned\tpruned\n")
    table = {r["genus"]: r["reason"] for r in load("genera_report").report(records, out)}
    assert table["Built"] == "unaccounted"


def test_unaccounted_genera_fail_the_report(tmp_path):
    records, out = build_outputs(tmp_path)
    report = load("genera_report")
    assert report.main([str(records), str(out), str(tmp_path / "g.tsv")]) == 1
    lines = (tmp_path / "g.tsv").read_text().splitlines()
    assert lines[0] == "genus\tbuilt\treason\trecords\tunits" and len(lines) == 10
    (out / "provenance.tsv").write_text("genus\tstatus\nBuilt\tsubtree\nPruned\tpruned\nLost\tsingle_unit\n")
    (out / "units" / "unassigned.tsv").write_text("unit_id\treason\tgenera\nU7\tconflicting_genera\t\nU9\tno_genus\t\n")
    assert report.main([str(records), str(out), str(tmp_path / "g.tsv")]) == 0


def test_screened_out_needs_every_unit_in_the_screening_table(tmp_path):
    records, out = build_outputs(tmp_path)
    (out / "units" / "screened_unassigned.tsv").write_text("unit_id\treason\tgenera\n")
    table = {r["genus"]: r["reason"] for r in load("genera_report").report(records, out)}
    assert table["Screened"] == "unaccounted"


@pytest.mark.parametrize("damage", ["no_outdir", "no_records", "missing_table", "missing_column", "truncated",
                                    "empty_table"])
def test_incomplete_evidence_stops_the_report(tmp_path, damage, capsys):
    records, out = build_outputs(tmp_path)
    if damage == "no_outdir":
        out = tmp_path / "nowhere"
    elif damage == "no_records":
        records = tmp_path / "none.tsv"
    elif damage == "missing_table":
        (out / "units" / "screened_representatives.tsv").unlink()
    elif damage == "missing_column":
        (out / "provenance.tsv").write_text("genus\nBuilt\n")
    elif damage == "truncated":
        with open(out / "units" / "representatives.tsv", "a") as fh:
            fh.write("U8\n")
    elif damage == "empty_table":
        (out / "units" / "rejected.tsv").write_text("")
    assert load("genera_report").main([str(records), str(out), str(tmp_path / "g.tsv")]) == 2
    assert "incomplete evidence" in capsys.readouterr().err


def test_a_records_table_without_genera_stops_the_report(tmp_path):
    records, out = build_outputs(tmp_path)
    records.write_text("record_id\tunit_id\tgenus\tsequence\n")
    assert load("genera_report").main([str(records), str(out), str(tmp_path / "g.tsv")]) == 2


def run_state(*args, cwd=None):
    return subprocess.run([sys.executable, str(HERE.resolve() / "build_state.py"), *map(str, args)],
                          capture_output=True, text=True, cwd=cwd)


def test_cache_must_parse_and_match_its_checksum(tmp_path):
    good = tmp_path / "c.json"
    good.write_text('{"a": 1}')
    facts = json.loads(run_state("check-cache", good).stdout)
    assert facts["entries"] == 1
    assert run_state("check-cache", good, facts["sha256"]).returncode == 0
    assert run_state("check-cache", good, "0" * 64).returncode == 2
    (tmp_path / "bad.json").write_text('{"a": 1')
    assert run_state("check-cache", tmp_path / "bad.json").returncode == 2
    (tmp_path / "list.json").write_text("[1]")
    assert run_state("check-cache", tmp_path / "list.json").returncode == 2


def test_identity_is_recorded_once_and_checked_after(tmp_path):
    repo = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip())
    package, cache, config = tmp_path / "p.tsv", tmp_path / "c.json", tmp_path / "c.yaml"
    package.write_text("a\n")
    cache.write_text('{"a": 1}')
    config.write_text(f"backbone: {repo}/tests/data/toy/backbone.tre\n")
    state = tmp_path / "state"
    assert run_state("identity", state, package, cache, "", config, cwd=repo).returncode == 0
    assert (state / "cache_start.json.gz").is_file()
    assert run_state("identity", state, package, cache, "", config, cwd=repo).returncode == 0
    package.write_text("b\n")   # another package on resume
    r = run_state("identity", state, package, cache, "", config, cwd=repo)
    assert r.returncode == 2 and "package" in r.stderr
    package.write_text("a\n")
    cache.write_text('{"a": 2}')  # another source cache on resume
    r = run_state("identity", state, package, cache, "", config, cwd=repo)
    assert r.returncode == 2 and "cache_source" in r.stderr


def write_records(path: Path, rows: list[list[str]], header: list[str]):
    import csv
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def test_records_and_dropped_list_are_pinned_together(tmp_path):
    bs = load("build_state")
    state, records, dropped = tmp_path / "state", tmp_path / "records.tsv", tmp_path / "dropped.tsv"
    state.mkdir()
    write_records(records, [["r1", "U1", "G", "", "", "", "Arthropoda", "", "", "ACGT"]], bs.RECORD_COLUMNS)
    write_records(dropped, [["bad\nid", "U1", "G", "Arthropoda", "I"]], bs.DROPPED_COLUMNS)
    assert run_state("records", state, records, dropped).returncode == 2           # no first attempt
    assert run_state("records", state, records, dropped, 3).returncode == 2        # 1 + 1 is not 3
    r = run_state("records", state, records, dropped, 2)
    assert r.returncode == 0, r.stderr
    pinned = json.loads((state / "records.json").read_text())
    assert pinned["counts"] == {"ingest_kept": 2, "retained": 1, "dropped_not_nucleotides": 1}
    assert pinned["dropped_records"]["count"] == 1                                 # a quoted newline is one row
    assert run_state("records", state, records, dropped).returncode == 0           # resume
    saved = dropped.read_bytes()
    dropped.unlink()
    r = run_state("records", state, records, dropped)
    assert r.returncode == 2 and "not found" in r.stderr                         # list missing on resume
    write_records(dropped, [], bs.DROPPED_COLUMNS)
    assert run_state("records", state, records, dropped).returncode == 2           # list edited on resume
    dropped.write_bytes(saved)
    records.write_text(records.read_text() + "r2\tU2\tG\t\t\t\t\t\t\tACGT\n")
    r = run_state("records", state, records, dropped)
    assert r.returncode == 2 and "differs" in r.stderr                           # records edited on resume


def test_manifest_lists_dropped_records_only_as_pinned(tmp_path):
    bs, mf = load("build_state"), load("manifest")
    state, records, dropped = tmp_path / "state", tmp_path / "records.tsv", tmp_path / "state" / "dropped_records.tsv"
    state.mkdir()
    write_records(records, [], bs.RECORD_COLUMNS)
    write_records(dropped, [["bad", "U1", "G", "Arthropoda", 'I"\nI']], bs.DROPPED_COLUMNS)
    assert run_state("records", state, records, dropped, 1).returncode == 0
    pinned = json.loads((state / "records.json").read_text())
    doc = mf.dropped_records(dropped, pinned)
    assert doc["count"] == 1 and doc["record_ids"] == ["bad"]
    with pytest.raises(SystemExit):
        mf.dropped_records(dropped, {"records": pinned["records"]})              # nothing pinned
    dropped.write_text(dropped.read_text() + "x\tU\tG\tP\tI\n")
    with pytest.raises(SystemExit):
        mf.dropped_records(dropped, pinned)                                      # edited after pinning
    dropped.unlink()
    with pytest.raises(SystemExit):
        mf.dropped_records(dropped, pinned)                                      # missing


def test_manifest_keeps_every_attempt(tmp_path):
    records, out = build_outputs(tmp_path)
    state, work = tmp_path / "state", tmp_path / "work2"
    state.mkdir()
    work.mkdir()
    (state / "identity.json").write_text(json.dumps({
        "commit": "c0", "tag_commit": subprocess.run(["git", "rev-list", "-n", "1", "gate-1"], capture_output=True,
                                                      text=True).stdout.strip(),
        "package": {"path": "/x/BOLD_Public.30-Oct-2026.parquet", "sha256": "p", "bytes": 1},
        "cache_source": {"entries": 3, "sha256": "s"}, "backbone": {"file": "b"}, "overlays": []}))
    (state / "dropped_records.tsv").write_text("record_id\tunit_id\tgenus\tphylum\tletters\n")
    (state / "records.json").write_text(json.dumps({"records": {"sha256": "r"}, "dropped_records": {
        "sha256": load("build_state").sha256(state / "dropped_records.tsv"), "count": 0}}))
    lines = [{"phase": "start", "time": "t1", "work": "w1", "cache": {"entries": 3}},
             {"phase": "start", "time": "t2", "work": "w2", "cache": {"entries": 5}},
             {"phase": "end", "time": "t3", "work": "w2", "cache": {"entries": 9}, "exit": 1,
              "monitor": {"seconds": 100.0, "peak_rss_mb": 50}},
             {"phase": "start", "time": "t4", "work": "w3", "cache": {"entries": 9}},
             {"phase": "end", "time": "t5", "work": "w3", "cache": {"entries": 12}, "exit": 0,
              "monitor": {"seconds": 20.0, "peak_rss_mb": 80}}]
    (state / "attempts.jsonl").write_text("".join(json.dumps(x) + "\n" for x in lines))
    (work / "genera.txt").write_text("genera\t9\nbuilt\t1\n")
    config = tmp_path / "c.yaml"
    config.write_text("replicates: {n: 100, seed: 1}\nbackbone_build: {enabled: true, col: {release: 316691}, "
                      f"cache: {tmp_path}/cache.json}}\n")
    (tmp_path / "cache.json").write_text('{"a": 1, "b": 2}')
    doc = load("manifest").manifest(work, out, state, [config])
    runs = doc["run"]["attempts"]
    assert [r["status"] for r in runs] == ["interrupted", "failed", "completed"]
    assert [r["cache_before"]["entries"] for r in runs] == [3, 5, 9]
    assert doc["run"]["build_seconds_summed"] == 120.0 and doc["run"]["peak_rss_mb_max"] == 80
    assert doc["calibration"]["cache_source"]["entries"] == 3
    assert doc["calibration"]["cache_end"]["entries"] == 2
    assert doc["inputs"]["bold_package"]["date"] == "30-Oct-2026"
    assert doc["code"]["commit_at_first_attempt"] == "c0"
    assert doc["run"]["genera"] == {"genera": 9, "built": 1}


def test_identity_needs_the_otol_files_and_repairs_the_snapshot(tmp_path):
    repo = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip())
    package, cache, config, otol = tmp_path / "p.tsv", tmp_path / "c.json", tmp_path / "c.yaml", tmp_path / "otol"
    package.write_text("a\n")
    cache.write_text('{"a": 1}')
    config.write_text("backbone_build: {enabled: true, synthesis: s1, taxonomy: t1}\n")
    (otol / "s1").mkdir(parents=True)
    (otol / "t1").mkdir()
    (otol / "s1" / "labelled_supertree.tre").write_text("(a);")
    (otol / "t1" / "taxonomy.tsv").write_text("x")
    (otol / "s1" / "annotations.json").write_text("")
    state = tmp_path / "state"
    r = run_state("identity", state, package, cache, otol, config, cwd=repo)
    assert r.returncode == 2 and "annotations.json missing or empty" in r.stderr
    (otol / "s1" / "annotations.json").write_text("{}")
    assert run_state("identity", state, package, cache, otol, config, cwd=repo).returncode == 0
    (state / "cache_start.json.gz").write_bytes(b"\x1f\x8b broken")
    r = run_state("identity", state, package, cache, otol, config, cwd=repo)
    assert r.returncode == 0 and "snapshot recreated" in r.stdout
    import gzip
    assert gzip.decompress((state / "cache_start.json.gz").read_bytes()) == cache.read_bytes()


def test_sort_records_checks_and_sorts_logical_records(tmp_path):
    import csv
    head = load("build_state").RECORD_COLUMNS
    unsorted = tmp_path / "u.tsv"
    rows = [["r2", "U2", "G", "", "", "", "", 'two\nlines', "PT", "ACGT"],
            ["r1", "U1", "G", "", "", "", "", "tab\there", "", "ACGT"],
            ["r3", "U3", "G", "", "", "", "", "", "", "ACGT"]]
    with open(unsorted, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    target = tmp_path / "s.tsv"
    r = run_state("sort-records", unsorted, target, 3, tmp_path / "d0.tsv")
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "d0.tsv").read_text() == "record_id\tunit_id\tgenus\tphylum\tletters\n"  # header only
    facts = json.loads(r.stdout)
    assert facts["records"] == 3 and facts["extra_physical_lines"] == 1 and facts["dropped_not_nucleotides"] == 0
    back = list(csv.reader(open(target, newline=""), delimiter="\t"))
    assert back[0] == head and back[1:] == sorted(rows)
    assert run_state("sort-records", unsorted, tmp_path / "t.tsv", 4, tmp_path / "d1.tsv").returncode == 2   # not the kept count
    assert not (tmp_path / "t.tsv").exists()
    with open(unsorted, "a") as fh:
        fh.write("short\trow\n")
    assert run_state("sort-records", unsorted, tmp_path / "t.tsv", 4, tmp_path / "d1.tsv").returncode == 2   # wrong number of fields
    assert not (tmp_path / "t.tsv").exists()
    assert run_state("sort-records", tmp_path / "none.tsv", tmp_path / "t.tsv", 1, tmp_path / "d1.tsv").returncode == 2
    (tmp_path / "h.tsv").write_text("record_id\tunit_id\n")
    assert run_state("sort-records", tmp_path / "h.tsv", tmp_path / "t.tsv", 0, tmp_path / "d1.tsv").returncode == 2  # not the header
    assert not (tmp_path / "t.tsv").exists()


def test_sort_records_leaves_out_sequences_that_are_not_nucleotides(tmp_path):
    import csv
    head = load("build_state").RECORD_COLUMNS
    unsorted = tmp_path / "u.tsv"
    rows = [["r1", "U1", "G", "", "", "", "Arthropoda", "", "", "ACGTNRY-"],
            ["r2", "U1", "G", "", "", "", "Arthropoda", "", "", "ACGIT"],
            ["r3", "U2", "H", "", "", "", "Mollusca", "", "", "acgt"]]
    with open(unsorted, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    target, dropped = tmp_path / "s.tsv", tmp_path / "d.tsv"
    r = run_state("sort-records", unsorted, target, 3, dropped)
    assert r.returncode == 0, r.stderr
    assert json.loads(r.stdout)["dropped_not_nucleotides"] == 1
    kept = list(csv.reader(open(target, newline=""), delimiter="\t"))
    assert [row[0] for row in kept[1:]] == ["r1", "r3"]
    assert dropped.read_text().splitlines() == ["record_id\tunit_id\tgenus\tphylum\tletters", "r2\tU1\tG\tArthropoda\tI"]
