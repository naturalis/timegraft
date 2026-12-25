"""Tests of the genus report and the manifest of build 1 (run with pytest from the repository root)."""
import importlib.util
import json
import subprocess
from pathlib import Path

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
           ["r7", "U7", "Conflict", "A"]])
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


def test_every_genus_gets_a_reason(tmp_path):
    records, out = build_outputs(tmp_path)
    table = {r["genus"]: (r["built"], r["reason"]) for r in load("genera_report").report(records, out)}
    assert table == {
        "Built": ("yes", "subtree"),
        "Rejected": ("no", "no_unit: too_short (1)"),
        "Conflict": ("no", "no_unit: conflicting_genera (1)"),
        "Screened": ("no", "screened_out: other_genus_closer (1)"),
        "Missing": ("no", "not_in_backbone"),
        "Pruned": ("no", "pruned"),
        "Lost": ("no", "unaccounted"),
    }


def test_unaccounted_genera_fail_the_report(tmp_path):
    records, out = build_outputs(tmp_path)
    report = load("genera_report")
    assert report.main([str(records), str(out), str(tmp_path / "g.tsv")]) == 1
    lines = (tmp_path / "g.tsv").read_text().splitlines()
    assert lines[0] == "genus\tbuilt\treason\trecords\tunits" and len(lines) == 8
    (out / "provenance.tsv").write_text("genus\tstatus\nBuilt\tsubtree\nPruned\tpruned\nLost\tsingle_unit\n")
    assert report.main([str(records), str(out), str(tmp_path / "g.tsv")]) == 0


def test_manifest_records_code_inputs_and_seeds(tmp_path):
    records, out = build_outputs(tmp_path)
    work = tmp_path / "work"
    work.mkdir()
    (work / "inputs.tsv").write_text(f"role\tpath\tsha256\nhost\tnode\t\nbold_package\t{tmp_path}/BOLD_Public.30-Oct-2026.parquet\tabc\n"
                                     f"records\t{records}\tdef\n")
    (work / "genera.txt").write_text("genera\t7\nbuilt\t1\n")
    (work / "start_cache.json").write_text(json.dumps({"used": {"entries": 3}}))
    config = tmp_path / "c.yaml"
    config.write_text("replicates: {n: 100, seed: 1}\nbackbone_build: {enabled: true, synthesis: opentree16.1, "
                      f"otol_dir: {tmp_path}/otol, cache: {tmp_path}/cache.json, col: {{release: 316691}}}}\n")
    (tmp_path / "cache.json").write_text('{"a": 1, "b": 2}')
    (out / "replicates").mkdir()
    (out / "replicates" / "seeds.tsv").write_text("replicate\tseed\n")
    doc = load("manifest").manifest(work, out, [config])
    head = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    assert doc["code"]["commit"] == head and doc["code"]["tag"] == "gate-1"
    assert doc["inputs"]["bold_package"]["date"] == "30-Oct-2026"
    assert doc["inputs"]["catalogue_of_life"]["checklistbank_dataset"] == 316691
    assert doc["calibration"]["cache_end"]["entries"] == 2
    assert doc["configuration"]["seeds"]["replicates"] == 100 and doc["configuration"]["seeds"]["seeds_tsv_sha256"]
    assert doc["run"]["genera"] == {"genera": 7, "built": 1}
