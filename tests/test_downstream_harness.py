"""The downstream harness of the gate (#81): subsetting units by genus, and the cache of build_genus() results."""

import csv
import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

BENCH = Path(__file__).resolve().parents[1] / "data/iberia/consistency/benchmark"
REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def ds():
    sys.path.insert(0, str(BENCH))
    try:
        spec = importlib.util.spec_from_file_location("downstream", BENCH / "downstream.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        yield module
    finally:
        sys.path.remove(str(BENCH))


def _table(path, columns, rows):
    with open(path, "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def _read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_subset_keeps_the_genera_and_their_unassigned_units(ds, tmp_path):
    units = tmp_path / "units"
    units.mkdir()
    for name in ("screened_representatives.tsv", "representatives.tsv"):
        _table(units / name, ["unit_id", "genus"], [["u1", "A"], ["u2", "B"], ["u3", "C"]])
    # records: u1 holds one record of genus C, u3 one of genus A; x1 is an unassigned unit
    _table(units / "filtered.tsv", ["record_id", "unit_id", "genus"],
           [["r1", "u1", "A"], ["r2", "u1", "C"], ["r3", "u2", "B"], ["r4", "u3", "C"], ["r5", "u3", "A"],
            ["r6", "x1", "A"], ["r7", "x2", "C"]])
    _table(units / "screened_unassigned.tsv", ["unit_id", "reason", "genera"],
           [["x1", "genus_conflict", "A:3;B:2"], ["x2", "genus_conflict", "A:1;C:4"], ["x3", "other_genus", "B:"],
            ["x4", "unknown", ""]])
    paths = ds.subset_units(units, {"A", "B"}, tmp_path / "out")
    assert [r["unit_id"] for r in _read(paths["screened_representatives.tsv"])] == ["u1", "u2"]
    # records go with their unit, whatever their own genus: r2 (genus C) stays in u1, r5 (genus A) goes with u3
    assert [r["record_id"] for r in _read(paths["filtered.tsv"])] == ["r1", "r2", "r3", "r6"]
    # an unassigned unit stays only if all the genera of its records are kept; one with no genus goes
    assert [r["unit_id"] for r in _read(paths["screened_unassigned.tsv"])] == ["x1", "x3"]
    # without a subset the files are linked, not copied
    paths = ds.subset_units(units, None, tmp_path / "all")
    assert Path(paths["filtered.tsv"]).is_symlink() and len(_read(paths["screened_unassigned.tsv"])) == 4
    assert len(_read(paths["filtered.tsv"])) == 7


def test_memo_reuses_a_result_only_for_the_same_inputs(ds, tmp_path, monkeypatch):
    sys.path.insert(0, str(REPO / "src"))
    import timegraft.build as build

    calls = []

    def fake(genus, ingroup, outgroup, stem_age, marker_cfg, known_crowns, timetree_crowns=None, rooting=None,
             rate=None, crown_basis=None, unit_species=None):
        calls.append(genus)
        return f"tree of {genus} at {stem_age}", {"genus": genus, "stem_age": stem_age}

    monkeypatch.setattr(build, "build_genus", fake)
    stats = ds.install_memo(str(REPO), tmp_path / "memo")
    cfg, rooting = {"distance": {"method": "p"}}, {"rule": "tolerant"}
    args = ("A", [("u1", "ACGT"), ("u2", "ACGA")], [("o1", "TCGT")], 10.0, cfg, {}, {"A": 4.0}, rooting, None, {})
    first = build.build_genus(*args)
    assert build.build_genus(*args) == first and calls == ["A"] and stats == {"hits": 1, "misses": 1}
    # entries of the crown tables for other genera do not matter; the genus's own entry does
    assert build.build_genus(*args[:6], {"A": 4.0, "B": 9.0}, *args[7:]) == first and calls == ["A"]
    build.build_genus(*args[:6], {"A": 5.0}, *args[7:])
    # so do the stem age, the outgroup and the settings
    build.build_genus(*args[:3], 11.0, *args[4:])
    build.build_genus(args[0], args[1], [("o2", "TCGT")], *args[3:])
    build.build_genus(*args[:7], {"rule": "strict"}, *args[8:])
    assert len(calls) == 5 and stats["hits"] == 2
    # the species named in the genus's own units matter (#79); those of other units do not
    named = {"u1": ["A alpha"], "u2": ["A alpha"]}
    build.build_genus(*args, named)
    assert build.build_genus(*args, {**named, "x9": ["B beta"]}) is not None and len(calls) == 6
    build.build_genus(*args, {**named, "u2": ["A beta"]})
    assert len(calls) == 7 and stats["hits"] == 3



def test_memo_keys_on_the_genetic_codes_of_the_genus_units(ds, tmp_path, monkeypatch):
    """build_shard.py passes unit_codes (#148) by keyword; the memo must take it and key on the codes of every
    sequence the genus aligns, outgroup included (codon_align reads each one's frame; review of PR 227), and on
    nothing else's."""
    sys.path.insert(0, str(REPO / "src"))
    import timegraft.build as build

    calls = []

    def fake(genus, ingroup, outgroup, stem_age, marker_cfg, known_crowns, timetree_crowns=None, rooting=None,
             rate=None, crown_basis=None, unit_species=None, unit_codes=None):
        calls.append(unit_codes)
        return f"tree of {genus}", {"genus": genus, "codes": unit_codes}

    monkeypatch.setattr(build, "build_genus", fake)
    stats = ds.install_memo(str(REPO), tmp_path / "memo")
    args = ("A", [("u1", "ACGT"), ("u2", "ACGA")], [("o1", "TCGT")], 10.0, {"tree": "auto"}, {})
    codes = {"u1": 5, "u2": 5, "o1": 2}
    first = build.build_genus(*args, timetree_crowns={}, rooting={}, unit_species={}, unit_codes=codes)
    assert first[1]["codes"] == codes
    # codes of units the genus does not align do not matter, and positional or keyword passing gives one key
    again = build.build_genus(*args, {}, {}, None, None, {}, {**codes, "x9": 1})
    assert again == first and len(calls) == 1 and stats == {"hits": 1, "misses": 1}
    # the code of one of the genus's own units does
    build.build_genus(*args, timetree_crowns={}, rooting={}, unit_species={}, unit_codes={**codes, "u2": 2})
    assert len(calls) == 2
    # and so does the code of its outgroup, changed or newly given
    build.build_genus(*args, timetree_crowns={}, rooting={}, unit_species={}, unit_codes={**codes, "o1": 5})
    build.build_genus(*args, timetree_crowns={}, rooting={}, unit_species={}, unit_codes={"u1": 5, "u2": 5})
    assert len(calls) == 4
    # species count for the ingroup only: an outgroup's species do not change the key
    build.build_genus(*args, timetree_crowns={}, rooting={}, unit_species={"o1": ["S"]}, unit_codes=codes)
    assert len(calls) == 4
    # installed again, as a pool process does for each shard: still one lookup per call, on build_genus itself
    stats = ds.install_memo(str(REPO), tmp_path / "memo")
    build.build_genus(*args, timetree_crowns={}, rooting={}, unit_species={}, unit_codes=codes)
    assert len(calls) == 4 and stats == {"hits": 1, "misses": 0}


def _toy_backbone(tmp_path):
    """The toy backbone as a folder, without crown_ages.tsv: the toy run gives no TimeTree crowns."""
    folder = tmp_path / "backbone"
    folder.mkdir()
    shutil.copy(REPO / "tests/data/toy/backbone.tre", folder / "backbone.tre")
    return folder


COMPARED = ("grafted.tre", "timegraft.tre", "units_placed.tsv")


def _same_provenance(a, b):
    """A provenance table (``provenance.tsv``, ``subtrees/shard_*.tsv``) of two runs, row for row, apart from the
    run times (``*_seconds``)."""
    rows_a, rows_b = _read(a), _read(b)
    assert len(rows_a) == len(rows_b)
    for x, y in zip(rows_a, rows_b):
        assert {k: v for k, v in x.items() if not k.endswith("_seconds")} == \
            {k: v for k, v in y.items() if not k.endswith("_seconds")}, x["genus"]


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None
                    or shutil.which("mafft") is None, reason="snakemake, vsearch or MAFFT not installed")
def test_harness_gives_the_workflow_outputs_on_the_toy_data(tmp_path):
    """Gate 1 metric 1 runs the genus stage, grafting and placement through this harness: on the toy data, with
    the current default settings, it must give the workflow's own outputs; a second run must take every genus
    from the memo and give the same outputs; and the legacy settings of the gate must run (#224)."""
    workflow = tmp_path / "workflow"
    subprocess.run(["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow/Snakefile"),
                    "--directory", str(REPO), "--config", f"outdir={workflow}", "--", "place_units"], check=True)
    backbone = _toy_backbone(tmp_path)
    harness = BENCH / "downstream.py"
    env = {**os.environ, "PYTHONPATH": str(BENCH)}

    def run(out, *extra):
        subprocess.run([sys.executable, str(harness), "--repo", str(REPO), "--backbone", str(backbone),
                        "--units", str(workflow / "units"), "--out", str(out), "--base", "none",
                        "--jobs", "2", "--threads", "2", *extra], check=True, env=env)

    run(tmp_path / "first", "--memo", str(tmp_path / "memo"))
    for name in COMPARED:
        assert (tmp_path / "first" / name).read_bytes() == (workflow / name).read_bytes(), name
    _same_provenance(tmp_path / "first/provenance.tsv", workflow / "provenance.tsv")
    for i in range(4):  # the outputs the workflow script writes for tree sets (#144, #149) are there too
        for name in (f"roots_{i}.tsv", f"topologies_{i}.tsv", f"set_aside_{i}.tsv"):
            assert (tmp_path / "first/subtrees" / name).read_bytes() == (workflow / "subtrees" / name).read_bytes()
        _same_provenance(tmp_path / f"first/subtrees/shard_{i}.tsv", workflow / f"subtrees/shard_{i}.tsv")

    run(tmp_path / "second", "--memo", str(tmp_path / "memo"))
    steps = {r["step"]: r for r in _read(tmp_path / "second/steps.tsv")}
    assert int(steps["build_shard"]["memo_misses"]) == 0 and int(steps["build_shard"]["memo_hits"]) > 0
    for name in COMPARED:
        assert (tmp_path / "second" / name).read_bytes() == (workflow / name).read_bytes(), name
    # from the memo, even the run times are those of the first run
    assert (tmp_path / "second/provenance.tsv").read_bytes() == (tmp_path / "first/provenance.tsv").read_bytes()

    run(tmp_path / "legacy", "--overlay", str(BENCH / "legacy.yaml"))
    assert (tmp_path / "legacy/seconds.txt").exists()
    assert {r["status"] for r in _read(tmp_path / "legacy/provenance.tsv")} >= {"subtree"}
