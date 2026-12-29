"""The checks of guide_trial.py refuse incomplete results. Run it with ``pytest data/builds/bold-coi-1``."""
import gzip
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import guide_trial  # noqa: E402
from guide_trial import MEASURES, REPLICATES, Trial, check_results, write  # noqa: E402

SAMPLES = {"u1": -5, "u2": -5, "d1": 5, "d2": 5}


def table(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    write(path, tuple(rows[0]), [r.values() for r in rows])


@pytest.fixture
def work(tmp_path):
    results = tmp_path / "results"
    (tmp_path / "mydata").mkdir()
    (tmp_path / "mydata/asvs.fasta").write_text(">a1\nAC\n>a2\nAG\n")
    (tmp_path / "taxa.txt").write_text("B:1\nB:2\nB:3\nNosuchgenus\n")
    (tmp_path / "names.txt").write_text("Aus\nAus bus\n")
    values = [{"metric": m, "sample": a, "sample_b": b, "replicate": r, "value": i + j * j + r}
              for m, n in MEASURES.items() for r in REPLICATES for i, a in enumerate(SAMPLES)
              for j, b in enumerate(SAMPLES if n == 2 else [""]) if n == 1 or i < j]
    for name in ("mydata", "mydata_all", "mydata_without"):
        table(results / name / "placements.tsv", [{"asv_id": a, "tip": a, "status": "placed"} for a in ("a1", "a2")])
        table(results / name / "sample_tips.tsv", [{"sample": s, "unit_id": "a1", "abundance": 1} for s in SAMPLES])
        table(results / name / "values.tsv", values)
        with gzip.open(results / name / "replicates.tsv.gz", "wt") as handle:
            handle.write((results / name / "values.tsv").read_text())
    table(results / "robustness/samples.tsv", [{"sample": s, "position": p} | {
        f"{m}_{when}": True for m in MEASURES for when in ("before", "after")} for s, p in SAMPLES.items()])
    # alpha: 2.5 against 0.5. Pairs i < j: across 4, 9, 5, 10, on one side 1 and 11
    table(results / "robustness/contrasts.tsv", [
        {"measure": m, "replicate": r, "all_taxa": x, "without_affected": x}
        for m, n in MEASURES.items() for r in REPLICATES for x in [2 if n == 1 else 1]])
    table(results / "mydata/where.tsv", [{"where": k, "units": 1} for k in (
        "grafted_unit", "placed_unit", "placed_asv", "not_in_tree")])
    table(results / "genera_check/genera.tsv", [{"not_one_clade": True, "on_polytomy": False, "would_group": ""}])
    table(results / "mytree/taxa.tsv", [
        *({"name": u, "matched_as": "unit", "unit_id": u, "status": "in_tree"} for u in ("B:1", "B:2", "B:3")),
        {"name": "Nosuchgenus", "matched_as": "", "unit_id": "", "status": "unknown_name"}])
    tree = "(('B:1':1,'B:2':1):1,'B:3':2);\n"
    (results / "mytree/point.tre").write_text(tree)
    (results / "mytree/replicates.tre").write_text(tree * 100)
    table(results / "names/taxa.tsv", [{"name": n, "matched_as": k, "unit_id": "B:1", "status": "in_tree"}
                                       for n, k in (("Aus", "genus"), ("Aus bus", "species"))])
    return tmp_path


def failed(work):
    trial = Trial(work)
    check_results(trial)
    assert len(trial.checks) >= 10
    return {what for what, result, _ in trial.checks if result != "pass"}


def test_complete_results_pass(work):
    assert not failed(work)


def drop(lines):
    return lines[:-1]


def repeat(lines):
    return [*lines, lines[-1]]


def swap(lines):
    """As many rows as there should be, one of them twice and one not at all."""
    return [*lines[:-1], lines[-2]]


@pytest.mark.parametrize("change", [drop, repeat, swap])
@pytest.mark.parametrize("file, check", [
    ("mydata/placements.tsv", "mydata has one place for every sequence"),
    ("mydata_all/placements.tsv", "mydata_all has one place for every sequence"),
    ("mydata_without/placements.tsv", "mydata_without has one place for every sequence"),
    ("robustness/contrasts.tsv", "one contrast for every measure and replicate, in the tests and in both runs"),
    ("mytree/taxa.tsv", "every BIN asked for is found, and the made-up name is not")])
def test_rows_that_are_missing_or_there_twice(work, file, check, change):
    path = work / "results" / file
    path.write_text("".join(change(path.read_text().splitlines(keepends=True))))
    assert check in failed(work)


@pytest.mark.parametrize("change", [drop, repeat, swap])
@pytest.mark.parametrize("run", ["mydata_all", "mydata_without"])
def test_values_that_are_missing_or_there_twice(work, run, change):
    lines = (work / "results" / run / "values.tsv").read_text().splitlines(keepends=True)
    with gzip.open(work / "results" / run / "replicates.tsv.gz", "wt") as handle:
        handle.write("".join(change(lines)))
    assert failed(work)


def test_a_replicate_without_values(work):
    lines = (work / "results/mydata_all/values.tsv").read_text().splitlines(keepends=True)
    with gzip.open(work / "results/mydata_all/replicates.tsv.gz", "wt") as handle:
        handle.write("".join(line for line in lines if line.split("\t")[3] != "100"))
    assert "one contrast for every measure and replicate, in the tests and in both runs" in failed(work)


@pytest.mark.parametrize("trees", ["(('B:1':1,'B:2':1):1);\n", "(('B:1':1,'B:2':1):1,('B:3':1,'B:4':1):1);\n", ""])
def test_a_replicate_with_other_tips(work, trees):
    path = work / "results/mytree/replicates.tre"
    path.write_text("".join(path.read_text().splitlines(keepends=True)[:-1]) + trees)
    assert failed(work) == {"the subtree has those tips in the main tree and 100 replicates"}


def test_a_bin_that_is_not_in_the_tree(work):
    path = work / "results/mytree/taxa.tsv"
    path.write_text(path.read_text().replace("B:3\tin_tree", "B:3\tnot_placed"))
    assert failed(work) == {"every BIN asked for is found, and the made-up name is not"}


def test_a_species_that_is_not_found(work):
    path = work / "results/names/taxa.tsv"
    path.write_text(path.read_text().replace("Aus bus\tspecies", "Aus bus\t"))
    assert failed(work) == {"the genera and species asked for are found"}


def test_the_blocks_of_the_guide_are_complete():
    found = guide_trial.blocks()
    assert len(found) == 4 and "timegraft.robustness test" in found[-1]
