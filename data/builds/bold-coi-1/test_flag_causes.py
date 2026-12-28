"""The counts of flag_causes.py on a small run. Run it with ``pytest data/builds/bold-coi-1``."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import flag_causes  # noqa: E402
from timegraft.replicates import write_rows  # noqa: E402
from timegraft.seqio import read_tsv  # noqa: E402


@pytest.fixture
def run(tmp_path):
    out, quality = tmp_path / "run", tmp_path / "quality"
    write_rows(out / "genera/taxonomy.tsv", [{"genus": g, "class": c} for g, c in (
        ("Aa", "X"), ("Ab", "X"), ("Ba", "Y"), ("Bb", "Y"))], ("genus", "class"))
    (out / "backbone").mkdir(parents=True)
    (out / "backbone/backbone.tre").write_text("((Aa:1,Ab:1)a:1,(Ba:1,Bb:1)b:1)r;")
    columns = ("node", "source", "timetree_age", "timetree_node_check", "calibration_outlier", "example_genera")
    write_rows(out / "backbone/node_ages.tsv", [dict(zip(columns, r)) for r in (
        ("r", "configured", "", "", "", "Aa;Ba"), ("a", "timetree", "1", "wider", "yes", "Aa;Ab"),
        ("b", "timetree", "1", "match", "", "Ba;Bb"))], columns)
    columns = ("genus", "timetree_crown", "crown_plausibility", "n_units", "crown_basis")
    write_rows(out / "provenance.tsv", [dict(zip(columns, r)) for r in (
        ("Aa", "1", "implausible", 3, "species"), ("Ab", "1", "implausible_young", 2, "species"),
        ("Ba", "1", "plausible", 3, "species"), ("Bb", "", "", 1, ""))], columns)
    columns = ("genus", "concordance_flag", "placement_action")
    write_rows(out / "backbone/genera.tsv", [dict(zip(columns, r)) for r in (
        ("Aa", "", ""), ("Ba", "flag", "reanchored"))], columns)
    columns = ("genus", "lineage_flag", "lineage_split", "merged_flag", "merged_split", "neighbour_flag")
    write_rows(out / "backbone/concordance.tsv", [dict(zip(columns, r)) for r in (
        ("Aa", "", "family", "", "", ""), ("Ba", "yes", "class", "", "", "yes"))], columns)
    write_rows(quality / "quality_units.tsv.gz", [
        {"unit_id": "u1", "genus": "Bb", "status": "placed", "reason": "placed: screen_other_genus"},
        {"unit_id": "u2", "genus": "", "status": "placed", "reason": "placed: no_genus"}],
        ("unit_id", "genus", "status", "reason"))
    write_rows(quality / "quality_classes.tsv", [{"class": flag_causes.ALL, "genera_flagged": 1, "units_set_aside": 1,
                                                  "crowns_demoted": 1, "timetree_flagged": 2}],
               ("class", "genera_flagged", "units_set_aside", "crowns_demoted", "timetree_flagged"))
    return out, quality, tmp_path / "found"


def test_an_answer_with_two_causes_counts_once(run):
    flag_causes.main(*run)
    got = {r["class"]: r for r in read_tsv(run[2] / "answers.tsv")}
    assert [got["X"][c] for c in ("answers", "wider", "outlier", "gives_age", "flagged", "flagged_gives_age",
                                  "crown_answers", "crown_demoted", "crown_too_young")] == [
        "1", "1", "1", "1", "1", "1", "2", "1", "1"]
    assert [got[flag_causes.ALL][c] for c in ("answers", "match", "flagged", "crown_answers")] == ["2", "1", "1", "3"]
    causes = {(r["class"], r["flag"]): r["cause"] for r in read_tsv(run[2] / "causes.tsv")}
    assert causes["Y", "genera_flagged"] == "lineage (class)+neighbour"
    assert causes["Y", "units_set_aside"] == "screen_other_genus"


def test_other_counts_than_the_quality_report_are_refused(run):
    path = run[1] / "quality_classes.tsv"
    path.write_text(path.read_text().replace("\t2\n", "\t3\n"))
    with pytest.raises(ValueError, match="timetree_flagged"):
        flag_causes.main(*run)


@pytest.mark.parametrize("file, old, new, says", [
    ("backbone/node_ages.tsv", "\tmatch\t", "\texact\t", "no outcome"),
    ("backbone/concordance.tsv", "Ba\tyes\tclass\t\t\tyes", "Ba\t\t\t\t\t", "no failed check of Ba")])
def test_what_is_not_understood_is_no_count_of_zero(run, file, old, new, says):
    path = run[0] / file
    assert old in path.read_text()
    path.write_text(path.read_text().replace(old, new))
    with pytest.raises(ValueError, match=says):
        flag_causes.main(*run)
