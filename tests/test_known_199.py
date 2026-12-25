"""The known-answer test of #199 for Gate 1b (data/gates/gate-1b/runs) on made-up data."""

import json
import sys
from pathlib import Path

import pytest

from test_polytomies import GENERA, TAXA, built, run_script  # noqa: F401
from timegraft.otol_static import SynthTree, Taxonomy
from timegraft.seqio import read_tsv

RUNS = Path(__file__).parents[1] / "data/gates/gate-1b/runs"
sys.path.insert(0, str(RUNS))
import collapse  # noqa: E402
import score_known_199 as known  # noqa: E402

# Aidae and Beidae are supported clades, (Ba,Bb) one that no published phylogeny supports
SYNTH = ("(({Aa},{Ab})ott10,(({Ba},{Bb})mrcaott201ott202,{Bc},{Bd},{Be})ott20,{Ca},{Da})ott3;")
UID = {line.split()[2].split("|")[0]: line.split()[0] for line in TAXA.splitlines()}


def age(ids):
    families = {i // (10 if i > 999 else 1) // 100 for i in ids}
    return {frozenset({1}): 50.0, frozenset({2}): 120.0}.get(frozenset(families), 300.0)


@pytest.fixture
def work(built, tmp_path, monkeypatch):  # noqa: F811
    synth, support = tmp_path / "true.tre", tmp_path / "annotations.json"
    synth.write_text(SYNTH.format(**{g: f"(ott{UID[g]}0)ott{UID[g]}" for g in (*GENERA, "Be")}))
    support.write_text(json.dumps(
        {"nodes": {n: {"supported_by": {"study": "node"}} for n in ("ott10", "ott20", "ott3")}}))

    def build(name, mode, tree=synth):
        return run_script(tmp_path, tmp_path / name, monkeypatch, mode, synth=tree, annotations=support,
                          answer=lambda ids: {"precomputed_age": age(ids)})

    build("A0", "off")
    return tmp_path, build


def test_removing_nodes_leaves_the_rest_of_the_newick_as_it_was():
    text = "((a,(b,c)x)y,'d (e)',(f)z)r;".replace("'d (e)'", "d")
    # numbered from the root in the order they open: r 0, y 1, a 2, x 3, b 4, c 5, d 6, z 7, f 8
    assert collapse.without(text, set()) == text
    assert collapse.without(text, {3}) == "((a,b,c)y,d,(f)z)r;"
    assert collapse.without(text, {1, 3, 7}) == "(a,b,c,d,f)r;"


def test_only_supported_nodes_are_drawn_and_their_genera_fall_to_the_node_above(work, capsys):
    folder, _ = work
    collapse.make(folder / "A0", folder / "true.tre", folder / "w", 8, 0.5)
    assert "2 of 3 nodes below the root can be collapsed; 1 drawn" in capsys.readouterr().out
    drawn = set()
    for path in sorted((folder / "w").glob("seed_*")):
        row, = read_tsv(path / "collapsed.tsv")
        assert row["falls_to"] == "n0"
        drawn.add(row["synth_node"])
        left = SynthTree(path / "labelled_supertree.tre")
        assert set(SynthTree(folder / "true.tre").label) - set(left.label) == {row["synth_node"]}
    assert drawn == {"ott10", "ott20"}


def test_a_node_that_is_a_genus_of_the_run_is_not_collapsed(work):
    folder, _ = work
    rows, genera = read_tsv(folder / "A0/node_ages.tsv"), read_tsv(folder / "A0/genera.tsv")
    synth = SynthTree(folder / "true.tre")
    assert len(collapse.eligible(rows, genera, synth)) == 2
    genera[0]["anchor_node"], genera[0]["status"] = "ott20", "in_synthesis"
    assert len(collapse.eligible(rows, genera, synth)) == 1


def scored(work, true, collapse_nodes, mode, monkeypatch):
    """The figures for the synthesis ``true`` without ``collapse_nodes`` (names in node_ages.tsv of A0)."""
    folder, build = work
    synth = folder / "case.tre"
    synth.write_text(true)
    build("truth", "off", synth)
    build("control", mode, synth)
    monkeypatch.setattr(collapse, "eligible", lambda rows, genera, tree: {
        r["node"]: [tree.index[r["synth_node"]]] for r in rows if r["synth_node"] in collapse_nodes})
    drawn = collapse.make(folder / "truth", synth, folder / "w", 1, 1.0)
    left = folder / "w/seed_01/labelled_supertree.tre"
    build("off", "off", left)
    build("on", mode, left)
    arms = [known.Backbone(folder / name) for name in ("truth", "control", "off", "on")]
    names = Taxonomy(folder / "taxonomy.tsv", set(GENERA), context="Metazoa")
    return known.score(*arms, drawn[1], known.taxa_of(names, GENERA, mode)), arms


TIPS = {g: f"(ott{UID[g]}0)ott{UID[g]}" for g in (*GENERA, "Be")}


def test_families_that_were_collapsed_come_back(work, monkeypatch):
    row, _ = scored(work, SYNTH.format(**TIPS), {"ott10", "ott20"}, "family", monkeypatch)
    assert (row["created"], row["compatible"], row["created_elsewhere"], row["created_away"]) == (2, 2, 0, 0)
    assert (row["collapsed"], row["collapsed_taxa"], row["recovered"], row["recovered_taxa"]) == (2, 2, 2, 2)
    # their genera had a stem of 300 and have 50 and 120 again
    assert row["better"] and row["error_on"] < 0.01 < 0.9 < row["error_off"] and row["off_mismatches"] == 0


def test_nodes_at_an_older_polytomy_answer_nothing_also_where_a_clade_fell_to_it(work, monkeypatch):
    """Beidae was never resolved: it hangs from the root, to which Aidae falls. The option groups both there."""
    true = "(({Aa},{Ab})ott10,{Ba},{Bb},{Bc},{Bd},{Be},{Ca},{Da})ott3;".format(**TIPS)
    row, arms = scored(work, true, {"ott10"}, "family", monkeypatch)
    assert set(arms[3].added.values()) == {frozenset({"Aa", "Ab"}), frozenset({"Ba", "Bb", "Bc", "Bd"})}
    assert (row["created"], row["compatible"], row["recovered"], row["created_elsewhere"]) == (1, 1, 1, 1)


def test_a_group_with_part_of_a_collapsed_clade_is_tested_and_contradicted(work, monkeypatch):
    """(Ba,Aa) is a true clade that cuts through both families. Without it, Beidae is joined with Ba, and Aidae with
    Aa; both contradict the truth. The tribe Bini (Bc,Bd) is grouped with or without the collapse."""
    true = "(({Ba},{Aa})mrcaott201ott101,{Ab},{Bb},{Bc},{Bd},{Be},{Ca},{Da})ott3;".format(**TIPS)
    row, arms = scored(work, true, {"mrcaott201ott101"}, "all_ranks", monkeypatch)
    assert frozenset({"Bc", "Bd"}) in arms[1].added.values()
    new = set(arms[3].added.values()) - set(arms[1].added.values())
    assert {frozenset({"Aa", "Ab"}), frozenset({"Ba", "Bb", "Bc", "Bd"})} <= new
    assert row["created"] == len(new) and row["contradicted"] == sum(("Aa" in c) != ("Ba" in c) for c in new) >= 2
    assert row["created_elsewhere"] >= 1 and row["recovered"] == row["collapsed_taxa"] == 0


def test_a_clade_that_is_still_there_was_not_collapsed(work, monkeypatch):
    row, (truth, control, _, _) = scored(work, SYNTH.format(**TIPS), {"ott10"}, "family", monkeypatch)
    assert (row["collapsed"], row["survived"], row["affected_genera"]) == (1, 0, 2)
    rows = read_tsv(work[0] / "w/seed_01/collapsed.tsv")
    row = known.score(truth, control, truth, control, rows, set())
    assert (row["collapsed"], row["survived"], row["affected_genera"], row["off_mismatches"]) == (0, 1, 0, 0)
    with pytest.raises(SystemExit, match="lost a clade"):  # a backbone without a clade of the one it was made from
        known.score(truth, truth, truth, known.Backbone(work[0] / "off"), rows, set())


def test_seeds_without_an_affected_genus_or_missing_seeds_give_no_verdict(work, monkeypatch):
    """(Aidae, Beidae) has two clades and no genus below it: collapsing it moves no stem."""
    true = "((({Aa},{Ab})ott10,({Ba},{Bb},{Bc},{Bd},{Be})ott20)mrcaott101ott201,{Ca},{Da})ott3;".format(**TIPS)
    row, _ = scored(work, true, {"mrcaott101ott201"}, "family", monkeypatch)
    assert row["affected_genera"] == 0 and row["better"] == 0
    good = {**dict.fromkeys(known.COUNTS, 0), "better": 1, "created": 10, "compatible": 9, "affected_genera": 5}
    assert known.judge([good] * 10)["verdict"] == "pass"
    assert known.judge([good] * 8 + [{**good, "better": 0}] * 2)["verdict"] == "pass"
    assert known.judge([good] * 7 + [{**good, "better": 0}] * 3)["verdict"] == "fail"
    assert known.judge([{**good, "compatible": 8}] * 10)["verdict"] == "fail"
    assert known.judge([good] * 9 + [{**good, "affected_genera": 0}])["verdict"] == "inconclusive"
    assert known.judge([{**good, "created": 0, "compatible": 0}] * 10)["verdict"] == "inconclusive"
    assert known.judge([good] * 9)["verdict"] == known.judge([])["verdict"] == "inconclusive"


def test_a_node_that_cuts_through_a_true_clade_is_counted():
    clades = [frozenset("ab"), frozenset("abc")]
    assert known.contradicts(frozenset("bd"), clades) and known.contradicts(frozenset("bcd"), clades)
    assert not any(known.contradicts(frozenset(c), clades) for c in ("ab", "a", "abcd", "de", "bc"[:1]))
