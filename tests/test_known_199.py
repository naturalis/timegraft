"""The known-answer test of #199 for Gate 1b (data/gates/gate-1b/runs) on made-up data."""

import json
import sys
from pathlib import Path

import pytest

from test_polytomies import GENERA, TAXA, built, run_script  # noqa: F401
from timegraft.otol_static import SynthTree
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


def main(module, monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["x", *map(str, args)])
    return module.main()


def test_removing_nodes_leaves_the_rest_of_the_newick_as_it_was():
    text = "((a,(b,c)x)y,'d (e)',(f)z)r;".replace("'d (e)'", "d")
    # numbered from the root in the order they open: r 0, y 1, a 2, x 3, b 4, c 5, d 6, z 7, f 8
    assert collapse.without(text, set()) == text
    assert collapse.without(text, {3}) == "((a,b,c)y,d,(f)z)r;"
    assert collapse.without(text, {1, 3, 7}) == "(a,b,c,d,f)r;"


def test_only_supported_nodes_are_drawn_and_their_genera_fall_to_the_node_above(work, monkeypatch, capsys):
    folder, _ = work
    main(collapse, monkeypatch, "--backbone", folder / "A0", "--synth", folder / "true.tre", "--out", folder / "w",
         "--seeds", 8, "--share", 0.5)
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


def test_the_option_passes_where_it_restores_the_families(work, monkeypatch, capsys):
    folder, build = work
    main(collapse, monkeypatch, "--backbone", folder / "A0", "--synth", folder / "true.tre", "--out", folder / "w",
         "--seeds", 2, "--share", 1.0)
    for seed in ("seed_01", "seed_02"):
        for mode in ("off", "family"):
            build(f"w/{seed}/{mode}", mode, folder / "w" / seed / "labelled_supertree.tre")
    args = ("--backbone", folder / "A0", "--work", folder / "w", "--taxonomy", folder / "taxonomy.tsv", "--seeds", 2)
    assert main(known, monkeypatch, *args, "--modes", "family") == 0
    row, = read_tsv(folder / "w/known_199.tsv")
    assert row["verdict"] == "pass" and row["seeds_better"] == "2" and row["contradicted"] == "0"
    # both families come back; their genera had a stem of 300 and have 50 and 120 again
    assert (row["collapsed"], row["collapsed_taxa"], row["recovered"]) == ("4", "4", "4")
    first = read_tsv(folder / "w/known_199_seeds.tsv")[0]
    assert float(first["error_on"]) < 0.01 < 0.9 < float(first["error_off"])
    # an option that changes nothing creates no node and does not pass
    for seed in ("seed_01", "seed_02"):
        (folder / "w" / seed / "all_ranks").symlink_to(folder / "w" / seed / "off")
    assert main(known, monkeypatch, *args, "--modes", "all_ranks") == 1
    assert read_tsv(folder / "w/known_199.tsv")[0]["verdict"] == "inconclusive"


def test_a_node_that_cuts_through_a_true_clade_is_counted():
    clades = [frozenset("ab"), frozenset("abc")]
    assert known.contradicts(frozenset("bd"), clades) and known.contradicts(frozenset("bcd"), clades)
    assert not any(known.contradicts(frozenset(c), clades) for c in ("ab", "a", "abcd", "de", "bc"[:1]))
