"""Checks of whole trees before a build is handed over (#265)."""

import csv
import re

import pytest

from test_subtree import SUBTREES, manifest, run  # noqa: F401  (run is a fixture)
from timegraft.acceptance import main
from timegraft.replicates import iter_rows, write_rows
from timegraft.subtree import Run

CHECKS = {"newick", "tips", "stored_crowns", "genus_crowns", "backbone_ages", "subtrees"}


@pytest.fixture
def build(run):  # noqa: F811
    write_rows(run / "run/subtrees/shard_0.tsv",
               [{"genus": g, "newick": text, "crown_age": age} for g, (text, age) in SUBTREES.items()]
               + [{"genus": "Dus", "newick": "", "crown_age": ""}], ("genus", "newick", "crown_age"))
    return run


def check(build, *extra, settings=None):
    code = main([str(build / "run"), "--out", str(build / "checks.tsv"), *extra,
                 *(settings or ["--configfile", str(build / "config.yaml")])])
    with open(build / "checks.tsv") as handle:
        return code, {(r["tree"], r["check"]): r for r in csv.DictReader(handle, delimiter="\t")}


def failed(found):
    return {key for key, row in found.items() if row["status"] != "pass"}


def test_a_sound_build_passes(build):
    code, found = check(build, "--replicates", "all", settings=manifest(build))
    assert code == 0 and not failed(found)
    assert set(found) == {("point", c) for c in CHECKS - {"subtrees"}} | {("build", "build_unchanged")} | {
        (f"replicate {r}", c) for r in range(1, 5) for c in CHECKS}
    # 8 units in subtrees, 2 single ones and 6 placed; 3 genera with a subtree on a backbone of 5
    assert [found["replicate 1", c]["compared"] for c in ("tips", "genus_crowns", "backbone_ages", "subtrees")] == [
        "16", "3", "4", str(16 * 15 // 2)]
    code, found = check(build)
    assert code == 0 and {tree for tree, _ in found} == {"point", "build", "replicate 1", "replicate 2", "replicate 4"}


def test_a_crown_that_is_not_the_depth_of_its_subtree(build):
    path = build / "run/replicates/genus/shard_0.tsv.gz"
    table = list(iter_rows(path))
    for row in table:
        if row["replicate"] == "4" and row["genus"] == "Bus":
            row["crown_age"] = "5.9"
    write_rows(path, table, tuple(table[0]))
    code, found = check(build)
    assert code == 1 and failed(found) == {("replicate 4", "stored_crowns"), ("replicate 4", "newick")}   # its tips end up too low
    assert "Bus: depth 6, crown age 5.9" in found["replicate 4", "stored_crowns"]["detail"]


def stretch(tree, names, by):
    """The common ancestor of ``names`` moved up ``by``, and the tips below it kept in place."""
    node = tree.mrca(taxon_labels=names)
    node.edge.length -= by
    for child in node.child_nodes():
        child.edge.length += by


def lengthen(tree, name, by):
    next(leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == name).edge.length += by


def drop(tree, name):
    leaf = next(leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == name)
    tree.prune_taxa([leaf.taxon])


@pytest.mark.parametrize("in_whole, change, expected", [
    (True, lambda tree: lengthen(tree, "E1", 1), {"newick"}),                       # and no other check is made
    (True, lambda tree: lengthen(tree, "C1", -9), {"newick"}),
    (True, lambda tree: drop(tree, "A2"), {"tips", "subtrees"}),
    (True, lambda tree: stretch(tree, ["C1", "C2"], 0.5), {"genus_crowns", "subtrees"}),
    (True, lambda tree: stretch(tree, ["A1", "B1"], 0.5), {"backbone_ages", "subtrees"}),
    (False, lambda tree: stretch(tree, ["A1", "B1"], 0.5), {"subtrees"}),
])
def test_faults_in_a_tree_are_found(build, monkeypatch, in_whole, change, expected):
    """A fault in the whole trees, or only in the partly assembled ones, fails the checks that are about it."""
    original = Run.replicates

    def faulty(self, numbers, folder, wanted=None):
        for r, tree in original(self, numbers, folder, wanted):
            if r == 2 and (wanted is None) == in_whole:
                change(tree)
            yield r, tree

    monkeypatch.setattr(Run, "replicates", faulty)
    code, found = check(build, "--replicates", "1,2")
    assert code == 1
    got = {c for tree, c in failed(found) if tree == "replicate 2"}
    assert {tree for tree, _ in failed(found)} == {"replicate 2"} and (got - {"subtrees"}) == expected - {"subtrees"}
    assert "subtrees" in got


def test_faults_in_the_point_tree_are_found(build):
    path = build / "run/timegraft.tre"
    path.write_text(path.read_text().replace("N5", "").replace("E1", "E2"))
    code, found = check(build)
    assert code == 1 and "E1 is missing; E2 is in no part" in found["point", "tips"]["detail"]


def test_a_build_that_is_written_to_is_noticed(build, monkeypatch):
    original = Run.replicates

    def writes(self, *args):
        (self.out / "timegraft.tre").touch()
        (self.out / "new").write_text("")
        yield from original(self, *args)

    monkeypatch.setattr(Run, "replicates", writes)
    code, found = check(build)
    assert code == 1 and failed(found) == {("build", "build_unchanged")}
    assert found["build", "build_unchanged"]["detail"].count("was written") == 2


def test_what_cannot_be_checked_is_no_pass(build, capsys):
    settings = ["--configfile", str(build / "config.yaml")]
    with pytest.raises(SystemExit):
        main([str(build / "run"), "--out", str(build / "run/checks.tsv"), *settings])
    (build / "run/subtrees/shard_0.tsv").unlink()
    code, found = check(build)          # then no genus of the point tree is known, and its units are in no part
    assert code == 1 and ("point", "tips") in failed(found)
    (build / "run/replicates/genus/shard_0.tsv.gz").unlink()
    assert main([str(build / "run"), "--out", str(build / "checks.tsv"), *settings]) in (1, 2)
    (build / "run/replicates/backbone/001.tre").unlink()
    assert main([str(build / "run"), "--out", str(build / "checks.tsv"), *settings]) == 2
    assert "no replicate 1" in capsys.readouterr().err


def test_genera_without_units_are_tips_when_they_are_kept(build):
    for path in (build / "backbone.tre", build / "run/timegraft.tre", *(build / "run/replicates/backbone").iterdir()):
        text, n = re.subn(r"\b(Eus|E1):([\d.]+)", r"(\1:\2,Gus:\2):0", path.read_text())
        assert n == 1
        path.write_text(text)
    assert "Gus is in no part" in check(build)[1]["point", "tips"]["detail"]
    config = build / "config.yaml"
    config.write_text(config.read_text().replace("prune_empty: true", "prune_empty: false"))
    code, found = check(build)
    assert code == 0 and found["replicate 1", "tips"]["compared"] == "17"
