"""Checks of whole trees before a build is handed over (#265)."""

import csv
import re

import dendropy
import pytest

from test_subtree import SUBTREES, manifest, read, run  # noqa: F401  (run is a fixture)
from timegraft import treeset
from timegraft.acceptance import Flat, main
from timegraft.replicates import Settings, assemble, iter_rows, write_rows
from timegraft.subtree import Run

CHECKS = {"newick", "tips", "stored_crowns", "genus_crowns", "backbone_ages", "backbone_clades", "subtrees"}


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
    return {key for key, row in found.items() if row["status"] not in ("pass", "not verified")}


def test_a_sound_build_passes(build):
    code, found = check(build, "--replicates", "all", settings=manifest(build))
    assert code == 0 and not failed(found)
    assert set(found) == {("point", c) for c in CHECKS - {"subtrees"}} | {("build", "build_unchanged"), ("build", "run_identity")} | {
        (f"replicate {r}", c) for r in range(1, 5) for c in CHECKS}
    # 8 units in subtrees, 2 single ones and 6 placed; 3 genera with a subtree on a backbone of 5
    assert [found["replicate 1", c]["compared"] for c in ("tips", "genus_crowns", "backbone_ages", "subtrees")] == [
        "16", "3", "4", str(16 * 15 // 2)]
    code, found = check(build)
    assert code == 0 and {tree for tree, _ in found} == {"point", "build", "replicate 1", "replicate 2", "replicate 4"}


def test_whether_the_run_is_known_by_its_manifest(build):
    given = manifest(build)
    code, found = check(build)
    assert code == 0 and found["build", "run_identity"]["status"] == "not verified"
    code, found = check(build, settings=given)
    assert code == 0 and found["build", "run_identity"]["status"] == "not verified"
    assert "no manifest.json" in found["build", "run_identity"]["detail"]
    own = build / "run/manifest.json"
    own.write_text((build / "manifest.json").read_text())
    code, found = check(build, settings=given)
    assert code == 0 and found["build", "run_identity"]["status"] == "pass"
    own.write_text("{}")
    (build / "checks.tsv").unlink()
    assert main([str(build / "run"), "--out", str(build / "checks.tsv"), *given]) == 2
    assert not (build / "checks.tsv").exists()


def test_a_crown_that_is_not_the_depth_of_its_subtree(build):
    path = build / "run/replicates/genus/shard_0.tsv.gz"
    table = list(iter_rows(path))
    for row in table:
        if row["replicate"] == "4" and row["genus"] == "Bus":
            row["crown_age"] = "5.9"
    write_rows(path, table, tuple(table[0]))
    code, found = check(build)
    assert code == 1 and failed(found) == {("replicate 4", "stored_crowns"), ("replicate 4", "newick"),
                                           ("replicate 4", "subtrees")}      # its tips end up too low
    assert "Bus: depth 6, crown age 5.9" in found["replicate 4", "stored_crowns"]["detail"]


def stretch(tree, names, by):
    """The common ancestor of ``names`` moved up ``by``, and the tips below it kept in place."""
    node = tree.mrca(taxon_labels=names)
    node.edge.length -= by
    for child in node.child_nodes():
        child.edge.length += by


def lengthen(tree, name, by):
    next(leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == name).edge.length += by


def root_edge(tree, length):
    tree.seed_node.edge.length = length


def twice(tree, name):
    leaf = next(leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == name)
    leaf.parent_node.new_child(taxon=leaf.taxon, edge_length=leaf.edge.length)


def drop(tree, name):
    leaf = next(leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == name)
    tree.prune_taxa([leaf.taxon])


@pytest.mark.parametrize("in_whole, change, expected", [
    (True, lambda tree: lengthen(tree, "E1", 1), {"newick"}),                       # and no other check is made
    (True, lambda tree: lengthen(tree, "C1", -9), {"newick"}),
    (True, lambda tree: drop(tree, "A2"), {"tips", "subtrees"}),
    (True, lambda tree: stretch(tree, ["C1", "C2"], 0.5), {"genus_crowns", "subtrees"}),
    (True, lambda tree: stretch(tree, ["A1", "B1"], 0.5), {"backbone_ages", "backbone_clades", "subtrees"}),
    (True, lambda tree: root_edge(tree, -1), {"newick"}),
    (True, lambda tree: root_edge(tree, float("nan")), {"newick"}),
    (True, lambda tree: root_edge(tree, 3), {"backbone_ages", "subtrees"}),
    (False, lambda tree: root_edge(tree, -1), {"subtrees"}),
    (False, lambda tree: root_edge(tree, 3), {"subtrees"}),
    (False, lambda tree: lengthen(tree, "E1", float("nan")), {"subtrees"}),
    (False, lambda tree: lengthen(tree, "E1", float("inf")), {"subtrees"}),
    (False, lambda tree: twice(tree, "E1"), {"subtrees"}),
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


def flat_backbone(build):
    """The same build on a backbone that starts with a polytomy of (Aus, Bus), (Cus, Dus) and Eus."""
    for path in (build / "backbone.tre", *(build / "run/replicates/backbone").iterdir()):
        path.write_text("((Aus:10,Bus:10):60,(Cus:12,Dus:12):58,Eus:70);")
    out = build / "run"
    tree = assemble(build / "backbone.tre", [out / "replicates/genus/shard_0.tsv.gz"], out / "genera/singles.tsv", 1)
    treeset.place_replicate(tree, list(iter_rows(out / "units_placed.tsv")),
                            treeset.genus_units_of(iter_rows(out / "units/screened_representatives.tsv")), Settings(), 0,
                            rate=0.0115)
    (out / "timegraft.tre").write_text(tree.as_string(schema="newick", suppress_rooting=True))


def group(tree, names, other, age):
    """The clades of ``names`` and the tip ``other``, which hang on one node, put together at ``age``."""
    one, two = tree.mrca(taxon_labels=names), next(
        leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == other)
    top = one.parent_node
    assert top is two.parent_node
    height = two.edge.length
    node = dendropy.Node()
    for child in (one, two):
        top.remove_child(child)
        child.edge.length -= height - age
    top.add_child(node)
    node.edge.length = height - age
    for child in (one, two):
        node.add_child(child)


@pytest.mark.parametrize("age, fault", [(65, True), (70, False)])      # at 70 it is the polytomy, written otherwise
def test_a_clade_that_the_backbone_does_not_have(build, monkeypatch, age, fault):
    """(Aus, Bus) and Eus together below a polytomy, in the whole and in the partly assembled trees alike. Neighbours in the
    backbone, Bus and Cus, Dus and Eus, still have their common ancestor at the root, so all their ages are right."""
    flat_backbone(build)
    original = Run.replicates

    def faulty(self, *args):
        for r, tree in original(self, *args):
            group(tree, ["A1", "B1"], "E1", age)
            yield r, tree

    monkeypatch.setattr(Run, "replicates", faulty)
    code, found = check(build, "--replicates", "1,2")
    assert code == int(fault)
    assert failed(found) == ({(f"replicate {r}", "backbone_clades") for r in (1, 2)} if fault else set())
    if fault:
        assert "age 65, is no clade of the backbone" in found[
            "replicate 1", "backbone_clades"]["detail"]


def test_a_clade_of_the_backbone_that_the_tree_lacks():
    one, other = (Flat(read(text)) for text in ("(((A:1,B:1):1,C:2):1,D:3);", "((A:2,B:2,C:2):1,D:3);"))
    names = {n: n for n in "ABCD"}
    assert len(one.groups(names)) == 3 and len(other.groups(names)) == 2
    assert not other.groups(names).keys() - one.groups(names).keys()
    # without C the clade of all three is that of A and B, at the age of their own common ancestor
    assert sorted(one.groups({n: n for n in "ABD"}).values())[0] == (1, 2, "2 with A and B")


def test_units_that_were_not_attempted_are_not_expected(build):
    path = build / "run/units_placed.tsv"
    table = list(iter_rows(path))
    table.append(table[-1] | {"unit_id": "N6", "reason": "too_short", "status": "not_attempted"})
    write_rows(path, table, tuple(table[0]))
    code, found = check(build)
    assert code == 0 and found["replicate 1", "tips"]["compared"] == "16"
    table[-1]["status"] = "lost"
    write_rows(path, table, tuple(table[0]))
    assert main([str(build / "run"), "--out", str(build / "checks.tsv"), "--configfile", str(build / "config.yaml")]) == 2


def test_a_point_tree_that_cannot_be_read(build, capsys):
    path = build / "run/timegraft.tre"
    path.write_text(path.read_text().replace("E1", "D1"))
    assert main([str(build / "run"), "--out", str(build / "checks.tsv"), "--configfile", str(build / "config.yaml")]) == 2
    assert "Duplicate" in capsys.readouterr().err
