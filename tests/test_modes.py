"""The same samples measured in several ways (#265)."""

import pytest

from test_sample_pd import long, measure, table
from test_subtree import random_run, read, run  # noqa: F401  (run is a fixture)
from timegraft.modes import flatten, genera_around, without_tree
from timegraft.replicates import newick


def value(rows, taxa, tree, metric, sample, sample_b="", column="point"):
    row, = (r for r in rows if (r["taxa"], r["tree"], r["metric"], r["sample"], r["sample_b"]) == (
        taxa, tree, metric, sample, sample_b))
    return float(row[column])


def test_a_genus_becomes_a_polytomy_at_its_crown():
    tree = read("(((((A1:1,A2:1):1,P:2):1,A3:3):4,Q:7):3,((B1:2,B2:2):1,C1:3):7):0;")
    flatten(tree, [["A1", "A2", "A3"], ["B1", "B2"], ["C1"]])
    root = tree.seed_node
    ages = {frozenset(leaf.taxon.label for leaf in node.leaf_nodes()):
            (node.distance_from_tip(), len(node.child_nodes())) for node in tree.preorder_internal_node_iter()}
    assert ages == {frozenset(("A1", "A2", "A3", "P")): (3, 4), frozenset(("A1", "A2", "A3", "P", "Q")): (7, 2),
                    frozenset(("B1", "B2")): (2, 2), frozenset(("B1", "B2", "C1")): (3, 2),
                    frozenset(("A1", "A2", "A3", "P", "Q", "B1", "B2", "C1")): (10, 2)}
    assert {root.distance_from_root() + leaf.distance_from_root() for leaf in tree.leaf_nodes()} == {10}


def test_the_genera_a_placed_tip_can_be_in():
    anchors = {"n1": ["n2"], "n2": ["a1", "b1"], "x": ["x"]}
    genus_of = {"a1": "Aus", "b1": "Bus", "c1": "Cus"}
    assert genera_around(["n1", "x"], anchors, genus_of) == {"Aus", "Bus"}
    assert genera_around(["c1"], anchors, genus_of) == {"Cus"}


def test_measures_without_a_tree():
    rows = without_tree({"s": {"a": 1.0, "b": 3.0}, "t": {"b": 10.0, "c": 10.0}, "u": {"a": 25.0, "b": 75.0}})
    got = {(r["metric"], r["sample"], r["sample_b"]): float(r["point"]) for r in rows}
    assert got == {("richness", "s", ""): 2, ("richness", "t", ""): 2, ("richness", "u", ""): 2,
                   ("bray_curtis", "s", "t"): 0.5, ("bray_curtis", "s", "u"): 0, ("bray_curtis", "t", "u"): 0.5,
                   ("jaccard", "s", "t"): pytest.approx(2 / 3, abs=1e-5), ("jaccard", "s", "u"): 0,
                   ("jaccard", "t", "u"): pytest.approx(2 / 3, abs=1e-5)}


def test_the_modes_of_a_run(run):  # noqa: F811
    """s1 has two of the four units of Aus (crown 4 Ma, on 70 Ma) and N3, which was placed; s2 only placed units."""
    samples = long([("s1", "A3", 5), ("s1", "A4", 3), ("s1", "N3", 2), ("s2", "N3", 1), ("s2", "D9", 6),
                    ("s3", "A1", 1), ("s3", "A3", 1)])
    assert measure(run, samples) == 0 and measure(run, samples, "--modes", out="ways") == 0
    assert not (run / "pd/modes.tsv").exists()
    rows = table(run / "ways/modes.tsv")
    for name in ("diversity.tsv", "replicates.tsv.gz", "sample_tips.tsv", "pd_ranks.tsv"):
        assert table(run / "ways" / name) == table(run / "pd" / name)              # the same with or without
    full = [{k: v for k, v in r.items() if k not in ("taxa", "tree")} for r in rows
            if (r["taxa"], r["tree"]) == ("all", "full")]
    order = lambda r: (r["metric"], r["sample"], r["sample_b"])  # noqa: E731
    assert sorted(full, key=order) == sorted(table(run / "pd/diversity.tsv"), key=order)
    # A3 and A4 are 1 Ma from their ancestor; as part of a polytomy they are 4 Ma from it
    assert value(rows, "grafted", "full", "faith_pd", "s1") == pytest.approx(71)
    assert value(rows, "grafted", "polytomy", "faith_pd", "s1") == pytest.approx(74)
    assert value(rows, "grafted", "polytomy", "mpd", "s1") == pytest.approx(8)
    # A1 and A3 meet at the crown, so nothing changes for them
    assert value(rows, "grafted", "full", "mpd", "s3") == value(rows, "grafted", "polytomy", "mpd", "s3") == 8
    assert value(rows, "grafted", "none", "richness", "s1") == 2 and value(rows, "all", "none", "richness", "s1") == 3
    assert {r["sample"] for r in rows if r["taxa"] == "grafted"} == {"s1", "s3"}   # nothing of s2 was grafted
    # in replicate 1 the stem of Aus is 5 Ma, too short for no crown of 4 Ma
    assert value(rows, "all", "polytomy", "faith_pd", "s1", column="replicates") == 4


def test_samples_without_grafted_units(run):  # noqa: F811
    assert measure(run, long([("s1", "N3", 2), ("s2", "N3", 1)]), "--modes") == 0
    assert {r["taxa"] for r in table(run / "pd/modes.tsv")} == {"all"}
    assert measure(run, long([("s1", "N5", 2)]), "--modes", out="none") == 0
    assert table(run / "none/modes.tsv") == []


@pytest.mark.parametrize("seed", range(4))
def test_the_quick_and_the_whole_trees_give_the_same_polytomies(tmp_path, seed):
    """On runs with every awkward placement: the genera taken along are enough to know every crown."""
    import random

    from timegraft.modes import for_samples
    from timegraft.seqio import read_tsv
    from timegraft.subtree import prune, tips

    rng = random.Random(seed)
    made = random_run(rng, tmp_path)
    whole = {r: newick(t) for r, t in made.replicates([1, 2, 3, 4], tmp_path)}
    names = tips(read(whole[1]))
    placed = {r["unit_id"] for r in made.placements}
    samples = {"s": {u: 1.0 for u in rng.sample(sorted(names & placed), 14)}}     # their genera only show by anchors
    reps = read_tsv(made.out / "units/screened_representatives.tsv")
    ways = for_samples(samples, names, made.placements, [], reps, None)
    every = {}
    for r in reps:
        if r["unit_id"] in names - placed:
            every.setdefault(r["genus"], []).append(r["unit_id"])
    n = 0
    for r, tree in made.replicates([1, 2, 3, 4], tmp_path, ways.needed):
        quick = prune(flatten(prune(tree, ways.needed), ways.genera), set(samples["s"]))
        slow = prune(flatten(read(whole[r]), every.values()), set(samples["s"]))
        a, b = ({(x.taxon.label, y.taxon.label) if x.taxon.label < y.taxon.label else (y.taxon.label, x.taxon.label):
                 t.phylogenetic_distance_matrix()(x.taxon, y.taxon) for x in t.leaf_nodes() for y in t.leaf_nodes()
                 if x is not y} for t in (quick, slow))
        assert a.keys() == b.keys() and all(a[k] == pytest.approx(b[k], abs=1e-5) for k in a)
        n += len(a)
    assert n
