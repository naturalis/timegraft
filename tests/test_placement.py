"""Matching and placement of ASVs."""

import random
import shutil

import dendropy
import pytest

from timegraft.dating import is_ultrametric
from timegraft.placement import (TreeIndex, attach, attach_to_genus_stem, classify, place_all,
                                 vsearch_hits)

TREE = "((A:2,B:2):8,C:10);"


def load():
    return dendropy.Tree.get(data=TREE, schema="newick", rooting="force-rooted")


def depth(tree, label):
    node, path = tree.find_node_with_taxon_label(label), 0.0
    while node.parent_node is not None:
        path += node.edge.length
        node = node.parent_node
    return path


def test_attach_splits_the_edge_at_the_right_age():
    tree = load()
    attach(tree, "q", tree.find_node_with_taxon_label("A"), 1.0)
    assert is_ultrametric(tree)
    q = tree.find_node_with_taxon_label("q")
    assert {l.taxon.label for l in q.parent_node.leaf_iter()} == {"A", "q"}
    assert q.edge.length == pytest.approx(1.0)


def test_attach_walks_up_past_younger_nodes():
    tree = load()
    attach(tree, "q", tree.find_node_with_taxon_label("A"), 5.0)
    q = tree.find_node_with_taxon_label("q")
    assert {l.taxon.label for l in q.parent_node.leaf_iter()} == {"A", "B", "q"}
    assert depth(tree, "q") == pytest.approx(10.0)
    assert is_ultrametric(tree)


def test_attach_older_than_root_joins_root():
    tree = load()
    assert attach(tree, "q", tree.find_node_with_taxon_label("A"), 50.0) == pytest.approx(10.0)
    assert is_ultrametric(tree)


def test_classify_and_place():
    hits = {
        "m": [("rA1", 0.99), ("rA2", 0.98)],
        "tie": [("rA1", 0.99), ("rB1", 0.99)],
        "p": [("rC1", 0.90)],
    }
    record_unit = {"rA1": "A", "rA2": "A", "rB1": "B", "rC1": "C"}
    rows = classify(hits, ["m", "tie", "p", "none"], record_unit, {"A": "G1", "B": "G1", "C": "G2"},
                    {"A", "B", "C"}, match_identity=0.97)
    status = {r["asv_id"]: r["status"] for r in rows}
    assert status == {"m": "matched", "tie": "matched_ambiguous", "p": "placed", "none": "unplaced"}
    tree = load()
    out = {r["asv_id"]: r for r in place_all(tree, rows, height="rate", rate=0.01)}
    assert out["m"]["tip"] == "A"
    assert out["p"]["attach_age"] == "5.0000"  # (1 - 0.90) / (2 * 0.01)
    assert out["tie"]["attach_age"] == "2.0000"  # at the MRCA of A and B
    assert is_ultrametric(tree)


@pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch not installed")
def test_vsearch_hits_fragment_against_full_length():
    ref = "ATGGCTAGCTAGGATCGATCGTTAGCTAGCTAGGCTAGCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTAGCTAGCATGCATCG" * 2
    hits = vsearch_hits([("frag", ref[30:150])], [("BOLD:X", ref)], min_identity=0.9)
    assert hits["frag"][0] == ("BOLD:X", 1.0)


# The placement functions as they were before TreeIndex: every lookup scans the tree. Kept as the reference the
# index is compared with.

def _scan_age(node):
    age = 0.0
    while not node.is_leaf():
        node = node.child_nodes()[0]
        age += node.edge.length or 0.0
    return age


def _scan_mrca(tree, labels):
    paths = []
    for label in labels:
        node, path = tree.find_node_with_taxon_label(label), []
        while node is not None:
            path.append(node)
            node = node.parent_node
        paths.append(path)
    common = set(paths[0]).intersection(*map(set, paths[1:]))
    return next(n for n in paths[0] if n in common)


def _scan_pair(tree, anchor, tip):
    parent, joint = anchor.parent_node, dendropy.Node()
    joint.paired_213 = True  # the scans mark the nodes they make; the index keeps its own list
    if parent is None:
        tree.seed_node = joint
    else:
        position = parent.child_nodes().index(anchor)
        parent.remove_child(anchor)
        parent.insert_child(position, joint)
        joint.edge.length = anchor.edge.length
    joint.add_child(anchor)
    anchor.edge.length = 0.0
    joint.add_child(tip)
    tip.edge.length = 0.0


def _scan_attach(tree, label, anchor, age):
    tip = dendropy.Node(taxon=tree.taxon_namespace.require_taxon(label=label))
    node, node_age = anchor, _scan_age(anchor)
    if age <= node_age and anchor.is_leaf():  # #213: the tip stays a tip, paired with the new one
        _scan_pair(tree, anchor, tip)
        return node_age
    if age > node_age:
        while node.parent_node is not None:
            parent_age = node_age + (node.edge.length or 0.0)
            if age < parent_age:
                parent, joint = node.parent_node, dendropy.Node()
                parent.remove_child(node)
                parent.add_child(joint)
                joint.edge.length = parent_age - age
                joint.add_child(node)
                node.edge.length = age - node_age
                joint.add_child(tip)
                tip.edge.length = age
                return age
            node, node_age = node.parent_node, parent_age
    if node.is_leaf():  # a tree of one tip (#213)
        _scan_pair(tree, node, tip)
        return node_age
    node.add_child(tip)
    tip.edge.length = node_age
    return node_age


def _scan_genus_stem(tree, label, genus_units, fraction):
    labels = [u for u in genus_units if tree.find_node_with_taxon_label(u) is not None]
    if not labels:
        return None
    crown = _scan_mrca(tree, labels)
    # a tip paired at its own age (#213) handed its stem to the node made above it
    while crown.parent_node is not None and getattr(crown.parent_node, "paired_213", False):
        crown = crown.parent_node
    if crown.parent_node is None:
        return None
    crown_age = _scan_age(crown)
    stem_age = crown_age + (crown.edge.length or 0.0)
    return _scan_attach(tree, label, crown, crown_age + fraction * (stem_age - crown_age))


def _random_tree(rng, n):
    """An ultrametric newick of ``n`` tips, with polytomies, joined at random."""
    nodes, height = [(f"u{i}", 0.0) for i in range(n)], 0.0
    while len(nodes) > 1:
        height += rng.random()
        picked = [nodes.pop(rng.randrange(len(nodes))) for _ in range(min(len(nodes), rng.choice((2, 2, 2, 3))))]
        nodes.append(("(" + ",".join(f"{s}:{height - h!r}" for s, h in picked) + ")", height))
    return nodes[0][0] + ";"


@pytest.mark.parametrize("seed", range(12))
@pytest.mark.parametrize("height", ["rate", "terminal"])
def test_index_gives_the_tree_of_the_scans(seed, height):
    """Same ages and the same newick, byte for byte, as with a scan of the tree per lookup; both passes of
    place_units on one index, with genera whose units were themselves placed or are not in the tree."""
    rng = random.Random(seed)
    newick = _random_tree(rng, 60)
    units = [f"u{i}" for i in range(60)]
    rows = []
    for i in range(80):
        status = rng.choice(("placed", "placed", "placed", "matched_ambiguous", "unplaced"))
        near = rng.sample(units, rng.choice((1, 1, 2, 4)) if status == "placed" else 3)
        rows.append({"asv_id": f"q{i}", "status": status, "units": [] if status == "unplaced" else near,
                     "identity": None if status == "unplaced" else rng.choice((1.0, rng.uniform(0.8, 1.0))),
                     "genus": ""})
    unplaced = [r["asv_id"] for r in rows if r["status"] == "unplaced"]
    genera = {u: rng.sample(units + [r["asv_id"] for r in rows] + ["absent"], rng.choice((1, 2, 6)))
              for u in unplaced}
    genera[unplaced[0]] = ["absent"]

    old = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    ages = []
    for r in rows:
        if r["status"] == "unplaced":
            continue
        anchor = _scan_mrca(old, r["units"])
        if r["status"] == "matched_ambiguous":
            age = 0.0
        elif height == "rate":
            age = (1.0 - r["identity"]) / (2.0 * 0.01)
        else:
            age = _scan_age(anchor) + 0.5 * (anchor.edge.length or 0.0)
        ages.append(f"{_scan_attach(old, r['asv_id'], anchor, age):.4f}")
    stems = [_scan_genus_stem(old, u, genera[u], 0.5) for u in unplaced]

    new = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    index = TreeIndex(new)
    placed = place_all(new, rows, height=height, rate=0.01, index=index)
    assert [p["attach_age"] for p in placed if p["attach_age"]] == ages
    assert [attach_to_genus_stem(new, u, genera[u], 0.5, index=index) for u in unplaced] == stems
    assert stems[0] is None
    assert new.as_string(schema="newick") == old.as_string(schema="newick")


def test_placement_does_not_scan_the_tree(monkeypatch):
    """The cost per tip must not grow with the tree (#150): no lookup by label in the tree or its namespace."""
    def scan(*args, **kwargs):
        raise AssertionError("a scan of the whole tree")
    tree = load()
    monkeypatch.setattr(dendropy.Tree, "find_node_with_taxon_label", scan)
    monkeypatch.setattr(dendropy.TaxonNamespace, "require_taxon", scan)
    index = TreeIndex(tree)
    rows = [{"asv_id": "p", "status": "placed", "units": ["A"], "identity": 0.9, "genus": "G1"},
            {"asv_id": "t", "status": "matched_ambiguous", "units": ["A", "B"], "identity": 1.0, "genus": "G1"}]
    place_all(tree, rows, rate=0.01, index=index)
    assert attach_to_genus_stem(tree, "s", ["A", "B"], index=index) is not None
    assert {"p", "t", "s"} <= {leaf.taxon.label for leaf in tree.leaf_node_iter()}



@pytest.mark.parametrize("label", ["A", "a"])
def test_a_label_already_in_the_tree_keeps_its_taxon_as_with_require_taxon(label):
    """Placing a unit whose label is already in the tree (or differs only in case) reuses the namespace's taxon
    and leaves lookups of the existing label on the original tip, as require_taxon did; with a warning."""
    old, new = load(), load()
    _scan_attach(old, label, old.find_node_with_taxon_label("C"), 5.0)
    index = TreeIndex(new)
    with pytest.warns(UserWarning, match="already in the tree's namespace"):
        index.attach(label, index.leaf["C"], 5.0)
    assert new.as_string(schema="newick") == old.as_string(schema="newick")
    assert len(new.taxon_namespace) == len(old.taxon_namespace) == 3
    assert index.leaf["A"] is new.find_node_with_taxon_label("A")
    assert index.mrca(["A", "B"]) is index.leaf["A"].parent_node


def test_a_new_label_gives_no_warning(recwarn):
    index = TreeIndex(load())
    index.attach("D", index.leaf["C"], 5.0)
    assert not [w for w in recwarn if "namespace" in str(w.message)]
    assert index.taxon["d"].label == "D"


def test_the_placement_rate_is_kept_apart_from_the_crown_rate():
    """#222 review: placement heights come from raw identity, whatever scale crown ages are on."""
    from timegraft.placement import placement_rate
    assert placement_rate({"crown_age": {"rate": 0.02}, "placement": {"rate": 0.0115}}) == 0.0115
    assert placement_rate({"crown_age": {"rate": 0.02}, "placement": {}}) == 0.02  # as before #222
    assert placement_rate({"crown_age": {"rate": 0.02}, "placement": {"rate": None}}) == 0.02
    assert placement_rate({"placement": {}}) is None


# #213: a unit attached at age 0 to a tip must not turn that tip into an internal node

EXAMPLE = "((A:2,B:2):8,C:10);"


def _example():
    return dendropy.Tree.get(data=EXAMPLE, schema="newick", rooting="force-rooted")


def _tips(tree):
    return sorted(leaf.taxon.label for leaf in tree.leaf_node_iter())


def test_identity_one_keeps_the_nearest_unit_a_tip():
    tree = _example()
    rows = [{"asv_id": "q", "status": "placed", "units": ["A"], "identity": 1.0, "genus": ""}]
    placed = place_all(tree, rows, height="rate", rate=0.0115)
    assert placed[0]["attach_age"] == "0.0000"
    assert _tips(tree) == ["A", "B", "C", "q"]
    assert tree.as_string(schema="newick", suppress_rooting=True).strip() == \
        "(((A:0.0,q:0.0):2.0,B:2.0):8.0,C:10.0);"
    assert is_ultrametric(tree)


def test_just_below_identity_one_is_unchanged():
    tree = _example()
    rows = [{"asv_id": "q", "status": "placed", "units": ["A"], "identity": 0.9999, "genus": ""}]
    place_all(tree, rows, height="rate", rate=0.01)
    a, q = tree.find_node_with_taxon_label("A"), tree.find_node_with_taxon_label("q")
    assert a.parent_node is q.parent_node and a.parent_node.parent_node.parent_node is tree.seed_node
    assert a.edge.length == pytest.approx(0.005) and q.edge.length == pytest.approx(0.005)
    assert a.parent_node.edge.length == pytest.approx(1.995)


def test_zero_length_terminal_edge_with_height_terminal():
    tree = dendropy.Tree.get(data="((A:0,B:0):10,C:10);", schema="newick", rooting="force-rooted")
    rows = [{"asv_id": "q", "status": "placed", "units": ["A"], "identity": 0.9, "genus": ""}]
    place_all(tree, rows, height="terminal", terminal_fraction=0.5)
    assert _tips(tree) == ["A", "B", "C", "q"]
    assert is_ultrametric(tree)


def test_genus_stem_of_a_single_unit_on_a_zero_length_edge():
    tree = dendropy.Tree.get(data="((A:0,B:0):10,C:10);", schema="newick", rooting="force-rooted")
    # genus of A alone, whose stem (the edge above its tip) has length 0
    age = attach_to_genus_stem(tree, "A_odd", ["A"], 0.5)
    assert age == 0.0
    assert _tips(tree) == ["A", "A_odd", "B", "C"]
    assert is_ultrametric(tree)


def test_two_units_at_identity_one_to_the_same_tip():
    tree = _example()
    index = TreeIndex(tree)
    rows = [{"asv_id": q, "status": "placed", "units": ["A"], "identity": 1.0, "genus": ""} for q in ("q", "r")]
    place_all(tree, rows, height="rate", rate=0.0115, index=index)
    assert _tips(tree) == ["A", "B", "C", "q", "r"]
    assert all(leaf.is_leaf() for leaf in index.leaf.values())
    assert is_ultrametric(tree)


@pytest.mark.parametrize("age", [0.0, 0.1])
def test_a_tree_of_one_tip(age):
    """Its tip stays a tip whatever the age asked for: the age of the tree's only node is 0 (#213)."""
    for attach_with in ("index", "scan"):
        tree = dendropy.Tree.get(data="A;", schema="newick", rooting="force-rooted")
        if attach_with == "index":
            index = TreeIndex(tree)
            assert index.attach("q", index.leaf["A"], age) == 0.0
        else:
            assert _scan_attach(tree, "q", tree.find_node_with_taxon_label("A"), age) == 0.0
        assert _tips(tree) == ["A", "q"]
        assert tree.as_string(schema="newick", suppress_rooting=True).strip() == "(A:0.0,q:0.0);"


@pytest.mark.parametrize("repeats", [1, 3])
def test_genus_stem_after_a_unit_at_identity_one_to_the_genus_tip(repeats):
    """A genus of one unit A, with q (and more) placed at identity 1.0 next to it, keeps the stem of A for a
    set-aside unit: halfway along A's 2 Ma stem is 1 Ma, not 0 (#213, review of PR 225)."""
    for attach_with in ("index", "scan"):
        tree = _example()
        index = TreeIndex(tree)
        for i in range(repeats):
            rows = [{"asv_id": f"q{i}", "status": "placed", "units": ["A"], "identity": 1.0, "genus": ""}]
            if attach_with == "index":
                place_all(tree, rows, height="rate", rate=0.0115, index=index)
            else:
                _scan_attach(tree, f"q{i}", tree.find_node_with_taxon_label("A"), 0.0)
        if attach_with == "index":
            age = attach_to_genus_stem(tree, "S", ["A"], 0.5, index=index)
        else:
            age = _scan_genus_stem(tree, "S", ["A"], 0.5)
        assert age == pytest.approx(1.0)
        assert _tips(tree) == sorted(["A", "B", "C", "S"] + [f"q{i}" for i in range(repeats)])
        assert is_ultrametric(tree)
        s = tree.find_node_with_taxon_label("S")
        assert s.edge.length == pytest.approx(1.0)
        assert TreeIndex.age(s.parent_node) == pytest.approx(1.0)
        assert s.parent_node.parent_node is tree.find_node_with_taxon_label("B").parent_node


def test_a_zero_length_stem_from_the_start_still_gives_age_0():
    """Only the nodes made by pairing are looked through: a genus tip whose own stem has length 0 in the tree
    as given still gives a stem age of 0, also after a unit at identity 1.0 is paired with it."""
    tree = dendropy.Tree.get(data="((A:0,B:0):10,C:10);", schema="newick", rooting="force-rooted")
    index = TreeIndex(tree)
    place_all(tree, [{"asv_id": "q", "status": "placed", "units": ["A"], "identity": 1.0, "genus": ""}],
              height="rate", rate=0.0115, index=index)
    assert attach_to_genus_stem(tree, "S", ["A"], 0.5, index=index) == 0.0
    assert _tips(tree) == ["A", "B", "C", "S", "q"]
    assert is_ultrametric(tree)