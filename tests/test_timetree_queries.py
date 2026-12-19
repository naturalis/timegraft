"""How backbone queries are composed, against TimeTree's recorded behaviour (#208)."""

import json
from pathlib import Path

import dendropy

from timegraft.backbone_build import _side
from timegraft.timetree import TimeTree

FIXTURE = json.loads((Path(__file__).parent / "data" / "timetree_mrca_208.json").read_text())["answers"]

# Scomber, Pomatomus and Centrolophus: genus id first, then species ids
NCBI = {"Scomber": [13675, 13676, 13677], "Pomatomus": [75033, 94948], "Centrolophus": [316129, 316130]}


def _recorded(url, payload=None):
    ids = url.split("/mrca/id/")[1].split("/")[0]
    key = "+".join(str(i) for i in sorted(int(i) for i in ids.split("+")))
    return FIXTURE[key]


def test_fixture_records_the_two_behaviours():
    # a species sent with its own genus is reported missing, the genus kept
    assert FIXTURE["13675+13676"]["found_ids"] == [13675]
    # TimeTree knows Pomatomus, but drops it next to some other ids
    assert 75033 in FIXTURE["9606+75033"]["found_ids"]
    for key in ("13677+75033", "13675+75033", "75033+316129"):
        assert 75033 in FIXTURE[key]["missing_ids"]
    # together they take Pomatomus out of a query as _side used to build it
    assert set(FIXTURE["13675+13676+75033+94948+316129+316130"]["found_ids"]) == {13675, 316129}
    # sent as a species, Pomatomus is found and the split dated
    assert FIXTURE["13675+94948"]["found_ids"] == [13675, 94948]


def _node(newick):
    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    return tree


def test_side_sends_species_without_their_genus():
    tree = _node("((Scomber,Centrolophus),Pomatomus);")
    sides = [_side(c, NCBI, per_side=2, per_genus=3) for c in tree.seed_node.child_node_iter()]
    ids = {i for s in sides for i in s}
    assert not ids & {13675, 75033, 316129}  # no genus id where the genus has species
    assert {13676, 13677, 94948, 316130} <= ids


def test_side_sends_genus_id_when_there_are_no_species():
    tree = _node("(A,B);")
    ncbi = {"A": [11], "B": 12}
    sides = [_side(c, ncbi, per_side=2, per_genus=3) for c in tree.seed_node.child_node_iter()]
    assert sides == [[11], [12]]
    # a later attempt with no other genera to turn to sends nothing new
    assert [_side(c, ncbi, per_side=2, attempt=1) for c in tree.seed_node.child_node_iter()] == [[], []]


def test_side_genus_ids_only_with_per_genus_zero():
    tree = _node("(Scomber,Pomatomus);")
    sides = [_side(c, NCBI, per_side=1, per_genus=0) for c in tree.seed_node.child_node_iter()]
    assert sides == [[13675], [75033]]


def test_side_newly_picked_genus_starts_at_its_first_species():
    tree = _node("((A,B,C),D);")
    ncbi = {"A": [1, 11], "B": [2, 21], "C": [3, 31], "D": [4, 41]}
    left = tree.seed_node.child_nodes()[0]
    picks = {tuple(_side(left, ncbi, per_side=2, attempt=a, per_genus=3)) for a in range(3)}
    assert all(p for p in picks)  # every attempt still has ids for the side
    assert not {i for p in picks for i in p} & {1, 2, 3}


def test_pomatomus_node_is_answered_with_species_ids():
    """Iberian backbone node n166, ((Centrolophus, Scomber), Pomatomus), on the recorded answers."""
    tt = TimeTree(fetch=_recorded)
    # the old composition: genus ids with their species; Pomatomus is lost
    assert tt.split_age([[13675, 13676, 316129, 316130], [75033, 94948]]) is None
    # with Pomatomus sent as its species, as _side now does, both sides are found
    assert tt.split_age([[13675], [94948]]) == 49.5
