"""What the node check does with an answer asked with an enclosing taxon (#204, after the picks of #210)."""

import dendropy
import pytest

from timegraft.backbone_build import date_topology
from timegraft.timetree import TimeTree

# NCBI 1 > 10 > 30 > 32 > 31 > A (101); 32 > B (102); 30 > C (103); 10 > D (104). TimeTree does not hold A
# and answers with 31 in its place, an enclosing taxon that holds no other genus of the run. E (105) has no
# lineage. The backbone is (((A,B),C),D), or with E (((A,B),C),(D,E)).
LINEAGE = {"101": ["1", "10", "30", "32", "31", "101"], "102": ["1", "10", "30", "32", "102"],
           "103": ["1", "10", "30", "103"], "104": ["1", "10", "104"], "31": ["1", "10", "30", "32", "31"],
           "32": ["1", "10", "30", "32"], "30": ["1", "10", "30"], "10": ["1", "10"], "1": ["1"]}


def lineage(taxon):
    return LINEAGE.get(str(taxon))


def _fetch(ab_age=40.0, ab_taxon=32):
    def fetch(url, payload=None):
        ids = [int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")]
        if ids == [101]:  # asked on its own: TimeTree holds 31 in its place
            return {"found_ids": [], "remapped_ids": [{"original_id": 101, "remapped_id": 31}],
                    "precomputed_age": None}
        if len(ids) == 1:
            return {"found_ids": ids, "precomputed_age": None, "taxon_id": ids[0]}
        s = set(ids)
        if s <= {104, 105}:
            age, taxon, ttid = 20.0, 0, 7
        elif 104 in s or 105 in s:
            age, taxon, ttid = 100.0, 10, 1
        elif 103 in s:
            age, taxon, ttid = 50.0, 30, 3
        else:
            age, taxon, ttid = ab_age, ab_taxon, 5
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon, "mrca_ttid": ttid,
                "time_estimates": "{" + str(age) + "}"}

    return fetch


def _date(mode, correspondence="report", clade_check=None, with_e=False, ab_age=40.0, ab_taxon=32, **settings):
    newick = "(((A,B),C),(D,E));" if with_e else "(((A,B),C),D);"
    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    ids = {"A": 101, "B": 102, "C": 103, "D": 104, **({"E": 105} if with_e else {})}
    nc = {"mode": mode, "probes": 3, "correspondence": correspondence, **settings}
    _, report = date_topology(tree, ids, TimeTree(fetch=_fetch(ab_age, ab_taxon)), per_side=2, node_check=nc,
                              lineage=lineage, clade_check=clade_check, interpolation="even")
    return {r["example_genera"]: r for r in report}


def _clades(parent_share, side_share=0.0):
    """Whole clades: the share of the enclosing taxon 31's genera outside the node of A and B, and outside A's
    own clade; every other comparison matches."""
    def check(node, ncbi_id):
        genera = {l.taxon.label for l in node.leaf_iter()}
        if str(ncbi_id) == "31" and genera == {"A", "B"}:
            return {"clade": 4, "taxon": 5, "both": 4, "missing": 0.0, "outside": parent_share}
        if str(ncbi_id) == "31" and genera == {"A"}:
            return {"clade": 2, "taxon": 5, "both": 2, "missing": 0.0, "outside": side_share}
        return {"clade": 10, "taxon": 10, "both": 10, "missing": 0.0, "outside": 0.0}
    return check


def test_safe_enclosing_taxon_is_within_on_the_run():
    ab = _date("bound")["A;B"]
    assert "31(remapped,safe)" in ab["timetree_picks"] and ab["timetree_correspondence"] == "safe"
    assert ab["timetree_node_check"] == "match" and ab["timetree_check_evidence"] == "taxon"
    assert ab["timetree_correspondence_check"] == "within;31(remapped):within=?"
    assert ab["timetree_check_use"] == "" and float(ab["age"]) == pytest.approx(40.0)
    # a node asked with its genera's own taxa only
    assert _date("bound", with_e=True)["D;E"]["timetree_correspondence_check"] == "own"


def test_taxon_leaking_into_another_child_of_the_same_node_keeps_the_answer():
    # 31 holds genera of B's side, but none outside the node of A and B: the answer still dates that node
    ab = _date("bound", "check", basis="clade", clade_check=_clades(0.0, 0.6), ab_taxon=0)["A;B"]
    assert ab["timetree_correspondence_check"] == "side_leak;31(remapped):side_leak=0.000"
    assert ab["timetree_check_use"] == "" and float(ab["age"]) == pytest.approx(40.0)


def test_taxon_reaching_outside_the_node_makes_an_unchecked_answer_an_upper_bound():
    # an unnamed answer: on whole clades only what its ancestor lacks can be told, so the node check is
    # unchecked, and the enclosing taxon reaching outside the node is the only evidence of where it lies
    by = lambda mode, corr="check", **k: _date(mode, corr, basis="clade", clade_check=_clades(0.6), ab_taxon=0,
                                               **k)["A;B"]
    ab = by("bound", "report")
    assert ab["timetree_clade_check"].startswith("unchecked")
    assert ab["timetree_correspondence_check"] == "outside_parent;31(remapped):outside_parent=0.600"
    assert ab["timetree_check_use"] == "" and float(ab["age"]) == pytest.approx(40.0)
    checked = by("bound")
    assert checked["timetree_correspondence_check"].startswith("outside_parent;used")
    assert checked["timetree_check_use"] == "upper_bound" and float(checked["age"]) == pytest.approx(25.0)
    broken = by("bound", ab_age=10.0)
    assert broken["timetree_check_use"] == "upper_bound:used" and float(broken["age"]) == pytest.approx(10.0, rel=0.05)
    assert by("reject")["timetree_check_use"] == "rejected"
    assert by("downweight")["timetree_check_use"] == "downweighted"
    assert by("report")["timetree_check_use"] == ""
    # within the tolerance, the taxon keeps the answer at the node
    assert by("bound", tolerance=0.7)["timetree_correspondence_check"].startswith("within")


def test_correspondence_does_not_override_a_node_check_that_matches():
    # TimeTree names 32, whose whole clade is the node's: direct evidence that it dated the node
    ab = _date("bound", "check", basis="clade", clade_check=_clades(0.6))["A;B"]
    assert ab["timetree_clade_check"].startswith("match")
    assert ab["timetree_correspondence_check"].startswith("outside_parent;contradicts_match")
    assert ab["timetree_check_use"] == "" and float(ab["age"]) == pytest.approx(40.0)


def test_indeterminate_taxon_is_unknown_not_wider():
    # E has no lineage, so 31 may hold it: that is no evidence either way
    ab = _date("bound", "check", with_e=True)["A;B"]
    assert ab["timetree_correspondence"] == "indeterminate"
    assert ab["timetree_correspondence_check"] == "unknown;31(remapped):unknown=?"
    assert ab["timetree_check_use"] == ""


def test_enclosing_pick_dropped_from_the_answer_is_no_evidence():
    tree = dendropy.Tree.get(data="((A,B),C);", schema="newick", rooting="force-rooted")
    node = tree.seed_node.child_nodes()[0]
    picks = [[{"genus": "A", "asked": 101, "taxon": 31, "resolved": "remapped", "membership": "safe",
               "via": "genus"}], [{"genus": "B", "asked": 102, "taxon": 102, "resolved": "self",
                                   "membership": "own"}]]
    from timegraft.backbone_build import _correspondence_check
    dropped = _correspondence_check(node, picks, [102], "clade", _clades(0.6), 0.1)
    assert dropped == {"outcome": "dropped", "taxa": [(31, "remapped", "dropped", None)]}
    kept = _correspondence_check(node, picks, [31, 102], "clade", _clades(0.6), 0.1)
    assert kept["outcome"] == "outside_parent"
    # a higher taxon keeps its provenance
    picks[0][0]["via"] = "higher"
    assert _correspondence_check(node, picks, [31, 102], "run", None, 0.1)["taxa"] == [(31, "higher", "within", None)]


def test_off_records_nothing_and_unknown_setting_is_refused():
    assert _date("off")["A;B"]["timetree_correspondence_check"] == ""
    with pytest.raises(ValueError, match="correspondence"):
        _date("bound", "bound")


def test_probes_send_a_taxon_timetree_holds_not_the_bare_genus_id():
    # every genus is sent by a species (1011, 1021, ...); a genus id beside species ids is what TimeTree
    # replaces by an ancestor and drops ids for (#208), so a probe sends the species too
    lin = {**LINEAGE, **{f"{g}1": LINEAGE[str(g)] + [f"{g}1"] for g in (101, 102, 103, 104)}}
    asked = []

    def fetch(url, payload=None):
        ids = [int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")]
        asked.append(ids)
        if len(ids) == 1:
            return {"found_ids": ids, "precomputed_age": None, "taxon_id": ids[0]}
        s = set(ids)
        if 1041 in s:
            age, ttid = 100.0, 1
        elif 1031 in s:
            age, ttid = 50.0, 3
        else:
            age, ttid = 40.0, 5
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": 0, "mrca_ttid": ttid,
                "time_estimates": "{" + str(age) + "}"}

    tree = dendropy.Tree.get(data="(((A,B),C),D);", schema="newick", rooting="force-rooted")
    ids = {g: [i, i * 10 + 1] for g, i in {"A": 101, "B": 102, "C": 103, "D": 104}.items()}
    _, report = date_topology(tree, ids, TimeTree(fetch=fetch), per_side=2, node_check={"mode": "report"},
                              lineage=lambda t: lin.get(str(t)), interpolation="even")
    # the root's answer is unnamed and its NCBI ancestor (10) holds C: C is probed, by its species
    assert report[0]["timetree_probes"] == "C:in"
    assert [1011, 1021, 1031, 1041] in asked
    assert not any(103 in q for q in asked if len(q) > 1)
