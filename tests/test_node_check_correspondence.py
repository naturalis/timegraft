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


def _fetch(ab_age=40.0):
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
            age, taxon, ttid = ab_age, 32, 5
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon, "mrca_ttid": ttid,
                "time_estimates": "{" + str(age) + "}"}

    return fetch


def _date(mode, correspondence="report", clade_check=None, with_e=False, ab_age=40.0, **settings):
    newick = "(((A,B),C),(D,E));" if with_e else "(((A,B),C),D);"
    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    ids = {"A": 101, "B": 102, "C": 103, "D": 104, **({"E": 105} if with_e else {})}
    nc = {"mode": mode, "probes": 3, "correspondence": correspondence, **settings}
    _, report = date_topology(tree, ids, TimeTree(fetch=_fetch(ab_age)), per_side=2, node_check=nc,
                              lineage=lineage, clade_check=clade_check, interpolation="even")
    return {r["example_genera"]: r for r in report}


def _wide(node, ncbi_id):
    """Whole clades: the enclosing taxon 31 holds 5 genera of the synthesis, 3 of them outside A's clade."""
    genera = {l.taxon.label for l in node.leaf_iter()}
    if genera == {"A"} and str(ncbi_id) == "31":
        return {"clade": 2, "taxon": 5, "both": 2, "missing": 0.0, "outside": 0.6}
    return {"clade": 10, "taxon": 10, "both": 10, "missing": 0.0, "outside": 0.0}


def test_safe_enclosing_taxon_is_within_on_the_run():
    ab = _date("bound")["A;B"]
    assert "31(remapped,safe)" in ab["timetree_picks"] and ab["timetree_correspondence"] == "safe"
    assert ab["timetree_node_check"] == "match"
    assert ab["timetree_correspondence_check"] == "within;31=?"
    assert ab["timetree_check_use"] == "" and float(ab["age"]) == pytest.approx(40.0)
    # a node asked with its genera's own taxa only
    assert _date("bound", with_e=True)["D;E"]["timetree_correspondence_check"] == "own"


def test_whole_clades_find_an_enclosing_taxon_that_reaches_beyond_its_side():
    by = _date("bound", basis="clade", clade_check=_wide)
    ab = by["A;B"]
    assert ab["timetree_correspondence_check"] == "wider;31=0.600"
    # report: recorded, the answer stays a calibration
    assert ab["timetree_check_use"] == "" and float(ab["age"]) == pytest.approx(40.0)
    # check: an upper bound. 40 holds against the interpolated age (25), so it changes nothing
    checked = _date("bound", "check", basis="clade", clade_check=_wide)["A;B"]
    assert checked["timetree_check_use"] == "upper_bound"
    assert float(checked["age"]) == pytest.approx(25.0)
    # an answer of 10 Ma is broken by the interpolated age, and becomes a calibration at the bound
    broken = _date("bound", "check", basis="clade", clade_check=_wide, ab_age=10.0)["A;B"]
    assert broken["timetree_check_use"] == "upper_bound:used"
    assert float(broken["age"]) == pytest.approx(10.0, rel=0.05)
    # within the tolerance, the taxon stands for its side
    loose = _date("bound", "check", basis="clade", clade_check=_wide, tolerance=0.7)["A;B"]
    assert loose["timetree_correspondence_check"] == "within;31=0.600" and loose["timetree_check_use"] == ""


def test_correspondence_follows_the_mode():
    reject = _date("reject", "check", basis="clade", clade_check=_wide)["A;B"]
    assert reject["timetree_check_use"] == "rejected"
    down = _date("downweight", "check", basis="clade", clade_check=_wide)["A;B"]
    assert down["timetree_check_use"] == "downweighted" and float(down["age"]) == pytest.approx(40.0)
    # report never changes an age, with either setting
    assert _date("report", "check", basis="clade", clade_check=_wide)["A;B"]["timetree_check_use"] == ""


def test_indeterminate_taxon_is_wider_on_the_run():
    # E has no lineage, so 31 may hold it: indeterminate
    ab = _date("reject", "check", with_e=True)["A;B"]
    assert ab["timetree_correspondence"] == "indeterminate"
    assert ab["timetree_correspondence_check"] == "wider;31=?"
    assert ab["timetree_check_use"] == "rejected"
    assert _date("reject", with_e=True)["A;B"]["timetree_check_use"] == ""


def test_an_answer_found_wider_by_correspondence_is_not_attached():
    ab = _date("attach", "check", with_e=True)["A;B"]
    assert ab["timetree_check_use"] == "rejected" and ab["calibration_from"] == ""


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
