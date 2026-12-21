"""What the node check does with an answer that dates another node (#123)."""

import dendropy
import numpy as np
import pytest

from timegraft.backbone_build import _bound_side, age_fit_summary, date_topology
from timegraft.otol_static import CladeCheck, SynthTree
from timegraft.timetree import TimeTree

# as in test_ttcheck: NCBI 1 > 10 > 30 > A (101), B (102), C (103); 10 > D (104). The backbone is
# (((A,B),C),D), so NCBI's taxon 30 is the node of A, B and C.
LINEAGE = {"101": ["1", "10", "30", "101"], "102": ["1", "10", "30", "102"], "103": ["1", "10", "30", "103"],
           "104": ["1", "10", "104"], "30": ["1", "10", "30"], "10": ["1", "10"], "1": ["1"]}
IDS = {"A": 101, "B": 102, "C": 103, "D": 104}


def lineage(taxon):
    return LINEAGE.get(str(taxon))


def _fetch(ab_age=40.0, abc_answers=True):
    """TimeTree's answers: root 100 (taxon 10), the node of A, B and C 50 (taxon 30), and for A and B
    ``ab_age``, reported as taxon 30: the answer dates the node of A, B and C, so it is wider. Without
    ``abc_answers`` TimeTree has no answer for the node of A, B and C."""

    def fetch(url, payload=None):
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        if 104 in ids:
            age, taxon, ttid = 100.0, 10, 1
        elif 103 in ids:
            if not abc_answers:
                return {"error": "MRCA node not found"}
            age, taxon, ttid = 50.0, 30, 3
        else:
            age, taxon, ttid = ab_age, 30, 5
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon, "mrca_ttid": ttid,
                "time_estimates": "{" + str(age) + "}"}

    return fetch


def _date(mode, clade_check=None, **kwargs):
    tree = dendropy.Tree.get(data="(((A,B),C),D);", schema="newick", rooting="force-rooted")
    settings = {"mode": mode, "probes": 3, **{k: v for k, v in kwargs.items() if k in ("basis", "tolerance")}}
    fetch = _fetch(**{k: v for k, v in kwargs.items() if k in ("ab_age", "abc_answers")})
    _, report = date_topology(tree, dict(IDS), TimeTree(fetch=fetch), per_side=2, node_check=settings,
                              lineage=lineage, clade_check=clade_check, interpolation="even")
    by = {r["example_genera"]: r for r in report if int(r["n_genera"]) < 4}
    by["root"] = report[0]
    return by


def test_bound_that_holds_is_not_used():
    # the wider answer (40) is an upper bound on the node of A and B; interpolated between 0 and 50 it is 25
    ab = _date("bound")["A;B"]
    assert ab["timetree_node_check"] == "wider" and ab["timetree_check_use"] == "upper_bound"
    assert ab["source"] == "interpolated_timetree_other_node" and ab["calibration_sigma"] == ""
    assert float(ab["age"]) == pytest.approx(25.0)


def test_broken_bound_becomes_a_calibration():
    # a wider answer of 10 Ma: interpolation would put the node at 25, older than the node TimeTree dated
    ab = _date("bound", ab_age=10.0)["A;B"]
    assert ab["timetree_check_use"] == "upper_bound:used"
    assert ab["source"].startswith("timetree_bound") and ab["calibration_sigma"] != ""
    assert float(ab["age"]) == pytest.approx(10.0, rel=0.05)
    # rejected, the same answer leaves the node at 25
    assert float(_date("reject", ab_age=10.0)["A;B"]["age"]) == pytest.approx(25.0)


def test_downweight_keeps_the_answer_with_a_larger_sigma():
    report, down = _date("report")["A;B"], _date("downweight")["A;B"]
    assert down["timetree_check_use"] == "downweighted" and float(down["age"]) == pytest.approx(40.0)
    assert float(down["calibration_sigma"]) == pytest.approx(3 * float(report["calibration_sigma"]), rel=1e-3)


def test_attach_moves_a_named_answer_to_its_own_node():
    # TimeTree has no answer for the node of A, B and C; the answer for A and B names taxon 30, which holds
    # exactly A, B and C of the run, so it dates that node
    by = _date("attach", abc_answers=False)
    ab, abc = by["A;B"], by["A;B;C"]
    assert ab["timetree_check_use"].startswith("attached_to:") and ab["timetree_check_use"].endswith(abc["node"])
    assert abc["calibration_from"] == ab["node"] and abc["source"].startswith("timetree_attached")
    assert float(abc["age"]) == pytest.approx(40.0)
    assert float(ab["age"]) < 40.0  # interpolated below the node it was moved to


def test_attach_does_not_replace_an_answer_of_its_own():
    # the node of A, B and C has its own answer (50), which matches: the wider answer is rejected instead
    by = _date("attach")
    assert by["A;B"]["timetree_check_use"] == "rejected"
    assert by["A;B;C"]["calibration_from"] == "" and float(by["A;B;C"]["age"]) == pytest.approx(50.0)


def test_clade_basis_judges_whole_clades():
    # whole clades: the clade of A and B in the synthesis holds 10 genera, NCBI's taxon 30 holds 40, 10 of
    # them in the clade. Wider by whole clades too, whatever the run samples
    def check(node, ncbi_id):
        genera = {l.taxon.label for l in node.leaf_iter()}
        if genera == {"A", "B"} and ncbi_id == "30":
            return {"clade": 10, "taxon": 40, "both": 10, "missing": 0.0, "outside": 0.75}
        return {"clade": 10, "taxon": 10, "both": 10, "missing": 0.0, "outside": 0.0}

    by = _date("reject", clade_check=check, basis="clade")
    assert by["A;B"]["timetree_clade_check"] == "wider;missing=0.000;outside=0.750"
    assert by["A;B"]["timetree_check_use"] == "rejected"
    assert by["A;B;C"]["timetree_clade_check"].startswith("match")
    # within the tolerance, the same answer is kept
    loose = _date("reject", clade_check=check, basis="clade", tolerance=0.8)["A;B"]
    assert loose["timetree_clade_check"].startswith("match") and loose["timetree_check_use"] == ""
    assert float(loose["age"]) == pytest.approx(40.0)


def test_clade_basis_needs_the_check_and_settings_are_checked():
    with pytest.raises(ValueError, match="static Open Tree"):
        _date("reject", basis="clade")
    with pytest.raises(ValueError, match="basis"):
        _date("reject", basis="sample")
    with pytest.raises(ValueError, match="attach"):
        _date("attach", clade_check=lambda n, i: None, basis="clade")


def test_clade_check_shares(tmp_path):
    # OTT: life (1) > 10 > 30 > genera 101, 102, 103; 10 > 104 > species 1041. NCBI ids as OTT's sources
    rows = [("1", "", "life", "no rank", "ncbi:1"), ("10", "1", "x", "class", "ncbi:10"),
            ("30", "10", "y", "family", "ncbi:30"), ("101", "30", "A", "genus", "ncbi:101"),
            ("102", "30", "B", "genus", "ncbi:102"), ("103", "30", "C", "genus", ""),
            ("104", "10", "D", "genus", "ncbi:104"), ("1041", "104", "D d", "species", "ncbi:1041")]
    path = tmp_path / "taxonomy.tsv"
    path.write_text("uid\t|\tparent_uid\t|\tname\t|\trank\t|\tsourceinfo\t|\tuniqname\t|\tflags\t|\t\n" + "".join(
        f"{u}\t|\t{p}\t|\t{n}\t|\t{r}\t|\t{s}\t|\t\t|\t\t|\t\n" for u, p, n, r, s in rows))

    class Tax:  # the two arrays SynthTree.tip_genera reads
        parent = np.full(1042, -1)
        is_genus = np.zeros(1042, dtype=bool)

    for u, p, _, r, _ in rows:
        Tax.parent[int(u)] = int(p) if p else -1
        Tax.is_genus[int(u)] = r == "genus"
    # the synthesis puts C next to D: ((A,B),(C,D))
    synth_file = tmp_path / "synth.tre"
    synth_file.write_text("((ott101,ott102)ab,(ott103,ott1041)cd)root;")
    synth = SynthTree(synth_file)
    check = CladeCheck(synth, Tax, path)
    ab = check.shares(synth.index["ab"], 30)
    assert ab == {"clade": 2, "taxon": 3, "both": 2, "missing": 0.0, "outside": pytest.approx(1 / 3)}
    cd = check.shares(synth.index["cd"], "30")
    assert cd["both"] == 1 and cd["missing"] == 0.5
    assert check.shares(synth.index["ab"], 999) is None


def _date_attached(mode, abc_higher=False, abc_adjusted=None, **settings):
    """The node of A, B and C has an answer of its own that dates a wider node (taxon 10 also holds D), and the
    answer for A and B names taxon 30, which holds exactly A, B and C: it is attached to the node of A, B and C.
    With ``abc_higher`` that node's own answer comes from enclosing taxa (800 for A and B, 900 for C); with
    ``abc_adjusted`` it has an adjusted time that differs from its raw one (50)."""

    def fetch(url, payload=None):
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        if 104 in ids:
            age, taxon, ttid, adjusted = 100.0, 10, 1, None
        elif 103 in ids or 900 in ids:
            if abc_higher and 103 in ids:
                return {"error": "MRCA node not found"}
            age, taxon, ttid, adjusted = 50.0, 10, 3, abc_adjusted
        else:
            age, taxon, ttid, adjusted = 40.0, 30, 5, None
        answer = {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon, "mrca_ttid": ttid,
                  "time_estimates": "{" + str(age) + "}"}
        if adjusted:
            answer["adjusted_age"] = adjusted
        return answer

    tree = dendropy.Tree.get(data="(((A,B),C),D);", schema="newick", rooting="force-rooted")
    higher = {"A": [(800, 800)], "B": [(800, 800)], "C": [(900, 900)]} if abc_higher else None
    # the enclosing taxa: 800 holds A and B, 900 holds C, both within taxon 30
    known = {**LINEAGE, "800": ["1", "10", "30", "800"], "900": ["1", "10", "30", "900"]}
    _, report = date_topology(tree, dict(IDS), TimeTree(fetch=fetch), per_side=2, higher=higher,
                              node_check={"mode": mode, "probes": 3}, lineage=lambda t: known.get(str(t)),
                              interpolation="even",
                              **settings)
    by = {r["example_genera"]: r for r in report if int(r["n_genera"]) < 4}
    by["report"] = report
    return by


def test_attached_node_takes_the_weight_of_the_answer_it_takes():
    # the node's own answer, not used, has raw and adjusted times that differ: under timetree_time downweight
    # that answer would have had three times the sigma, but the attached answer has no such disagreement (#123)
    raw = _date_attached("attach", abc_adjusted=120.0, timetree_time={"use": "raw"})
    down = _date_attached("attach", abc_adjusted=120.0, timetree_time={"use": "downweight", "factor": 1.5})
    assert down["A;B;C"]["calibration_from"] == down["A;B"]["node"]
    assert float(down["A;B;C"]["calibration_age"]) == pytest.approx(40.0)
    assert down["A;B;C"]["calibration_sigma"] == raw["A;B;C"]["calibration_sigma"]


def test_attached_node_is_not_treated_as_dated_from_enclosing_taxa():
    # the node's own answer came from enclosing taxa; the answer it takes was a direct one, so the sigma of the
    # calibration is that of a direct answer, without the higher-taxa factor
    by = _date_attached("attach", abc_higher=True)
    assert by["A;B;C"]["timetree_attempt"] == "higher_taxa"
    assert by["A;B;C"]["calibration_from"] == by["A;B"]["node"]
    direct = _date_attached("report")["A;B"]  # the same answer as a calibration of its own node
    assert by["A;B;C"]["calibration_sigma"] == direct["calibration_sigma"]


def test_attached_node_s_own_answer_is_not_also_a_bound():
    # attach_bound: the node's own wider answer would be an upper bound, but the node takes another answer
    by = _date_attached("attach_bound")
    assert by["A;B;C"]["timetree_check_use"] == "rejected"
    assert by["A;B"]["timetree_check_use"].startswith("attached_to:")


def test_age_fit_summary_counts_attached_calibrations():
    # the node of A, B and C has no answer of its own, so no timetree_age: it calibrates with the attached one
    tree = dendropy.Tree.get(data="(((A,B),C),D);", schema="newick", rooting="force-rooted")
    _, report = date_topology(tree, dict(IDS), TimeTree(fetch=_fetch(abc_answers=False)), per_side=2,
                              node_check={"mode": "attach", "probes": 3}, lineage=lineage, interpolation="even")
    calibrated = [r for r in report if r["calibration_sigma"]]
    assert any(r["calibration_from"] and not r["timetree_age"] for r in calibrated)
    assert age_fit_summary(report)["final"]["n"] == len(calibrated)


def test_bounds_need_the_fit():
    for mode in ("bound", "attach_bound"):
        with pytest.raises(ValueError, match="precedence"):
            _date_attached(mode, method="precedence")
    _date_attached("attach", method="precedence")  # attaching moves an answer, which precedence can use


def test_bound_side():
    assert _bound_side(12.0, "upper_bound", 10.0) == 1 and _bound_side(8.0, "upper_bound", 10.0) == -1
    assert _bound_side(8.0, "lower_bound", 10.0) == 1 and _bound_side(12.0, "lower_bound", 10.0) == -1
    assert _bound_side(10.0 * (1 + 1e-9), "upper_bound", 10.0) == 0


def test_bounds_in_use_are_those_the_fit_would_break():
    # with the bound in use, the age lies on the broken side of it or at it, never on its own side: a bound
    # that would pull an age back across itself is released (#123)
    for ab_age in (10.0, 20.0, 40.0):
        ab = _date("bound", ab_age=ab_age)["A;B"]
        side = _bound_side(float(ab["age"]), "upper_bound", ab_age)
        if ab["timetree_check_use"].endswith(":used"):
            assert side >= 0
        else:
            assert side <= 0 and ab["calibration_sigma"] == ""


def test_conflicting_bounds_are_reported_in_the_diagnostics():
    # NCBI 1 > 10 > 30 > 32 > A, C; 30 > B; 10 > D, E. TimeTree does not hold B. ((A,C) asked for the node of
    # A, B and C) is named 32, which lacks B and holds nothing outside: narrower, a lower bound of 50. The node of
    # A to D is named 10, which also holds E: wider, an upper bound of 20 on an ancestor of the first. Both cannot
    # hold; the fit settles on a compromise and the diagnostics say how far each bound in use is broken
    lin = {"101": ["1", "10", "30", "32", "101"], "102": ["1", "10", "30", "102"],
           "103": ["1", "10", "30", "32", "103"], "104": ["1", "10", "104"], "105": ["1", "10", "105"],
           "32": ["1", "10", "30", "32"], "30": ["1", "10", "30"], "10": ["1", "10"], "1": ["1"]}

    def fetch(url, payload=None):
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        if ids == {102}:
            return {"found_ids": [], "unrecognized_ids": [102], "precomputed_age": None}
        if len(ids) == 1:
            return {"found_ids": sorted(ids), "precomputed_age": None, "taxon_id": min(ids)}
        if 105 in ids:
            age, taxon = 200.0, 10
        elif 104 in ids:
            age, taxon = 20.0, 10
        else:
            age, taxon = 50.0, 32
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon, "mrca_ttid": taxon,
                "time_estimates": "{" + str(age) + "}"}

    tree = dendropy.Tree.get(data="((((A,B),C),D),E);", schema="newick", rooting="force-rooted")
    info: dict = {}
    _, report = date_topology(tree, {"A": 101, "B": 102, "C": 103, "D": 104, "E": 105}, TimeTree(fetch=fetch),
                              per_side=1, node_check={"mode": "bound"}, lineage=lambda t: lin.get(str(t)),
                              interpolation="even", diagnostics=info)
    abc = next(r for r in report if int(r["n_genera"]) == 3)
    abcd = next(r for r in report if int(r["n_genera"]) == 4)
    assert abc["timetree_node_check"] == "narrower" and abcd["timetree_node_check"] == "wider"
    assert abc["timetree_check_use"].startswith("lower_bound") and abcd["timetree_check_use"].startswith("upper_bound")
    bounds = info["bounds"]
    assert bounds["total"] == 2 and bounds["upper"] == 1 and bounds["lower"] == 1
    # both in use, both broken by the compromise, and reported: 20 and 50 cannot both hold
    assert bounds["in_use"] == 2 and bounds["calibrating"] == 2 and bounds["settled"]
    assert bounds["broken_in_use"] == 2 and bounds["max_factor_in_use"] > 1.2
    assert float(abc["age"]) < float(abcd["age"])
    assert info["outcomes"]["narrower"] == 1 and info["outcomes"]["wider"] == 1


def test_diagnostics_without_bounds():
    info: dict = {}
    tree = dendropy.Tree.get(data="(((A,B),C),D);", schema="newick", rooting="force-rooted")
    date_topology(tree, dict(IDS), TimeTree(fetch=_fetch()), per_side=2, node_check={"mode": "report"},
                  lineage=lineage, interpolation="even", diagnostics=info)
    assert info["bounds"]["total"] == 0 and info["bounds"]["settled"]
    assert info["outcomes"].get("wider") == 1 and info["uses"] == {}


def test_bound_at_its_ancestor_s_age_is_merged_not_a_calibration():
    # as above, but E lies outside 10, so the node of A to D matches at 50 Ma; the lower bound of 50 on the node
    # of A, B and C is broken by the interpolated age and taken up, at the age of its ancestor: it is then no
    # calibration of its own (the same age as its ancestor), which the use and the diagnostics say
    lin = {"101": ["1", "10", "30", "32", "101"], "102": ["1", "10", "30", "102"],
           "103": ["1", "10", "30", "32", "103"], "104": ["1", "10", "104"], "105": ["1", "105"],
           "32": ["1", "10", "30", "32"], "30": ["1", "10", "30"], "10": ["1", "10"], "1": ["1"]}

    def fetch(url, payload=None):
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        if ids == {102}:
            return {"found_ids": [], "unrecognized_ids": [102], "precomputed_age": None}
        if len(ids) == 1:
            return {"found_ids": sorted(ids), "precomputed_age": None, "taxon_id": min(ids)}
        age, taxon = (200.0, 1) if 105 in ids else (50.0, 10) if 104 in ids else (50.0, 32)
        return {"found_ids": sorted(ids), "precomputed_age": age, "taxon_id": taxon, "mrca_ttid": taxon,
                "time_estimates": "{" + str(age) + "}"}

    tree = dendropy.Tree.get(data="((((A,B),C),D),E);", schema="newick", rooting="force-rooted")
    info: dict = {}
    _, report = date_topology(tree, {"A": 101, "B": 102, "C": 103, "D": 104, "E": 105}, TimeTree(fetch=fetch),
                              per_side=1, node_check={"mode": "bound"}, lineage=lambda t: lin.get(str(t)),
                              interpolation="even", diagnostics=info)
    abc = next(r for r in report if int(r["n_genera"]) == 3)
    assert abc["timetree_node_check"] == "narrower"
    assert abc["timetree_check_use"] == "lower_bound:used_merged" and abc["calibration_sigma"] == ""
    assert info["bounds"]["merged"] == 1 and info["bounds"]["calibrating"] == 0
