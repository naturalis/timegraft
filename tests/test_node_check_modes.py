"""What the node check does with an answer that dates another node (#123)."""

import dendropy
import numpy as np
import pytest

from timegraft.backbone_build import date_topology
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
