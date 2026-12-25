"""Matching backbone nodes against a dated reference tree (#118)."""
import dendropy

from timegraft.ttmatch import Reference, genus_of_label


def tree(newick):
    return dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-rooted")


# (((A,B,E)10,(C,D,H,E)15)20,F)50: E is scattered over both sides, F absent from the run
RAW = "((((A_x:4,A_y:4):6,B_z:10,E_1:10):10,(C_c:15,D_d:15,H_h:15,E_2:15):5):30,F_f:50);"
GENERA = ["A", "B", "C", "D", "E", "G", "H"]


def test_labels():
    assert genus_of_label("Homo_sapiens") == genus_of_label("'Homo sapiens'") == genus_of_label("Homo") == "Homo"


def test_usable_and_scattered_genera():
    ref = Reference(GENERA, tree(RAW))
    assert ref.usable() == {"A", "B", "C", "D", "H"} and ref.scattered() == {"E"}


def test_matched_node_takes_the_reference_time():
    ref = Reference(GENERA, tree(RAW))
    r = ref.match([{"A"}, {"B"}])
    assert r["outcome"] == "matched" and abs(r["time"] - 10) < 1e-9 and r["covered"] == 2
    # genera the reference lacks (G) or cannot use (E) do not stand in the way
    r = ref.match([{"A", "G"}, {"B", "E"}])
    assert r["outcome"] == "matched" and abs(r["time"] - 10) < 1e-9
    assert abs(ref.match([{"A", "B"}, {"C", "D", "H"}])["time"] - 20) < 1e-9


def test_conflict_unresolved_and_untestable():
    ref = Reference(GENERA, tree(RAW))
    assert ref.match([{"A"}, {"C"}])["outcome"] == "conflict"
    assert ref.match([{"C"}, {"D"}])["outcome"] == "unresolved"  # a polytomy in the reference
    assert ref.match([{"A", "B"}, {"G"}])["outcome"] == "untestable"
    assert ref.match([{"A"}, {"E"}])["outcome"] == "untestable"


def test_adjusted_time_from_the_smoothed_tree():
    smoothed = "((((A_x:5,A_y:5):7,(B_z:11,E_1:11):1):8,((C_c:14,D_d:14):2,H_h:16,E_2:16):4):30,F_f:50);"
    ref = Reference(GENERA, tree(RAW), tree(smoothed))
    r = ref.date([{"A"}, {"B"}])
    assert abs(r["time"] - 10) < 1e-9 and abs(r["adjusted_time"] - 12) < 1e-9
    # resolved only in the smoothed tree: no time, as the summary tree does not hold the node
    assert ref.date([{"C"}, {"D"}])["adjusted_time"] is None


def test_negative_branch_lengths_of_an_unsmoothed_tree():
    # a child older than its parent: times are still the differences that the branch lengths encode
    ref = Reference(["A", "B", "C"], tree("((A_1:12,B_1:12):-2,C_1:10);"))
    assert abs(ref.match([{"A"}, {"B"}])["time"] - 12) < 1e-9
    assert abs(ref.match([{"A", "B"}, {"C"}])["time"] - 10) < 1e-9


def _backbone():
    return dendropy.Tree.get(data="(((A,B),C),(D,E));", schema="newick", rooting="force-rooted")


def _fake_timetree(ages):
    from timegraft.timetree import TimeTree

    asked = []

    def fetch(url, payload=None):
        ids = [int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")]
        asked.append(frozenset(ids))
        return {"found_ids": ids, "precomputed_age": ages.get(frozenset(ids))}

    return TimeTree(fetch=fetch), asked


# the reference resolves (A,B) at 30, holds A, B, C and D in a polytomy at 60 (with X, not in the run, outside
# it), and lacks E: (A,B,C) is unresolved, (D,E) untestable, and the root matches the polytomy
REF = "(((A_1:30,B_1:30):30,C_1:60,D_1:60):40,X_1:100);"
NCBI = {"A": 1, "B": 2, "C": 3, "D": 4, "E": 5}
TT = {frozenset({1, 2, 3}): 60.0, frozenset({4, 5}): 50.0, frozenset({1, 3, 4, 5}): 100.0,
      frozenset({1, 2, 4, 5}): 100.0, frozenset({1, 2}): 35.0}


def test_match_mode_dates_matched_nodes_from_the_tree_and_queries_the_rest():
    from timegraft.backbone_build import date_topology

    ref = Reference(NCBI, tree(REF))
    tt, asked = _fake_timetree(TT)
    _, report = date_topology(_backbone(), NCBI, tt, reference=ref, reference_mode="match")
    rows = {r["example_genera"] if r["parent"] else "root": r for r in report}
    assert rows["A;B"]["reference_match"] == "matched" and rows["A;B"]["timetree_attempt"] == "tree"
    assert rows["A;B"]["source"].startswith("timetree_tree") and float(rows["A;B"]["calibration_age"]) == 30
    assert rows["A;B;C"]["reference_match"] == "unresolved"  # C sits in a polytomy with F: queried instead
    assert rows["A;B;C"]["timetree_attempt"] == "genera" and float(rows["A;B;C"]["timetree_age"]) == 60
    assert rows["D;E"]["reference_match"] == "untestable"  # the reference lacks E
    # the matched nodes were not queried: (A,B) and the root
    assert frozenset({1, 2}) not in asked and rows["root"]["timetree_attempt"] == "tree"
    assert float(rows["root"]["reference_time"]) == 60


def test_only_mode_interpolates_the_rest_with_the_reason():
    from timegraft.backbone_build import date_topology

    ref = Reference(NCBI, tree(REF))
    tt, asked = _fake_timetree(TT)
    _, report = date_topology(_backbone(), NCBI, tt, reference=ref, reference_mode="only")
    rows = {r["example_genera"] if r["parent"] else "root": r for r in report}
    assert not asked
    assert rows["A;B;C"]["source"] == "interpolated_reference_unresolved"
    assert rows["D;E"]["source"] == "interpolated_reference_untestable"
    assert 30 < float(rows["A;B;C"]["age"]) < 60


def test_off_by_default():
    from timegraft.backbone_build import date_topology

    tt, _ = _fake_timetree(TT)
    _, report = date_topology(_backbone(), NCBI, tt, reference=Reference(NCBI, tree(REF)))
    assert all(r["reference_match"] == "" and r["timetree_attempt"] != "tree" for r in report)


def test_screen_leaves_out_a_homonym_far_from_its_relatives():
    # the backbone puts L with A, B and C; the reference holds an L only far away (a homonym in another kingdom)
    backbone = tree("((((A,B),C),L),(D,E));")
    ref = Reference(["A", "B", "C", "D", "E", "L"],
                    tree("((((A_1:5,B_1:5):5,C_1:10):10,(D_1:15,E_1:15):5):980,L_1:1000);"))
    assert ref.match([{"A", "B", "C"}, {"L"}])["outcome"] == "conflict"
    assert ref.screen(backbone) == {"L"} and ref.misplaced() == {"L"}
    assert ref.match([{"A", "B", "C"}, {"L"}])["outcome"] == "untestable"
    assert ref.match([{"A", "B", "C", "L"}, {"D", "E"}])["outcome"] == "matched"


def test_screen_keeps_genera_where_the_backbone_puts_them():
    # identical trees: D is old relative to A, B and C, but the root holds exactly what the backbone holds
    same = "((A_1:10,B_1:10,C_1:10):90,D_1:100);"
    ref = Reference(["A", "B", "C", "D"], tree(same))
    assert ref.screen(tree("((A,B,C),D);")) == set()
    assert ref.match([{"A", "B", "C"}, {"D"}])["outcome"] == "matched"
    # too few relatives to compare with: nothing is screened
    ref = Reference(["A", "B"], tree("(A_1:10,B_1:100);"))
    assert ref.screen(tree("(A,B);")) == set() and ref.match([{"A"}, {"B"}])["outcome"] == "matched"


def test_the_smoothed_tree_counts_the_raw_trees_genera():
    # the summary tree holds A in a polytomy with B (A not a group there); smoothing makes A a group. The raw
    # match of (B, C) ignores A, and the smoothed tree must too, or it would see A as an extra genus
    raw = "((A_1:10,A_2:10,B_1:10):10,C_1:20);"
    smoothed = "(((A_1:5,A_2:5):3,B_1:8):12,C_1:20);"
    ref = Reference(["A", "B", "C"], tree(raw), tree(smoothed))
    r = ref.date([{"B"}, {"C"}])
    assert r["outcome"] == "matched" and abs(r["time"] - 20) < 1e-9 and abs(r["adjusted_time"] - 20) < 1e-9


def test_node_check_report_with_reference_matching():
    # the node check prefetches lineages for every answer; nodes dated from the reference have none
    from timegraft.backbone_build import date_topology

    ref = Reference(NCBI, tree(REF))
    tt, _ = _fake_timetree(TT)
    lineage = lambda i: ["1", str(i)]
    _, report = date_topology(_backbone(), NCBI, tt, reference=ref, reference_mode="match",
                              node_check={"mode": "report"}, lineage=lineage)
    rows = {r["example_genera"] if r["parent"] else "root": r for r in report}
    assert rows["A;B"]["timetree_attempt"] == "tree" and rows["A;B"]["timetree_node_check"] == ""
    assert rows["A;B;C"]["timetree_node_check"] != ""
