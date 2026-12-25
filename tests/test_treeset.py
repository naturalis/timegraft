"""Diversity across a tree set (#146): placements per replicate, intervals, rank stability, the stem floor."""

import math

import dendropy
import pytest

from timegraft import replicates as rp
from timegraft import treeset
from timegraft.backbone import names_in_table
from timegraft.diversity import alpha, edge_table
from timegraft.placement import attach_to_genus_stem, place_all

NEWICK = "(((A1:2,A2:2):6,B1:8):12,(C1:5,C2:5):15);"  # genus A (A1, A2), B (B1), C (C1, C2); root at 20


def _tree():
    return dendropy.Tree.get(data=NEWICK, schema="newick", rooting="force-rooted", preserve_underscores=True)


def _ages(tree):
    out = {}
    for leaf in tree.leaf_node_iter():
        out[leaf.taxon.label] = leaf.edge.length
    return out


GENUS_UNITS = {"A": ["A1", "A2", "A_odd"], "B": ["B1"], "C": ["C1", "C2"]}
PLACEMENTS = [  # as units_placed.tsv: one placed by similarity, one on its genus's stem
    {"unit_id": "X", "status": "placed", "nearest_units": "C1", "identity": "0.9", "genus": "C"},
    {"unit_id": "A_odd", "status": "genus_stem", "nearest_units": "", "identity": "", "genus": "A"},
    {"unit_id": "Y", "status": "unplaced", "nearest_units": "", "identity": "", "genus": ""},
]


def test_replaying_placements_reproduces_the_point_placement():
    point = _tree()
    rows = [{"asv_id": "X", "status": "placed", "units": ["C1"], "identity": 0.9, "genus": "C"}]
    place_all(point, rows, height="rate", rate=0.0115)
    attach_to_genus_stem(point, "A_odd", GENUS_UNITS["A"], 0.5)
    replica = _tree()
    draws, counts = treeset.place_replicate(replica, PLACEMENTS, GENUS_UNITS, rp.Settings.from_config({"n": 1}),
                                            1, rate=0.0115)
    assert draws == [] and counts == {"placed": 1, "genus_stem": 1}
    assert _ages(replica) == pytest.approx(_ages(point))
    assert replica.as_string(schema="newick") == point.as_string(schema="newick")


def test_placement_follows_the_replicate_rate_and_draws_stem_positions():
    settings = rp.Settings.from_config({"n": 200, "sources": {"placement_stems": True}})
    stem_ages, x_ages = [], set()
    for r in settings.replicates():
        tree = _tree()
        draws, _ = treeset.place_replicate(tree, PLACEMENTS, GENUS_UNITS, settings, r, rate=0.0115, factor=2.0)
        (draw,) = draws
        assert draw["source"] == "placement_stems" and draw["quantity"] == "A_odd:stem" and draw["central"] == 0.5
        leaf = {l.taxon.label: l for l in tree.leaf_node_iter()}
        stem_ages.append(leaf["A_odd"].edge.length)
        x_ages.add(round(leaf["X"].edge.length, 9))
    assert all(2.0 < a < 8.0 for a in stem_ages)  # between A's crown (2) and stem (8)
    assert min(stem_ages) < 3.0 and max(stem_ages) > 7.0  # uniform along the stem, not halfway
    assert x_ages == {round(0.1 / (2 * 0.0115 * 2.0), 9)}  # a faster rate: a younger attachment


def test_placements_whose_anchor_is_missing_are_counted():
    tree = dendropy.Tree.get(data="((A1:2,A2:2):6,B1:8);", schema="newick", rooting="force-rooted")
    _, counts = treeset.place_replicate(tree, PLACEMENTS, GENUS_UNITS, rp.Settings.from_config({"n": 1}), 1,
                                        rate=0.0115)
    assert counts == {"no_anchor": 1, "genus_stem": 1}


def test_metrics_match_the_point_diversity_step():
    tree = _tree()
    samples = {"s1": {"A1": 1, "B1": 1}, "s2": {"A1": 1, "C2": 3}}
    alpha_rows, beta_rows, missing = treeset.metrics(tree, samples)
    assert alpha_rows == alpha(edge_table(tree, samples)[0])
    assert alpha_rows[0]["faith_pd"] == pytest.approx(2 + 6 + 8 + 12)  # up to the root
    assert len(beta_rows) == 1 and missing == {"s1": [], "s2": []}
    assert treeset.metrics(tree, samples, pairs=False)[1] == []


def test_summaries_and_rank_stability():
    assert treeset.quantile([1, 2, 3, 4, 5], 0.5) == 3
    assert treeset.quantile([0, 10], 0.025) == pytest.approx(0.25)
    assert math.isnan(treeset.quantile([], 0.5))
    rows = treeset.summarise("faith_pd", {("s1",): list(range(1, 101))}, {("s1",): 50.0})
    (row,) = rows
    assert (row["median"], row["point"], row["replicates"]) == ("50.5", "50", 100)
    assert float(row["lower"]) == pytest.approx(3.475) and float(row["upper"]) == pytest.approx(97.525)
    pd = {"a": {1: 10.0, 2: 12.0, 3: 9.0, 4: 11.0}, "b": {1: 11.0, 2: 11.0, 3: 11.0, 4: 11.0 * (1 + 1e-12)}}
    (rank,) = treeset.rank_stability(pd)
    assert (rank["share_a_greater"], rank["share_b_greater"], rank["replicates"]) == ("0.2500", "0.5000", 4)


def test_stem_floors_keep_drawn_stems_above_the_crowns_lower_bounds():
    provenance = [{"genus": "A", "status": "subtree", "crown_lower": "10.8"},
                  {"genus": "B", "status": "single_unit", "crown_lower": ""}]
    floors = rp.stem_floors(provenance, 0.9)
    assert floors == {"A": pytest.approx(12.0)}
    backbone = dendropy.Tree.get(data="((A:5,(B:2,C:2):3):15,(D:4,E:4):16);", schema="newick",
                                 rooting="force-rooted")
    names = names_in_table(backbone)
    by_name = {v: k for k, v in names.items()}
    assert by_name["n1"].leaf_nodes()[0].taxon.label == "A"
    # A's stem node (n1, at 5) is interpolated, the root (20) calibrated
    rows = {name: {"node": name, "clade_genera": "", "age_source": "interpolated"} for name in names.values()}
    rows["n0"].update(calibration_age="20", calibration_sigma="0.1", age_source="fit", timetree_age="20")
    off = rp.Settings.from_config({"n": 20, "stem_floor": False, "sources": {"backbone_interpolation": True}})
    on = rp.Settings.from_config({"n": 20, "stem_floor": True, "sources": {"backbone_interpolation": True}})
    young = 0
    for r in off.replicates():
        tree_off, _ = rp.replicate_backbone(off, r, backbone, rows, {"interpolation_sigma": 0.6}, floors)
        tree_on, _ = rp.replicate_backbone(on, r, backbone, rows, {"interpolation_sigma": 0.6}, floors)
        stem = {t.taxon.label: t.edge.length for t in tree_off.leaf_node_iter()}["A"]
        young += stem < 12.0
        stem_on = {t.taxon.label: t.edge.length for t in tree_on.leaf_node_iter()}["A"]
        assert stem_on >= 12.0 - 1e-9
    assert young > 0  # without the floor, some draws fall below it


def test_a_dated_node_below_a_floor_is_raised_with_its_ancestors():
    tree = dendropy.Tree.get(data="((A:3,B:3):2,C:5);", schema="newick", rooting="force-rooted")
    inner = tree.seed_node.child_nodes()[0]
    dated = {tree.seed_node: 5.0, inner: 3.0}
    dated.update({leaf: 0.0 for leaf in tree.leaf_node_iter()})
    minimum = rp._floor_minimum(tree, {"A": 6.0})
    rp._raise_dated(tree, dated, minimum)
    assert dated[inner] == pytest.approx(6.0) and dated[tree.seed_node] > dated[inner]


def test_settings_read_the_stem_floor():
    assert rp.Settings.from_config(None).stem_floor is True
    assert rp.Settings.from_config({"stem_floor": "false"}).stem_floor is False


def test_asvs_are_replayed_after_every_unit_and_may_anchor_on_a_stem_unit():
    rows = [{"asv_id": "asv1", "status": "placed", "tip": "asv1", "unit_id": "A_odd", "identity": "0.99"},
            PLACEMENTS[1], PLACEMENTS[0]]  # the ASV listed first, anchored to the unit put on A's stem
    tree = _tree()
    _, counts = treeset.place_replicate(tree, rows, GENUS_UNITS, rp.Settings.from_config({"n": 1}), 1, rate=0.0115)
    assert counts == {"placed": 2, "genus_stem": 1}
    assert "asv1" in {leaf.taxon.label for leaf in tree.leaf_node_iter()}


def test_genus_tables_are_split_by_replicate_in_one_pass(tmp_path):
    table = tmp_path / "shard_0.tsv.gz"
    rows = [{"replicate": r, "genus": g, "seed": 1, "crown_age": 2.5, "newick": "(a:2.5,'b c':2.5);"}
            for r in (1, 2, 3) for g in ("A", "B")]
    rp.write_rows(table, rows, rp.GENUS_COLUMNS)
    paths = rp.partition_genus_tables([table], tmp_path / "parts", [1, 3])
    assert sorted(paths) == [1, 3]
    assert rp.read_parts(paths[3]) == {"A": ("(a:2.5,'b c':2.5);", 2.5), "B": ("(a:2.5,'b c':2.5);", 2.5)}


def test_identity_one_on_replicates_keeps_the_nearest_unit_a_tip():
    """#213 on the replicate trees: the replay attaches at age 0 whatever the replicate's rate factor."""
    rows = [{"unit_id": "Z", "status": "placed", "nearest_units": "B1", "identity": "1.0", "genus": "B"}]
    settings = rp.Settings.from_config({"n": 2})
    for replicate, factor in ((1, 1.0), (2, 1.7)):
        tree = _tree()
        _, counts = treeset.place_replicate(tree, rows, GENUS_UNITS, settings, replicate, rate=0.0115, factor=factor)
        assert counts == {"placed": 1}
        tips = sorted(leaf.taxon.label for leaf in tree.leaf_node_iter())
        assert tips == ["A1", "A2", "B1", "C1", "C2", "Z"]


def test_genus_stem_replay_after_identity_one_to_the_genus_tip():
    """#213, review of PR 225: the replay keeps the stem of a genus of one unit after a unit at identity 1.0
    was paired with its tip, as the point run does: at the same stem fraction, the same age."""
    tree = dendropy.Tree.get(data="((A:2,B:2):8,C:10);", schema="newick", rooting="force-rooted")
    rows = [{"unit_id": "q", "status": "placed", "nearest_units": "A", "identity": "1.0", "genus": "GA"},
            {"unit_id": "S", "status": "genus_stem", "nearest_units": "", "identity": "", "genus": "GA"}]
    settings = rp.Settings.from_config({"n": 2})
    _, counts = treeset.place_replicate(tree, rows, {"GA": ["A"]}, settings, 1, rate=0.0115, stem_fraction=0.5)
    assert counts == {"placed": 1, "genus_stem": 1}
    assert sorted(leaf.taxon.label for leaf in tree.leaf_node_iter()) == ["A", "B", "C", "S", "q"]
    s = tree.find_node_with_taxon_label("S")
    assert s.edge.length == pytest.approx(1.0)
    root_to_tip = {round(leaf.distance_from_root(), 6) for leaf in tree.leaf_node_iter()}
    assert root_to_tip == {10.0}


def test_pd_and_mpd_of_a_sample_holding_the_nearest_unit():
    """#213's example: a sample of A and C has Faith's PD 20 and MPD 20 after q is placed at identity 1.0."""
    tree = dendropy.Tree.get(data="((A:2,B:2):8,C:10);", schema="newick", rooting="force-rooted")
    place_all(tree, [{"asv_id": "q", "status": "placed", "units": ["A"], "identity": 1.0, "genus": ""}],
              height="rate", rate=0.0115)
    table, missing = edge_table(tree, {"s": {"A": 1.0, "C": 1.0}, "t": {"A": 1.0, "q": 1.0}})
    rows = {r["sample"]: r for r in alpha(table)}
    assert not any(missing.values())
    assert rows["s"]["faith_pd"] == pytest.approx(20.0)
    assert rows["s"]["mpd"] == pytest.approx(20.0)
    # the two units the sequences cannot tell apart share their branch once, at distance 0
    assert rows["t"]["faith_pd"] == pytest.approx(10.0)
    assert rows["t"]["mpd"] == pytest.approx(0.0)
