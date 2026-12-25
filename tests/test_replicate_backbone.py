"""Backbone draws of tree sets: TimeTree times, interpolated ages and polytomies (#143)."""

import math
import statistics

import dendropy
import pytest

from timegraft import agefit
from timegraft import replicates as rp
from timegraft.backbone import is_ultrametric, names_in_table
from timegraft.backbone_build import interpolate, yule_height

# A built backbone in miniature, nodes named as in node_ages.tsv (n<i> in preorder):
#   n0, the root, calibrated at 100 Ma
#   n1 = ((A,B),C), calibrated at 60 Ma; TimeTree's adjusted time is 90 Ma
#   n2 = (A,B), not dated by TimeTree: interpolated
#   n6 = (D,E,F,G), a polytomy calibrated at 30 Ma


def _point(newick="(((A,B),C),(D,E,F,G));"):
    """The point backbone and its node_ages.tsv rows, built as the backbone build would.

    The nodes are found by their tips, so ``newick`` may order the clades differently (and so name them so).
    """
    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    names = names_in_table(tree)
    by_tips = {"".join(sorted(leaf.taxon.label for leaf in node.leaf_nodes())): node
               for node in tree.preorder_node_iter() if not node.is_leaf()}
    root, n1, n2, n6 = by_tips["ABCDEFG"], by_tips["ABC"], by_tips["AB"], by_tips["DEFG"]
    assert len(n6.child_nodes()) == 4 and len(n2.child_nodes()) == 2
    cal = {root: agefit.Calibration(100.0, 0.2), n1: agefit.Calibration(60.0, 0.3),
           n6: agefit.Calibration(30.0, 0.25)}
    depth = {}
    for node in tree.preorder_node_iter():
        depth[node] = 0 if node.parent_node is None else depth[node.parent_node] + 1
    fit = agefit.fit_ages({root: None, n1: root, n6: root}, depth, cal)
    richness = {root: 40, n1: 25, n2: 12, n6: 15}
    age = dict(fit.age)
    age.update(interpolate(tree, age, richness=richness))
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            age[node] = 0.0
    for node in tree.preorder_node_iter():
        node.edge.length = None if node.parent_node is None else age[node.parent_node] - age[node]
    rows = {}
    for node, name in names.items():
        if node.is_leaf():
            rows[name] = {"node": name, "clade_genera": "1", "age_source": ""}
            continue
        row = {"node": name, "clade_genera": str(richness[node]),
               "age_source": "fit" if node in cal else "interpolated"}
        if node in cal:
            row.update(calibration_age=str(cal[node].age), calibration_sigma=str(cal[node].sigma),
                       timetree_age=str(cal[node].age))
        rows[name] = row
    rows[names[n1]]["timetree_adjusted_age"] = "90.0"
    return tree, rows


def _settings(**sources):
    return rp.Settings.from_config({"n": 50, "seed": 5, "sources": sources})


def _ages_by_name(tree):
    names = names_in_table(tree)
    return {names[n]: a for n, a in rp._ages(tree).items()}


def test_probability_of_the_adjusted_time_follows_the_point_rule():
    assert rp.p_adjusted(50.0, 50.0) == 0.0 and rp.p_adjusted(50.0, None) == 0.0
    assert rp.p_adjusted(50.0, 75.0) == pytest.approx(0.5)  # at the factor where the point tree switches
    assert rp.p_adjusted(50.0, 50.0 * 1.5 ** 2) == pytest.approx(0.8)
    assert rp.p_adjusted(50.0, 60.0) < 0.5 < rp.p_adjusted(50.0, 100.0)
    assert rp.p_adjusted(50.0, 25.0) == pytest.approx(rp.p_adjusted(50.0, 100.0))  # symmetric


def test_with_backbone_sources_off_the_replicate_is_the_point_backbone():
    tree, rows = _point()
    out, draws = rp.replicate_backbone(_settings(), 1, tree, rows)
    assert rp.newick(out) == rp.newick(tree) and draws == []


def test_reinterpolating_without_spread_reproduces_the_point_ages():
    tree, rows = _point()
    out, draws = rp.replicate_backbone(_settings(backbone_interpolation=True), 1, tree, rows,
                                       {"interpolation_sigma": 1e-12})
    point, again = _ages_by_name(tree), _ages_by_name(out)
    assert all(again[k] == pytest.approx(point[k], rel=1e-9) for k in point)
    assert [d["quantity"] for d in draws] == ["n2:age"]


def test_each_backbone_source_varies_the_ages_it_should_and_keeps_the_tree_valid():
    tree, rows = _point()
    point = _ages_by_name(tree)
    for source, varies in (("backbone_timetree", {"n0", "n1", "n6"}), ("backbone_interpolation", {"n2"})):
        settings = _settings(**{source: True})
        samples = {k: [] for k in point}
        for r in settings.replicates():
            out, draws = rp.replicate_backbone(settings, r, tree, rows)
            assert is_ultrametric(out, tolerance=1e-6)
            assert all(n.edge.length >= 0 for n in out.preorder_node_iter() if n.parent_node is not None)
            assert {d["source"] for d in draws} == {source} and all(d["scope"] == "backbone" for d in draws)
            for k, v in _ages_by_name(out).items():
                samples[k].append(v)
        for k in varies:
            assert statistics.pstdev(samples[k]) > 0, (source, k)
        if source == "backbone_interpolation":  # the calibrated nodes keep their point ages
            assert all(statistics.pstdev(samples[k]) == 0 for k in ("n0", "n1", "n6"))


def test_timetree_draws_choose_between_raw_and_adjusted_and_record_both_steps():
    tree, rows = _point()
    settings = rp.Settings.from_config({"n": 400, "seed": 2, "sources": {"backbone_timetree": True}})
    times = []
    for r in settings.replicates():
        _, draws = rp.replicate_backbone(settings, r, tree, rows)
        quantities = [d["quantity"] for d in draws]
        assert quantities == ["n0:calibration", "n1:time", "n1:calibration", "n6:calibration"]
        times.append(draws[1]["value"])
        assert draws[1]["central"] == "raw"
    share = times.count("adjusted") / len(times)
    assert share == pytest.approx(rp.p_adjusted(60.0, 90.0), abs=0.07)


def test_timetree_draws_need_the_fit_and_the_node_table():
    tree, rows = _point()
    with pytest.raises(ValueError, match="node_ages"):
        rp.replicate_backbone(_settings(backbone_timetree=True), 1, tree, None)
    with pytest.raises(ValueError, match="method: fit"):
        rp.replicate_backbone(_settings(backbone_timetree=True), 1, tree, rows, {"method": "precedence"})


def test_interpolated_ages_spread_by_the_configured_sigma_and_keep_the_central_age_as_median():
    tree, rows = _point()
    settings = rp.Settings.from_config({"n": 600, "seed": 3, "interpolation_sigma": 0.2,
                                        "sources": {"backbone_interpolation": True}})
    logs = []
    for r in settings.replicates():
        _, draws = rp.replicate_backbone(settings, r, tree, rows)
        (draw,) = draws
        logs.append(math.log(draw["value"] / draw["central"]))
    # cut symmetrically at the nearer of its parent and child (#145), so the central age is the median
    assert abs(statistics.median(logs)) < 0.02
    assert max(logs) == pytest.approx(-min(logs), abs=0.05) or max(abs(x) for x in logs) > 0.4
    assert 0.1 < statistics.pstdev(logs) <= 0.2


def test_calibration_draws_are_widened_by_their_kind():
    s = rp.Settings.from_config({"interval_sigma_factor": 1.75, "higher_taxa_sigma_factor": 1.0, "sigma_scale": 2})
    interval = {"timetree_ci_low": "10", "timetree_ci_high": "12", "source": "timetree_fit"}
    single = {"timetree_ci_low": "", "timetree_ci_high": "", "source": "timetree_fit"}
    higher = {"timetree_ci_low": "", "timetree_ci_high": "", "source": "timetree_higher_taxa_fit"}
    assert rp.draw_sigma(s, interval, 0.1) == pytest.approx(2 * 1.75 * 0.1)
    assert rp.draw_sigma(s, single, 0.5) == pytest.approx(2 * 0.5)
    assert rp.draw_sigma(s, higher, 1.0) == pytest.approx(2 * 0.5)  # the fit's factor 2 replaced by 1
    assert rp.draw_sigma(s, {**interval, "timetree_ci_low": "0"}, 0.1) == pytest.approx(0.2)  # no interval
    # the fit's own factor is configurable: it is divided out whatever it is
    assert rp.draw_sigma(s, higher, 2.0, fit_higher_factor=4.0) == pytest.approx(2 * 0.5)
    assert rp.draw_sigma(s, higher, 0.5, fit_higher_factor=1.0) == pytest.approx(2 * 0.5)


def test_replicate_backbone_passes_the_fit_s_higher_taxa_factor(monkeypatch):
    seen = []
    real = rp.draw_sigma

    def spy(settings, row, sigma, fit_higher_factor=2.0):
        seen.append(fit_higher_factor)
        return real(settings, row, sigma, fit_higher_factor)
    monkeypatch.setattr(rp, "draw_sigma", spy)
    tree, rows = _point()
    rp.replicate_backbone(_settings(backbone_timetree=True), 1, tree, rows, {"fit": {"higher_taxa_factor": 3}})
    assert seen and set(seen) == {3.0}

def test_polytomies_are_resolved_into_binary_trees_with_valid_ages():
    tree, rows = _point()
    settings = _settings(backbone_polytomies=True)
    topologies = set()
    for r in settings.replicates():
        out, draws = rp.replicate_backbone(settings, r, tree, None)  # needs no node table
        assert all(len(n.child_nodes()) in (0, 2) for n in out.preorder_node_iter())
        assert is_ultrametric(out, tolerance=1e-6)
        assert all(n.edge.length >= 0 for n in out.preorder_node_iter() if n.parent_node is not None)
        assert sorted(leaf.taxon.label for leaf in out.leaf_node_iter()) == list("ABCDEFG")
        (draw,) = draws
        assert draw["quantity"] == "n6:resolution" and draw["central"] == 4
        topologies.add(draw["value"])
    assert len(topologies) > 5  # 15 rooted topologies of four, counting child order as drawn


def test_polytomy_draws_keep_every_point_age_and_place_new_nodes_by_pure_birth():
    tree, rows = _point()
    point = _ages_by_name(tree)
    settings = _settings(backbone_polytomies=True)
    a = point["n6"]
    for r in settings.replicates():
        out, (draw,) = rp.replicate_backbone(settings, r, tree, rows)
        ages = _ages_by_name(out)  # n0 to n6 come before any new node in preorder, so keep their names
        assert all(ages[k] == pytest.approx(point[k]) for k in ("n0", "n1", "n2", "n6"))
        new = sorted(v for v in ages.values() if 0 < v < a)
        assert len(new) == 2  # four children: two new nodes, between the tips and the polytomy
        # placed as the build places undated nodes, by the genera they hold (richness 15 at the polytomy)
        depth, deepest = 0, 0
        for ch in draw["value"]:
            depth += {"(": 1, ")": -1}.get(ch, 0)
            deepest = max(deepest, depth)
        if deepest == 2:  # two pairs, e.g. ((0,2),(1,3))
            assert new == pytest.approx([a * yule_height(2) / yule_height(15)] * 2)
        else:  # a trio holding a pair
            assert new[1] == pytest.approx(a * yule_height(3) / yule_height(15))


def test_sources_draw_from_their_own_streams():
    tree, rows = _point()
    alone = rp.replicate_backbone(_settings(backbone_polytomies=True), 1, tree, rows)[1]
    together = rp.replicate_backbone(_settings(backbone_polytomies=True, backbone_interpolation=True), 1,
                                     tree, rows)[1]
    assert [d["value"] for d in together if d["source"] == "backbone_polytomies"] == [d["value"] for d in alone]


def test_an_interpolated_node_after_a_polytomy_draws_the_same_with_or_without_its_resolution():
    """Draws are keyed by quantity, so resolving a polytomy visited first changes no later draw."""
    tree, rows = _point("((D,E,F,G),((A,B),C));")  # the polytomy is n1, the interpolated (A,B) n7
    assert rows["n7"]["age_source"] == "interpolated" and len(tree.seed_node.child_nodes()[0].child_nodes()) == 4
    for r in range(1, 21):
        alone = rp.replicate_backbone(_settings(backbone_interpolation=True), r, tree, rows)
        both = rp.replicate_backbone(_settings(backbone_interpolation=True, backbone_polytomies=True), r, tree, rows)
        value = {d["quantity"]: d["value"] for d in alone[1]}
        value_both = {d["quantity"]: d["value"] for d in both[1]}
        assert value["n7:age"] == value_both["n7:age"]
        assert any(q.startswith("n1.") for q in value_both)  # the resolution's new nodes were drawn first


def test_replicates_are_reproducible():
    tree, rows = _point()
    s = _settings(backbone_timetree=True, backbone_interpolation=True, backbone_polytomies=True)
    a, b = rp.replicate_backbone(s, 4, tree, rows), rp.replicate_backbone(s, 4, tree, rows)
    assert rp.newick(a[0]) == rp.newick(b[0]) and a[1] == b[1]
    assert rp.newick(rp.replicate_backbone(s, 5, tree, rows)[0]) != rp.newick(a[0])


def test_settings_read_the_interpolation_sigma():
    assert rp.Settings.from_config(None).interpolation_sigma == pytest.approx(math.log(1.30) / 0.6745, abs=0.005)
    assert rp.Settings.from_config({"interpolation_sigma": "0.5"}).interpolation_sigma == 0.5
    for bad in ("x", -1):
        with pytest.raises(ValueError):
            rp.Settings.from_config({"interpolation_sigma": bad})


def test_truncated_lognormal_samples_narrow_and_far_ranges_without_a_point_mass():
    import random

    rng = random.Random(4)
    sliver = [rp.truncated_lognormal(rng, 100.0, 0.39, 99.9999, 100.0) for _ in range(500)]
    assert len(set(sliver)) == 500 and all(99.9999 <= v <= 100.0 for v in sliver)
    # a range far in the upper tail: mostly near its lower bound, the side nearer the centre
    far = [rp.truncated_lognormal(rng, 10.0, 0.39, 1000.0, 2000.0) for _ in range(500)]
    assert all(1000.0 <= v <= 2000.0 for v in far) and statistics.median(far) < 1100.0
    # agrees with rejection sampling where that is practical
    inverted = [rp.truncated_lognormal(rng, 50.0, 0.39, 40.0, 80.0) for _ in range(20000)]
    rejected = []
    while len(rejected) < 20000:
        v = 50.0 * math.exp(rng.gauss(0.0, 0.39))
        if 40.0 < v < 80.0:
            rejected.append(v)
    assert statistics.mean(inverted) == pytest.approx(statistics.mean(rejected), rel=0.01)
    assert statistics.pstdev(inverted) == pytest.approx(statistics.pstdev(rejected), rel=0.03)
    # no spread, or no room: the centre, kept within the bounds
    assert rp.truncated_lognormal(rng, 10.0, 0.0, 1.0, 20.0) == 10.0
    assert rp.truncated_lognormal(rng, 30.0, 0.0, 1.0, 20.0) == 20.0
    assert rp.truncated_lognormal(rng, 10.0, 0.3, 5.0, 5.0) == 5.0


def test_an_attached_calibration_is_drawn_around_the_answer_it_takes():
    # the node check attached n2's answer to n1 (#123): n1's own row keeps an answer it did not use (raw 60,
    # adjusted 90), but its draws follow n2's answer (60, no adjusted time, from enclosing taxa)
    tree, rows = _point()
    rows["n1"]["calibration_from"] = "n2"
    rows["n2"].update(timetree_age="60.0", timetree_adjusted_age="", timetree_attempt="higher_taxa")
    seen = []
    real = rp.draw_sigma

    def spy(settings, row, sigma, fit_higher_factor=2.0):
        seen.append(row["node"])
        return real(settings, row, sigma, fit_higher_factor)

    settings = _settings(backbone_timetree=True)
    for r in list(settings.replicates())[:5]:
        _, draws = rp.replicate_backbone(settings, r, tree, rows)
        assert "n1:time" not in {d["quantity"] for d in draws}  # no adjusted time to choose
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(rp, "draw_sigma", spy)
        rp.replicate_backbone(settings, 1, tree, rows)
    assert "n2" in seen and "n1" not in seen
    # an answer from enclosing taxa is known by its attempt as well as by its source
    s = rp.Settings.from_config({"higher_taxa_sigma_factor": 1.0, "sigma_scale": 1})
    assert rp.draw_sigma(s, {"source": "timetree_attached_fit", "timetree_attempt": "higher_taxa"}, 1.0) == \
        pytest.approx(0.5)
