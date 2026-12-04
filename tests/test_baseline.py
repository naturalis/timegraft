"""The baseline trees and metrics of the polytomy comparison (#135)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "data/iberia/baseline"))
import baseline as bl  # noqa: E402

UNITS = [f"u{i}" for i in range(12)]


def _depths(nodes):
    depth = [0.0] * len(nodes)
    for i, (p, length, _) in enumerate(nodes):
        if p >= 0:
            depth[i] = depth[p] + length
    return [d for d, (_, _, us) in zip(depth, nodes) if us]


@pytest.mark.parametrize("n", [2, 3, 12])
def test_yule_tree_is_ultrametric_at_the_crown_age_with_every_unit_once(n):
    nodes = bl.local_yule(UNITS[:n], 7.5, np.random.default_rng(1))
    assert np.allclose(_depths(nodes), 7.5)
    assert sorted(u for _, _, us in nodes for u in us) == sorted(UNITS[:n])
    assert all(length > 0 for p, length, _ in nodes if p >= 0)
    assert all(p < i for i, (p, _, _) in enumerate(nodes))


def _tree(name, genus_nodes, stem=10.0):
    """A root with two genera: G (``genus_nodes``) and a single-unit genus S, both on stems of ``stem``."""
    t = bl.Tree(name)
    root = t.add(-1, 0.0, False)
    t.attach(root, stem, genus_nodes, True, "G")
    t.attach(root, stem, [(-1, 0.0, ["s"])], False, "S")
    return t.finish()


def test_star_pd_and_crown_share():
    t = _tree("B1", bl.local_star(UNITS[:4], 2.0))
    pd, inside, mpd = bl.alpha(t, [UNITS[:3] + ["s"], UNITS[:1] + ["s"]])
    assert pd == pytest.approx([8 + 3 * 2 + 10, 8 + 2 + 10])
    assert inside == pytest.approx([6, 2])
    # pairs: 3 within G at distance 4, 3 with s at distance 20
    assert mpd[0] == pytest.approx((3 * 4 + 3 * 20) / 6)


def test_genus_tip_carries_all_its_units():
    t = _tree("B0", [(-1, 0.0, UNITS[:4])])
    pd, inside, mpd = bl.alpha(t, [UNITS[:3] + ["s"]])
    assert pd[0] == pytest.approx(20) and inside[0] == 0
    assert mpd[0] == pytest.approx((3 * 20) / 6)
    assert t.newick() == "('G':10.000000,'S':10.000000);"


def test_beta_on_a_star():
    t = _tree("B1", bl.local_star(UNITS[:4], 2.0))
    b = bl.beta(t, [UNITS[:2], UNITS[1:3]])
    # each sample: stem 8 + two tips of 2 = 12; shared 8 + 2 = 10; union 14
    assert b["unifrac_unweighted"][0] == pytest.approx(4 / 14)
    assert b["phylosor"][0] == pytest.approx(10 / 12)
    # weighted: tips u0 and u2 carry 0.5 each in one sample only; normalised by twice the tip depth of 10
    assert b["unifrac_weighted"][0] == pytest.approx((0.5 * 2 + 0.5 * 2) / 20, rel=1e-6)


def test_spearman_treats_rounding_noise_as_constant():
    assert np.isnan(bl.spearman([1, 2, 3, 4], [5.0, 5.0 + 1e-13, 5.0, 5.0 - 1e-13]))
    assert bl.spearman([1, 2, 3, 4], [1, 3, 2, 4]) == pytest.approx(0.8)


def test_ties_within_rounding_are_ties():
    a = 0.1 + 0.2                 # 0.30000000000000004
    assert bl.rank(np.array([0.3, a, 0.5])).tolist() == [0.5, 0.5, 2.0]


def test_unifrac_and_phylosor_rank_pairs_alike_on_a_star_with_repeated_overlaps():
    """Both are functions of shared over total branch length, so their Spearman correlations with any
    other ranking must be equal (with opposite sign), however rounding falls."""
    units = [f"u{i}" for i in range(10)]
    t = _tree("B1", bl.local_star(units, 1.7))
    rng = np.random.default_rng(3)
    samples = [list(rng.choice(units, 4, replace=False)) for _ in range(30)]
    b = bl.beta(t, samples)
    other = rng.random(len(b["phylosor"]))
    assert bl.spearman(b["unifrac_unweighted"], other) == pytest.approx(-bl.spearman(b["phylosor"], other))
    assert bl.spearman(b["unifrac_unweighted"], b["phylosor"]) == pytest.approx(-1)


def test_clades_without_units_are_left_out():
    inputs = object.__new__(bl.Inputs)
    inputs.backbone = bl.read_tree("((A:1,B:1):2,(C:1,D:1):2);")
    inputs.units = {"A": ["a1", "a2"], "B": ["b1"]}
    tree = inputs.build("B0", lambda g: ([(-1, 0.0, inputs.units[g])], False))
    assert tree.newick() == "(('A':1.000000,'B':1.000000):2.000000);"
    assert bl.alpha(tree, [["a1", "b1"]])[0][0] == pytest.approx(4)
