"""Genus draws of tree sets: crown ages, roots and the shared rate (#144)."""

import math
import statistics

import numpy as np
import pytest

from timegraft import replicates as rp
from timegraft.build import build_genus, tree_to_newick
from timegraft.dating import CrownAge, is_ultrametric

BASES = np.array(list("ACGT"))
MARKER = {
    "align": "none",
    "distance": {"method": "k2p"},
    "crown_age": {"method": "rate", "rate": 0.0115, "cap_fraction": 0.9, "estimate": "timetree_midpoint"},
    "dating": {"method": "mpl"},
}
STEM = 40.0


def _mutate(rng, seq, n):
    seq = seq.copy()
    sites = rng.choice(len(seq), size=n, replace=False)
    seq[sites] = [rng.choice([b for b in "ACGT" if b != seq[i]]) for i in sites]
    return seq


@pytest.fixture(scope="module")
def built():
    """A genus of two clades whose outgroup has a unit near one of them, so that it has another plausible root."""
    rng = np.random.default_rng(1)
    root = BASES[rng.integers(0, 4, 600)]
    clade1, clade2 = _mutate(rng, root, 20), _mutate(rng, root, 20)
    ingroup = [(f"G{i}", "".join(_mutate(rng, c, 5))) for i, c in enumerate([clade1] * 3 + [clade2] * 3)]
    out_anc = _mutate(rng, root, 60)
    outgroup = [("O0", "".join(_mutate(rng, out_anc, 10))), ("O1", "".join(_mutate(rng, out_anc, 10))),
                ("O2", "".join(_mutate(rng, clade2, 30)))]
    tree, prov = build_genus("Genus", ingroup, outgroup, STEM, MARKER, {})
    point = {k: str(v) for k, v in prov.items() if not k.startswith("_")}
    point["newick"] = tree_to_newick(tree)
    return point, _roots(prov)


def _roots(prov):
    """The genus's lines of ``subtrees/roots_<i>.tsv``, as ``build_shard`` writes them."""
    inputs = prov["_crown_inputs"]
    exact = {"rate": "" if inputs["rate"] is None else repr(float(inputs["rate"])),
             "timetree_crown": "" if inputs["timetree"] is None else repr(float(inputs["timetree"]))}
    roots = [{"genus": prov["genus"], "root": "0", "label": "chosen", "distance": repr(float(inputs["distance"])),
              "crown_age": repr(float(inputs["crown_age"])), "newick": "", **exact}]
    roots += [{"genus": prov["genus"], "root": str(i), "label": alt["label"], "distance": repr(float(alt["distance"])),
               "crown_age": repr(float(alt["crown_age"])), "newick": alt["newick"], **exact}
              for i, alt in enumerate(prov["_root_trees"], start=1)]
    return roots


def _settings(n=50, **sources):
    return rp.Settings.from_config({"n": n, "seed": 9, "sources": sources})


def _context():
    return rp.GenusContext(MARKER["crown_age"], {})


def _run(settings, r, point, roots=(), stem=None, factor=1.0):
    return rp.replicate_genus(settings, r, "Genus", point["newick"], float(point["crown_age"]), point=point,
                              stem=stem, factor=factor, roots=list(roots), context=_context())


def test_the_build_keeps_its_other_roots_dated(built):
    point, roots = built
    roots = roots[1:]  # line 0 is the chosen root
    assert len(roots) >= 1 and int(point["root_alternatives"]) >= 1
    crowns = [float(r["crown_age"]) for r in roots]
    assert min(crowns) >= float(point["crown_age_min"]) - 1e-3 and max(crowns) <= float(point["crown_age_max"]) + 1e-3
    for r in roots:
        assert rp._height(r["newick"]) == pytest.approx(float(r["crown_age"]), rel=1e-6)


def test_the_crown_is_recomputed_from_the_point_row(built):
    point, roots = built
    crown = _context().crown(point, STEM, 1.0, float(point["root_to_tip"]))
    assert crown.age == pytest.approx(float(point["crown_age"]), rel=1e-4)
    assert crown.source == point["crown_source"] and crown.lower <= crown.age <= crown.centre
    # with the chosen root's full-precision inputs, exactly
    exact = _context().crown(point, STEM, 1.0, float(roots[0]["distance"]), roots[0])
    assert exact.age == pytest.approx(float(roots[0]["crown_age"]), rel=1e-12)


def test_rates_too_small_for_the_shard_are_kept_at_full_precision():
    """The shard writes rates to 5 decimals: 0.000004 would read back as 0 (#144 review)."""
    rng = np.random.default_rng(2)
    root = BASES[rng.integers(0, 4, 600)]
    ingroup = [(f"G{i}", "".join(_mutate(rng, root, 2))) for i in range(4)]
    marker = {**MARKER, "crown_age": {**MARKER["crown_age"], "rate": 0.000004}}
    tree, prov = build_genus("Slow", ingroup, [], 4000.0, marker, {})
    point = {k: str(v) for k, v in prov.items() if not k.startswith("_")}
    point["newick"] = tree_to_newick(tree)
    assert point["rate"] in ("", "0.00000")
    context = rp.GenusContext(marker["crown_age"], {})
    roots = _roots(prov)
    with pytest.raises(ValueError, match="rate"):  # the rounded rate cannot recompute the crown
        rp.replicate_genus(_settings(genus_crowns=True), 1, "Slow", point["newick"], float(point["crown_age"]),
                           point={**point, "rate": "0.00000"}, stem=4000.0, context=context)
    row, draws = rp.replicate_genus(_settings(genus_crowns=True), 1, "Slow", point["newick"],
                                    float(point["crown_age"]), point={**point, "rate": "0.00000"}, stem=4000.0,
                                    roots=roots, context=context)
    assert draws and draws[0]["central"] == pytest.approx(prov["_crown_inputs"]["crown_age"], rel=1e-12)


def test_with_nothing_drawn_the_replicate_is_the_point_subtree(built):
    point, roots = built
    for r in (1, 2, 3):
        row, draws = _run(_settings(), r, point, roots, stem=STEM)
        assert (row["newick"], row["crown_age"], draws) == (point["newick"], float(point["crown_age"]), [])


def test_a_younger_replicate_stem_bounds_the_crown_without_any_genus_source(built):
    point, _ = built
    crown = float(point["crown_age"])
    stem = crown  # the stem drawn for this replicate is as young as the point crown
    row, draws = _run(_settings(), 1, point, stem=stem)
    assert draws == [] and row["crown_age"] < 0.9 * stem + 1e-9
    assert row["crown_age"] == pytest.approx(_context().crown(point, stem, 1.0, float(point["root_to_tip"])).age)
    assert rp._height(row["newick"]) == pytest.approx(row["crown_age"], rel=1e-9)


def test_midpoint_crowns_are_drawn_log_uniformly_with_the_point_crown_as_median(built):
    point, _ = built
    assert point["crown_source"] == "midpoint"
    crown = _context().crown(point, STEM, 1.0, float(point["root_to_tip"]))
    settings = rp.Settings.from_config({"n": 2000, "seed": 9, "crown_distribution": "log_uniform",
                                        "sources": {"genus_crowns": True}})
    values = []
    for r in settings.replicates():
        draws = rp.Draws(settings, r, "genus:Genus")
        values.append(rp.draw_crown(settings, draws, crown, STEM))
    assert min(values) >= crown.lower and max(values) <= crown.centre
    assert statistics.median(values) == pytest.approx(crown.age, rel=0.05)
    logs = [math.log(v) for v in values]  # uniform on the log scale: sd = range / sqrt(12)
    assert statistics.pstdev(logs) == pytest.approx(math.log(crown.centre / crown.lower) / math.sqrt(12), rel=0.05)


def test_the_barcode_cap_clips_draws_as_it_clips_the_point_age():
    crown = CrownAge(8.0, "midpoint_barcode_max", lower=2.0, upper=8.0, upper_source="barcodes", centre=36.0)
    settings = _settings(n=500, genus_crowns=True)
    values = [rp.draw_crown(settings, rp.Draws(settings, r, "genus:G"), crown, 40.0) for r in settings.replicates()]
    assert max(values) == 8.0 and statistics.median(values) == 8.0  # sqrt(2 * 36) = 8.5 lies above the cap
    assert min(values) < 4.0


def test_timetree_crowns_are_drawn_around_timetree_and_cut_symmetrically_at_the_cap():
    crown = CrownAge(20.0, "timetree", timetree=20.0, lower=3.0, upper=20.0, upper_source="timetree", centre=20.0)
    settings = rp.Settings.from_config({"n": 3000, "seed": 2, "timetree_crown_sigma": 0.3,
                                        "sources": {"genus_crowns": True}})
    values = [rp.draw_crown(settings, rp.Draws(settings, r, "genus:G"), crown, 30.0) for r in settings.replicates()]
    cap = 0.9 * 30.0
    assert max(values) <= cap and min(values) >= 20.0 ** 2 / cap
    assert statistics.median(values) == pytest.approx(20.0, rel=0.02)
    # a TimeTree crown at the cap has nowhere to go, and a table age is not drawn
    at_cap = CrownAge(cap, "timetree", lower=3.0, upper=cap, upper_source="stem", centre=cap)
    assert rp.draw_crown(settings, rp.Draws(settings, 1, "genus:G"), at_cap, 30.0) == cap
    table = CrownAge(5.0, "table", lower=5.0, upper=5.0, upper_source="table")
    draws = rp.Draws(settings, 1, "genus:G")
    assert rp.draw_crown(settings, draws, table, 30.0) == 5.0 and draws.rows == []


def test_roots_are_drawn_uniformly_and_dated_under_their_own_distance(built):
    point, roots = built
    settings = _settings(n=900, genus_roots=True)
    others = roots[1:]  # line 0 is the chosen root
    counts = [0] * (len(others) + 1)
    for r in settings.replicates():
        row, draws = _run(settings, r, point, roots, stem=STEM)
        (draw,) = draws
        assert draw["quantity"] == "root" and draw["central"] == 0
        counts[draw["value"]] += 1
        if draw["value"] == 0:
            assert row["newick"] == point["newick"]
        else:
            alt = others[draw["value"] - 1]
            expected = _context().crown(point, STEM, 1.0, float(alt["distance"]), roots[0]).age
            assert row["crown_age"] == pytest.approx(expected)
            assert rp._height(row["newick"]) == pytest.approx(expected, rel=1e-9)
            assert is_ultrametric(__import__("dendropy").Tree.get(data=row["newick"], schema="newick"))
    share = 1 / len(counts)
    assert all(c / 900 == pytest.approx(share, abs=0.06) for c in counts)


def test_the_rate_factor_is_shared_recorded_once_and_moves_barcode_bounds(built):
    point, _ = built
    settings = _settings(n=200, genus_rate=True)
    factors = [rp.rate_factor(settings, r) for r in settings.replicates()]
    assert all(1 / 1.9 <= f <= 1.9 for f, _ in factors)
    assert rp.rate_factor(settings, 7) == factors[6]  # the same in every shard
    assert [d["scope"] for d in factors[0][1]] == ["replicate"] and factors[0][1][0]["quantity"] == "rate_factor"
    assert rp.rate_factor(_settings(), 1) == (1.0, [])
    # a faster rate gives a younger barcode age, so a younger lower bound and midpoint
    slow, _ = _run(_settings(), 1, point, stem=STEM, factor=0.8)
    fast, _ = _run(_settings(), 1, point, stem=STEM, factor=1.25)
    assert fast["crown_age"] < float(point["crown_age"]) < slow["crown_age"]


def test_genus_settings_are_read_and_checked():
    s = rp.Settings.from_config({"timetree_crown_sigma": "0.4", "rate_range": 2})
    assert (s.timetree_crown_sigma, s.rate_range) == (0.4, 2.0)
    assert rp.Settings.from_config(None).rate_range == 1.9
    for bad in ({"rate_range": 0.5}, {"timetree_crown_sigma": -1}, {"rate_range": "x"}, {"rate_range": "inf"},
                {"timetree_crown_sigma": float("nan")}, {"interpolation_sigma": float("inf")}):
        with pytest.raises(ValueError):
            rp.Settings.from_config(bad)


@pytest.mark.parametrize("low, high", [(2.0, 36.0), (5.0, 20.0), (1.0, 100.0), (10.0, 10.5)])
def test_both_crown_distributions_have_the_log_midpoint_as_median(low, high):
    import random

    for distribution in rp.CROWN_DISTRIBUTIONS:
        sample = rp.midpoint_sampler(distribution, low, high)
        rng = random.Random(3)
        values = [sample(rng) for _ in range(20000)]
        assert min(values) >= low and max(values) <= high
        assert statistics.median(values) == pytest.approx(math.sqrt(low * high), rel=0.01)


def test_the_exponential_is_narrower_than_log_uniform_at_both_ends():
    import random

    rng = random.Random(5)
    low, high = 2.0, 36.0
    young, old = {}, {}
    for distribution in rp.CROWN_DISTRIBUTIONS:
        sample = rp.midpoint_sampler(distribution, low, high)
        values = [sample(rng) for _ in range(20000)]
        young[distribution] = sum(v < 4.0 for v in values) / len(values)  # the lowest factor 2 of the range
        old[distribution] = sum(v > 18.0 for v in values) / len(values)  # the highest
    # log-uniform puts ln 2 / ln 18 = 24% in each; the exponential, densest at the minimum in years but
    # not per factor, puts less in both: more of its weight lies in the middle of the range on a log scale
    assert young["log_uniform"] == pytest.approx(0.24, abs=0.01) and old["log_uniform"] == pytest.approx(0.24, abs=0.01)
    assert young["exponential"] < 0.2 and old["exponential"] < 0.2
    # its mean sits where the cut median is the log midpoint: about 3% of the uncut curve beyond 36 Myr
    mean = rp.exponential_mean(low, high)
    assert mean == pytest.approx(9.79, abs=0.01) and math.exp(-(high - low) / mean) == pytest.approx(0.031, abs=0.001)


def test_draw_crown_uses_the_configured_distribution(built):
    point, _ = built
    crown = _context().crown(point, STEM, 1.0, float(point["root_to_tip"]))
    settings = rp.Settings.from_config({"n": 3000, "seed": 4, "crown_distribution": "exponential",
                                        "sources": {"genus_crowns": True}})
    values = [rp.draw_crown(settings, rp.Draws(settings, r, "genus:Genus"), crown, STEM)
              for r in settings.replicates()]
    assert statistics.median(values) == pytest.approx(crown.age, rel=0.03)
    with pytest.raises(ValueError, match="crown_distribution"):
        rp.Settings.from_config({"crown_distribution": "gamma"})


def test_tree_sets_recompute_the_crown_with_the_genus_s_own_plausibility_settings():
    """#83 review: the replicate path reads plausibility_source and uses the per-taxon settings, as the build did."""
    from timegraft.dating import plausibility_for

    rng = np.random.default_rng(3)
    root = BASES[rng.integers(0, 4, 600)]
    ingroup = [(f"B{i}", "".join(_mutate(rng, root, 12))) for i in range(5)]
    outgroup = [(f"O{i}", "".join(_mutate(rng, root, 90))) for i in range(2)]
    plausibility = {"enabled": True, "rate_factor": 10, "saturation": 0.15, "saturation_cap": 0.9,
                    "young_factor": 3, "barcode_cap": True,
                    "by_taxon": {"class": {"Insecta": {"rate_factor": 1.5}}}}
    crown_cfg = {**MARKER["crown_age"], "estimate": "midpoint", "plausibility": plausibility}
    stem = 400.0  # far above the barcode age, so the barcode cap (rate_factor times saturation) bounds the crown
    resolved, source = plausibility_for(plausibility, {"class": "Insecta"})
    assert source == "class:Insecta"
    marker = {**MARKER, "crown_age": {**crown_cfg, "plausibility": resolved}}  # as build_shard passes it
    tree, prov = build_genus("Bug", ingroup, outgroup, stem, marker, {})
    point = {k: str(v) for k, v in prov.items() if not k.startswith("_")}
    point["plausibility_source"] = source
    context = rp.GenusContext(crown_cfg, {})
    distance = float(prov["_crown_inputs"]["distance"])
    same = context.crown(point, stem, 1.0, distance)
    assert same.age == pytest.approx(float(point["crown_age"]), rel=1e-4)
    default = context.crown({**point, "plausibility_source": "default"}, stem, 1.0, distance)
    assert default.age > same.age * 1.5  # with rate_factor 10 the barcode cap is far looser
