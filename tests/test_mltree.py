"""Maximum-likelihood genus trees and their bootstrap trees in tree sets (#149)."""

import shutil

import dendropy
import numpy as np
import pytest

from timegraft import mltree
from timegraft import replicates as rp
from timegraft.build import build_genus, genus_tree, tree_to_newick
from timegraft.dating import is_ultrametric

BASES = np.array(list("ACGT"))
MARKER = {
    "align": "none",
    "tree": "ml",
    "ml": {"bootstrap": 1000, "bootstrap_trees": 20, "model": "HKY+G4"},
    "distance": {"method": "k2p"},
    "crown_age": {"method": "rate", "rate": 0.0115, "cap_fraction": 0.9, "estimate": "timetree_midpoint"},
    "dating": {"method": "mpl"},
}
STEM = 40.0
needs_iqtree = pytest.mark.skipif(not any(shutil.which(e) for e in mltree.EXECUTABLES), reason="IQ-TREE not on PATH")


def _mutate(rng, seq, n):
    seq = seq.copy()
    sites = rng.choice(len(seq), size=n, replace=False)
    seq[sites] = [rng.choice([b for b in "ACGT" if b != seq[i]]) for i in sites]
    return seq


def _genus(seed=1):
    rng = np.random.default_rng(seed)
    root = BASES[rng.integers(0, 4, 600)]
    clade1, clade2 = _mutate(rng, root, 25), _mutate(rng, root, 25)
    ingroup = [(f"G{i}", "".join(_mutate(rng, c, 6))) for i, c in enumerate([clade1] * 3 + [clade2] * 3)]
    out = _mutate(rng, root, 70)
    outgroup = [(f"O{i}", "".join(_mutate(rng, out, 8))) for i in range(2)]
    return ingroup, outgroup


def test_settings_fill_defaults_and_refuse_nonsense():
    cfg = mltree.settings({})
    assert cfg["model"] == "MFP" and cfg["bootstrap"] == 1000 and cfg["bootstrap_trees"] == 100
    with pytest.raises(ValueError, match="at least 1000"):
        mltree.settings({"ml": {"bootstrap": 100}})
    with pytest.raises(ValueError, match="cannot exceed"):
        mltree.settings({"ml": {"bootstrap": 1000, "bootstrap_trees": 2000}})
    with pytest.raises(ValueError, match="whole number"):
        mltree.settings({"ml": {"threads": True}})
    assert mltree.settings({"ml": {"bootstrap": 0, "bootstrap_trees": 0}})["bootstrap"] == 0


def test_the_seed_of_a_genus_does_not_depend_on_where_it_runs():
    assert mltree.genus_seed("Acteon", 1) == mltree.genus_seed("Acteon", 1)
    assert mltree.genus_seed("Acteon", 1) != mltree.genus_seed("Acteon", 2)
    assert mltree.genus_seed("Acteon", 1) != mltree.genus_seed("Aplysia", 1)


def test_an_unknown_tree_method_is_refused():
    with pytest.raises(ValueError, match="bionj, ml or auto"):
        genus_tree("G", [("a", "ACGT")] * 4, {**MARKER, "tree": "nj"})


def test_too_few_sequences_fall_back_to_bionj():
    items = [("a", "ACGTACGTAC"), ("b", "ACGTACGTAA"), ("c", "ACGAACGTAA")]
    _, labels, tree, built = genus_tree("G", items, MARKER)
    assert built["method"].startswith("bionj: fewer than 4") and built["bootstrap"] == []
    assert sorted(leaf.taxon.label for leaf in tree.leaf_node_iter()) == labels


@needs_iqtree
def test_ml_genus_tree_is_rooted_dated_and_recorded():
    ingroup, outgroup = _genus()
    tree, prov = build_genus("Genus", ingroup, outgroup, STEM, MARKER, {})
    assert prov["tree_method"] == "ml topology, k2p lengths" and prov["tree_model"].startswith("HKY")
    assert prov["tree_model"].endswith("; lengths k2p")
    assert float(prov["tree_seconds"]) > 0 and float(prov["align_seconds"]) >= 0 and prov["align_seconds"] != ""
    assert sorted(t.label for t in tree.taxon_namespace if t.label.startswith("G")) == [f"G{i}" for i in range(6)]
    assert is_ultrametric(tree)
    assert prov["rooting"] == "outgroup"


@needs_iqtree
def test_ml_trees_are_reproducible():
    ingroup, outgroup = _genus()
    first = build_genus("Genus", ingroup, outgroup, STEM, MARKER, {})
    second = build_genus("Genus", ingroup, outgroup, STEM, MARKER, {})
    assert tree_to_newick(first[0]) == tree_to_newick(second[0])
    assert [t["newick"] for t in first[1]["_topologies"]] == [t["newick"] for t in second[1]["_topologies"]]


@needs_iqtree
def test_bootstrap_trees_are_kept_rooted_and_dated_at_their_own_crown():
    ingroup, outgroup = _genus()
    _, prov = build_genus("Genus", ingroup, outgroup, STEM, MARKER, {})
    tops = prov["_topologies"]
    assert 1 <= len(tops) <= 20 and [t["tree"] for t in tops] == sorted(t["tree"] for t in tops)
    for t in tops:
        boot = dendropy.Tree.get(data=t["newick"], schema="newick", rooting="force-rooted")
        assert sorted(leaf.taxon.label for leaf in boot.leaf_node_iter()) == [f"G{i}" for i in range(6)]
        assert is_ultrametric(boot)
        assert rp._height(t["newick"]) == pytest.approx(t["crown_age"], rel=1e-6)
        assert t["distance"] > 0


def _point_and_tables(prov, tree):
    point = {k: str(v) for k, v in prov.items() if not k.startswith("_")}
    point["newick"] = tree_to_newick(tree)
    inputs = prov["_crown_inputs"]
    roots = [{"genus": "Genus", "root": "0", "label": "chosen", "distance": repr(float(inputs["distance"])),
              "crown_age": repr(float(inputs["crown_age"])), "newick": "", "rate": repr(float(inputs["rate"])),
              "timetree_crown": ""}]
    roots += [{"genus": "Genus", "root": str(i), "label": alt["label"], "distance": repr(float(alt["distance"])),
               "crown_age": repr(float(alt["crown_age"])), "newick": alt["newick"],
               "rate": repr(float(inputs["rate"])), "timetree_crown": ""}
              for i, alt in enumerate(prov["_root_trees"], start=1)]
    tops = [{"genus": "Genus", "tree": str(t["tree"]), "distance": repr(float(t["distance"])),
             "crown_age": repr(float(t["crown_age"])), "newick": t["newick"]} for t in prov["_topologies"]]
    return point, roots, tops


def _run(settings, r, point, roots, tops):
    context = rp.GenusContext(MARKER["crown_age"], {})
    return rp.replicate_genus(settings, r, "Genus", point["newick"], float(point["crown_age"]), point=point,
                              stem=STEM, roots=roots, context=context, topologies=tops)


@needs_iqtree
def test_topologies_are_drawn_from_the_bootstrap_trees_in_place_of_roots():
    ingroup, outgroup = _genus()
    tree, prov = build_genus("Genus", ingroup, outgroup, STEM, MARKER, {})
    point, roots, tops = _point_and_tables(prov, tree)
    settings = rp.Settings.from_config({"n": 200, "seed": 3, "sources": {"genus_topologies": True,
                                                                          "genus_roots": True}})
    seen = set()
    for r in settings.replicates():
        row, draws = _run(settings, r, point, roots, tops)
        assert [d["source"] for d in draws] == ["genus_topologies"]  # no root draw alongside
        (draw,) = draws
        assert draw["central"] == 0 and 1 <= draw["value"] <= len(tops)
        boot = next(t for t in tops if t["tree"] == str(draw["value"]))
        expected = rp.GenusContext(MARKER["crown_age"], {}).crown(point, STEM, 1.0, float(boot["distance"]),
                                                                   roots[0]).age
        assert row["crown_age"] == pytest.approx(expected)
        assert rp._height(row["newick"]) == pytest.approx(expected, rel=1e-9)
        seen.add(draw["value"])
    assert len(seen) > len(tops) // 2
    # draws log the stored number of a tree, also where trees were left out
    gapped = [t for t in tops if t["tree"] != "1"]
    for r in range(1, 30):
        row, (draw,) = _run(settings, r, point, roots, gapped)
        assert str(draw["value"]) in {t["tree"] for t in gapped}
        boot = next(t for t in gapped if t["tree"] == str(draw["value"]))
        expected = rp.GenusContext(MARKER["crown_age"], {}).crown(point, STEM, 1.0, float(boot["distance"]),
                                                                   roots[0]).age
        assert row["crown_age"] == pytest.approx(expected)
    # without bootstrap trees, or with the source off, nothing changes
    off = rp.Settings.from_config({"n": 3, "seed": 3, "sources": {"genus_topologies": False}})
    assert _run(off, 1, point, roots, tops) == ({"replicate": 1, "genus": "Genus",
                                                  "seed": rp.Draws(off, 1, "genus:Genus").seed,
                                                  "crown_age": float(point["crown_age"]),
                                                  "newick": point["newick"]}, [])
    row, draws = _run(settings, 1, point, roots, [])
    assert all(d["source"] != "genus_topologies" for d in draws)


@needs_iqtree
def test_ml_lengths_are_kept_refitted_by_iqtree_or_refitted_to_k2p():
    """ml.lengths: a model has IQ-TREE fit the lengths of the fixed topologies under it (#210); ml keeps
    IQ-TREE's (#149); k2p, the default, fits them to K2P distances by least squares in timegraft (#148)."""
    import numpy as np
    from dendropy.calculate import treecompare
    from timegraft import distances
    ingroup, outgroup = _genus()
    items = ingroup + outgroup
    labels = [n for n, _ in items]
    k2p = distances.matrix([s for _, s in items], method="k2p")
    trees, built_by = {}, {}
    for lengths in ("K80", "k2p", "ml"):
        marker = {**MARKER, "ml": {**MARKER["ml"], "lengths": lengths}}
        _, _, tree, built = genus_tree("Genus", items, marker)
        pdm = tree.phylogenetic_distance_matrix()
        tx = {t.label: t for t in tree.taxon_namespace}
        trees[lengths] = np.array([[pdm(tx[a], tx[b]) if a != b else 0.0 for b in labels] for a in labels])
        built_by[lengths] = (tree, built)
    assert built_by["K80"][1]["method"] == "ml topology, K80 lengths"
    assert built_by["k2p"][1]["method"] == "ml topology, k2p lengths" and built_by["ml"][1]["method"] == "ml"
    iu = np.triu_indices(len(labels), 1)
    err = {k: float(np.abs(v[iu] - k2p[iu]).mean()) for k, v in trees.items()}
    # on this small toy genus K80 lengths on a fixed tree are close to K2P distances; least squares to them is closer still
    assert err["K80"] < 0.1 * float(k2p[iu].mean()) and err["k2p"] < err["ml"]
    # the topologies are IQ-TREE's, unchanged by the refit, and so are those of the bootstrap trees
    ml_tree, ml_built = built_by["ml"]
    k80_tree, k80_built = built_by["K80"]
    tn = dendropy.TaxonNamespace()

    def same(a, b):
        a = dendropy.Tree.get(data=a.as_string(schema="newick"), schema="newick", taxon_namespace=tn)
        b = dendropy.Tree.get(data=b.as_string(schema="newick"), schema="newick", taxon_namespace=tn)
        return treecompare.symmetric_difference(a, b) == 0

    assert same(ml_tree, k80_tree)
    assert len(k80_built["bootstrap"]) == len(ml_built["bootstrap"]) > 0
    assert all(same(a, b) for a, b in zip(ml_built["bootstrap"], k80_built["bootstrap"]))
    with pytest.raises(ValueError, match="lengths"):
        mltree.settings({"ml": {"lengths": "K80 +G"}})


@needs_iqtree
def test_best_puts_bionj_genus_trees_on_the_scale_of_ml_trees():
    """ml.lengths: best (#220): ML trees keep IQ-TREE's lengths under the ModelFinder model, and BioNJ trees (too
    many sequences for ML, or too few) get theirs from IQ-TREE under the ModelFinder model on their own
    topology. With fewer than 3 sequences IQ-TREE cannot fit, and the method says so."""
    from dendropy.calculate import treecompare
    ingroup, outgroup = _genus()
    items = ingroup + outgroup
    best = {**MARKER, "tree": "auto", "ml": {**MARKER["ml"], "model": "MFP", "lengths": "best"},
            "route": {"ml_max_sequences": 100, "max_gap_cells": 1.0, "max_frame_breaking": 1.0}}
    _, _, ml_tree, ml_built = genus_tree("Genus", items, best)
    assert ml_built["route"] == "ml" and ml_built["method"] == "ml"
    big = {**best, "route": {**best["route"], "ml_max_sequences": 4}}
    _, _, nj_tree, nj_built = genus_tree("Genus", items, big)
    _, _, k2p_tree, k2p_built = genus_tree("Genus", items, {**big, "ml": {**big["ml"], "lengths": "k2p"}})
    assert nj_built["route"] == "k2p" and k2p_built["method"] == "bionj"
    assert nj_built["method"] == "bionj; best-fit lengths" and nj_built["model"].startswith("k2p topology; lengths ")
    # the BioNJ topology is kept, and its lengths are IQ-TREE's, as long as those of the ML tree
    tn = dendropy.TaxonNamespace()
    a, b = (dendropy.Tree.get(data=t.as_string(schema="newick"), schema="newick", taxon_namespace=tn)
            for t in (nj_tree, k2p_tree))
    assert treecompare.symmetric_difference(a, b) == 0
    length = {k: t.length() for k, t in (("ml", ml_tree), ("nj", nj_tree), ("k2p", k2p_tree))}
    assert abs(length["nj"] - length["ml"]) < 0.01 * length["ml"] and length["nj"] != length["k2p"]
    # three sequences: fitted; two: kept, and said
    _, _, _, three = genus_tree("Genus", items[:3], best)
    assert three["method"] == "bionj: fewer than 4 sequences; best-fit lengths"
    _, _, _, two = genus_tree("Genus", items[:2], best)
    assert two["method"] == "bionj: fewer than 4 sequences; lengths k2p: fewer than 3 sequences"
    # other lengths leave BioNJ trees as they were
    _, _, _, plain = genus_tree("Genus", items[:3], {**best, "ml": {**best["ml"], "lengths": "ml"}})
    assert plain["method"] == "bionj: fewer than 4 sequences"


def _bionj_of(items):
    from timegraft import distances
    from timegraft.bionj import bionj
    labels = [n for n, _ in items]
    return bionj(labels, distances.matrix([s for _, s in items], method="k2p"))


def _splits(tree):
    return mltree._splits(tree)


@needs_iqtree
def test_best_uses_the_model_of_the_search_on_every_route():
    """#222 review: with a fixed ml.model, BioNJ trees are fitted under that model too, not under ModelFinder;
    with ModelFinder, ml.mset restricts it on both routes."""
    ingroup, outgroup = _genus()
    items = ingroup + outgroup
    fixed = {**MARKER, "tree": "auto", "ml": {**MARKER["ml"], "model": "HKY+G4", "lengths": "best"},
             "route": {"ml_max_sequences": 4, "max_gap_cells": 1.0, "max_frame_breaking": 1.0}}
    _, _, _, built = genus_tree("Genus", items, fixed)
    # IQ-TREE writes HKY+G4 as HKY+F+G4: the same model
    assert built["route"] == "k2p" and built["model"] == "k2p topology; lengths HKY+F+G4"
    assert built["length_scale"] == "best HKY+F+G4" and "version" in built["tree_program"]
    restricted = {**fixed, "ml": {**fixed["ml"], "model": "MFP", "mset": "JC,K2P"}}
    _, _, _, built = genus_tree("Genus", items, restricted)
    assert built["model"].split("lengths ")[1].split("+")[0] in ("JC", "K2P")
    ml_route = {**restricted, "route": {**restricted["route"], "ml_max_sequences": 100}}
    _, _, _, built = genus_tree("Genus", items, ml_route)
    assert built["route"] == "ml" and built["model"].split("+")[0] in ("JC", "K2P")
    assert built["length_scale"].startswith("best ")


@needs_iqtree
def test_fixed_topology_fits_are_repeatable_and_keep_the_tree():
    ingroup, outgroup = _genus()
    items = ingroup + outgroup
    start = _bionj_of(items)
    cfg = mltree.settings({"ml": {"model": "MFP", "threads": 1}})
    a, model_a, _ = mltree.fixed_lengths("Genus", items, start, cfg)
    b, model_b, _ = mltree.fixed_lengths("Genus", items, start, cfg)
    assert model_a == model_b and a.as_string(schema="newick") == b.as_string(schema="newick")
    assert _splits(a) == _splits(start)
    assert sorted(l.taxon.label for l in a.leaf_node_iter()) == sorted(n for n, _ in items)


def _hard_cases():
    rng = np.random.default_rng(11)
    root = BASES[rng.integers(0, 4, 600)]
    same = "".join(root)
    yield "identical", [(f"I{i}", same) for i in range(5)] + [("O", "".join(_mutate(rng, root, 60)))]
    yield "near_identical", [(f"N{i}", "".join(_mutate(rng, root, 1))) for i in range(6)]
    gappy = []
    for i in range(6):
        s = list("".join(_mutate(rng, root, 15)))
        a = int(rng.integers(0, 200))
        s[:a] = "-" * a
        gappy.append((f"G{i}", "".join(s)))
    yield "gap_heavy", gappy
    short = BASES[rng.integers(0, 4, 90)]
    yield "short", [(f"S{i}", "".join(_mutate(rng, short, 6))) for i in range(5)]
    yield "divergent", [(f"D{i}", "".join(_mutate(rng, root, 330))) for i in range(6)]
    yield "large", [(f"L{i}", "".join(_mutate(rng, _mutate(rng, root, 40 * (i % 5)), 10))) for i in range(200)]


@needs_iqtree
@pytest.mark.parametrize("case", [name for name, _ in _hard_cases()])
def test_fixed_topology_fits_on_hard_inputs_keep_tips_splits_and_sane_lengths(case):
    import math
    items = dict(_hard_cases())[case]
    start = _bionj_of(items)
    cfg = mltree.settings({"ml": {"model": "MFP", "threads": 2}})
    fitted, model, _ = mltree.fixed_lengths(case, items, start, cfg)
    assert sorted(l.taxon.label for l in fitted.leaf_node_iter()) == sorted(n for n, _ in items)
    assert _splits(fitted) == _splits(start) and model
    assert all(math.isfinite(n.edge.length) and n.edge.length >= 0
               for n in fitted.preorder_node_iter() if n is not fitted.seed_node)


@needs_iqtree
def test_a_failed_fit_keeps_k2p_lengths_and_says_so(monkeypatch):
    ingroup, outgroup = _genus()
    best = {**MARKER, "tree": "auto", "ml": {**MARKER["ml"], "model": "MFP", "lengths": "best"},
            "route": {"ml_max_sequences": 4, "max_gap_cells": 1.0, "max_frame_breaking": 1.0}}

    def fail(*args, **kwargs):
        err = RuntimeError("Genus: IQ-TREE's fitted tree does not have the topology it was given")
        err.seconds = 120.0  # the time the failed fit took is kept in tree_seconds
        raise err

    monkeypatch.setattr(mltree, "fixed_lengths", fail)
    _, _, _, built = genus_tree("Genus", ingroup + outgroup, best)
    assert built["method"] == "bionj; lengths k2p: fit failed" and built["length_scale"] == "k2p: fit failed"
    assert built["seconds"] >= 120.0


def test_best_with_alignment_free_bionj_is_refused_and_the_kmer_route_is_labelled():
    items = [("a", "ACGTACGTAC" * 30), ("b", "ACGTACGTAA" * 30), ("c", "ACGAACGTAA" * 30), ("d", "ACGAACCTAA" * 30)]
    refused = {**MARKER, "tree": "bionj", "distance": {"method": "kmer", "k": 8}, "ml": {"lengths": "best"}}
    with pytest.raises(ValueError, match="best needs aligned"):
        genus_tree("G", items, refused)
    kmer = {**MARKER, "tree": "auto", "ml": {**MARKER["ml"], "lengths": "best"},
            "route": {"max_gap_cells": -1.0}}  # every alignment counts as gappy: the k-mer route
    _, _, _, built = genus_tree("G", items, kmer)
    assert built["route"] == "kmer" and built["length_scale"] == "kmer: alignment-free, not refitted"


def test_bionj_with_aligned_distances_gets_best_lengths():
    pytest.importorskip("dendropy")
    if not any(shutil.which(e) for e in mltree.EXECUTABLES):
        pytest.skip("IQ-TREE not on PATH")
    ingroup, outgroup = _genus()
    plain = {**MARKER, "tree": "bionj", "ml": {**MARKER["ml"], "model": "MFP", "lengths": "best"}}
    _, _, _, built = genus_tree("Genus", ingroup + outgroup, plain)
    assert built["method"] == "bionj; best-fit lengths" and built["length_scale"].startswith("best ")


@needs_iqtree
def test_on_a_large_bionj_genus_the_model_is_chosen_on_a_sample_then_fitted_on_the_whole_tree():
    ingroup, outgroup = _genus()
    items = ingroup + outgroup
    start = _bionj_of(items)
    cfg = mltree.settings({"ml": {"model": "MFP", "mset": "JC,K2P", "model_sample": 4}})
    fitted, model, _ = mltree.fixed_lengths("Genus", items, start, cfg)
    assert model.endswith(f"(chosen on 4 of {len(items)})") and model.split("+")[0].split(" ")[0] in ("JC", "K2P")
    # the time includes the model choice on the sample: the seconds the caller gets cover both IQ-TREE runs
    import time as _time
    began = _time.perf_counter()
    _, _, seconds = mltree.fixed_lengths("Genus", items, start, cfg)
    assert 0.9 * (_time.perf_counter() - began) <= seconds
    assert _splits(fitted) == _splits(start)
    whole = mltree.settings({"ml": {"model": "MFP", "mset": "JC,K2P", "model_sample": 0}})
    assert "chosen on" not in mltree.fixed_lengths("Genus", items, start, whole)[1]
    fixed = mltree.settings({"ml": {"model": "HKY+G4", "model_sample": 4}})  # a named model is not chosen
    assert "chosen on" not in mltree.fixed_lengths("Genus", items, start, fixed)[1]
