"""The alignment screen runs before any tree is inferred, and no pair passed on shares zero sites (#210 review)."""

import numpy as np
import pytest

from timegraft import alignment, build
from timegraft.build import build_genus, screened_alignment

BASES = np.array(list("ACGT"))
MARKER = {
    "align": "none",
    "distance": {"method": "k2p"},
    "crown_age": {"method": "rate", "rate": 0.0115, "cap_fraction": 0.9},
    "dating": {"method": "mpl"},
    "alignment_check": {"min_overlap": 300, "max_columns": 860},
}


def _mutate(rng, seq, n):
    seq = seq.copy()
    sites = rng.choice(len(seq), size=n, replace=False)
    seq[sites] = [rng.choice([b for b in "ACGT" if b != seq[i]]) for i in sites]
    return seq


def _genus(seed=5, n=6):
    """A 658-site barcode alignment: ``n`` ingroup units, three outgroup units."""
    rng = np.random.default_rng(seed)
    root = BASES[rng.integers(0, 4, 658)]
    out = [(f"O{i}", "".join(_mutate(rng, _mutate(rng, root, 80), 5))) for i in range(3)]
    ingroup = [(f"G{i}", "".join(_mutate(rng, root, 8))) for i in range(n)]
    return rng, root, ingroup, out


def _guard(monkeypatch, forbidden):
    """Make the tree step fail if it sees any of ``forbidden``; record what it saw."""
    seen = []
    original = build._bionj

    def bionj(prepared, *args, **kwargs):
        names = {n for n, _ in prepared}
        assert not names & set(forbidden), f"inference saw {sorted(names & set(forbidden))}"
        seen.append(sorted(names))
        return original(prepared, *args, **kwargs)

    monkeypatch.setattr(build, "_bionj", bionj)
    return seen


def test_a_genus_of_staggered_500_bp_records_is_built_whole(monkeypatch):
    rng, root, ingroup, out = _genus()
    # records of 500 bp from either end of the barcode share 342 sites: nothing to set aside
    ingroup += [("five", "".join(_mutate(rng, root, 4))[:500] + "-" * 158),
                ("three", "-" * 158 + "".join(_mutate(rng, root, 4))[158:])]
    seen = _guard(monkeypatch, [])
    tree, prov = build_genus("Genus", ingroup, out, 40.0, MARKER, {})
    assert prov["status"] == "subtree" and prov["n_units"] == 8 and prov["overlap_action"] == ""
    assert prov["overlap_rounds"] == 1 and prov["min_pair_overlap"] == 342 == prov["min_pair_overlap_initial"]
    assert prov["outgroup_set_aside"] == "" and len(seen) == 1


def test_a_unit_the_screen_sets_aside_never_reaches_the_tree(monkeypatch):
    rng, root, ingroup, out = _genus()
    ingroup.append(("BOLD:AAA0001", "-" * 450 + "".join(_mutate(rng, root, 3))[450:]))  # 208 sites
    seen = _guard(monkeypatch, ["BOLD:AAA0001"])
    tree, prov = build_genus("Genus", ingroup, out, 40.0, MARKER, {})
    assert prov["overlap_set_aside"] == "BOLD:AAA0001:no_overlap" and prov["overlap_action"] == "set_aside"
    assert prov["n_units"] == 6 and prov["overlap_rounds"] == 2 and len(seen) == 1  # inferred once
    assert prov["min_pair_overlap_initial"] == 208 and prov["min_pair_overlap"] > 600


def test_flag_lists_the_unit_and_keeps_it(monkeypatch):
    rng, root, ingroup, out = _genus()
    ingroup.append(("frag", "-" * 450 + "".join(_mutate(rng, root, 3))[450:]))
    flag = {**MARKER, "alignment_check": {**MARKER["alignment_check"], "action": "flag"}}
    seen = _guard(monkeypatch, [])
    _, prov = build_genus("Genus", ingroup, out, 40.0, flag, {})
    assert prov["overlap_action"] == "flag" and prov["overlap_flagged"] == "frag:no_overlap"
    assert prov["overlap_set_aside"] == "" and prov["n_units"] == 7 and "frag" in seen[0]


def test_an_outgroup_without_a_site_in_common_is_dropped_whatever_the_action(monkeypatch):
    rng, root, ingroup, out = _genus()
    # an ingroup unit that passes the median screen, and an outgroup fragment at the other end: no site shared
    ingroup.append(("tail", "-" * 330 + "".join(_mutate(rng, root, 3))[330:]))
    out.append(("Ofrag", "".join(_mutate(rng, root, 60))[:320] + "-" * 338))
    for action in ("set_aside", "flag"):
        cfg = {**MARKER, "alignment_check": {**MARKER["alignment_check"], "action": action}}
        seen = _guard(monkeypatch, ["Ofrag"])
        _, prov = build_genus("Genus", ingroup, out, 40.0, cfg, {})
        assert prov["outgroup_set_aside"] == "Ofrag:outgroup_no_common_site", action
        assert "Ofrag" not in prov["outgroup"].split(";") and prov["n_units"] == 7 and len(seen) == 1


def test_an_ingroup_pair_without_a_site_in_common_loses_its_shorter_unit():
    full = "ACGT" * 165
    items = [(f"F{i}", full) for i in range(4)]
    items += [("five", full[:320] + "-" * 340), ("three", "-" * 330 + full[330:])]  # 330 sites against 320
    assert alignment.without_common_sites(items, {n for n, _ in items}) == {"five": "no_common_site"}
    assert alignment.without_common_sites(items[:4], {n for n, _ in items}) == {}


def test_successive_screens_until_nothing_fails(monkeypatch):
    rng, root, ingroup, out = _genus()
    ingroup.append(("short", "-" * 450 + "".join(_mutate(rng, root, 3))[450:]))  # no_overlap, round 1
    ingroup.append(("tail", "-" * 330 + "".join(_mutate(rng, root, 3))[330:]))   # passes the median screen
    out.append(("Ofrag", "".join(_mutate(rng, root, 60))[:320] + "-" * 338))     # shares nothing with tail
    seen = _guard(monkeypatch, ["short", "Ofrag"])
    _, prov = build_genus("Genus", ingroup, out, 40.0, MARKER, {})
    assert prov["overlap_set_aside"] == "short:no_overlap"
    assert prov["outgroup_set_aside"] == "Ofrag:outgroup_no_common_site"
    assert prov["overlap_rounds"] == 3 and len(seen) == 1 and prov["n_units"] == 7


def test_a_genus_left_with_one_unit_becomes_a_single_unit_genus(monkeypatch):
    rng, root, _, out = _genus()
    ingroup = [("a", "".join(_mutate(rng, root, 3))[:320] + "-" * 338),
               ("b", "-" * 320 + "".join(_mutate(rng, root, 3))[320:])]  # 338 sites, none shared with a
    seen = _guard(monkeypatch, ["a", "b"])
    tree, prov = build_genus("Genus", ingroup, out, 40.0, MARKER, {})
    assert prov["status"] == "single_unit" and prov["n_units"] == 1 and seen == []
    assert [leaf.taxon.label for leaf in tree.leaf_node_iter()] == ["b"]  # the unit with more sites is kept
    assert prov["overlap_set_aside"] == "a:no_overlap"
    assert prov["overlap_action"] == "single: fewer than two units retained"


def test_rebuilds_keep_the_units_the_screen_left_out(monkeypatch):
    rng, root, ingroup, out = _genus()
    ingroup.append(("short", "-" * 450 + "".join(_mutate(rng, root, 3))[450:]))
    ingroup.append(("long", "".join(_mutate(rng, root, 150))))  # a long branch: a rate outlier
    cfg = {**MARKER, "screening": {"enabled": True, "rate_outlier_z": 3.5}}
    _guard(monkeypatch, ["short"])
    _, prov = build_genus("Genus", ingroup, out, 40.0, cfg, {})
    assert prov["rate_outlier_action"] == "set_aside" and prov["rate_outliers"] == "long"
    assert prov["overlap_set_aside"] == "short:no_overlap" and prov["overlap_action"] == "set_aside"
    assert prov["n_units"] == 6 and prov["min_pair_overlap_initial"] == 208


def test_an_unknown_action_is_refused():
    _, _, ingroup, out = _genus()
    with pytest.raises(ValueError, match="action"):
        screened_alignment(ingroup + out, {**MARKER, "alignment_check": {"action": "drop"}}, None,
                           {n for n, _ in ingroup})
