"""Crown ages from the species sampled, and a plausibility test against the barcodes (#54)."""

import math
from pathlib import Path

import dendropy
import pytest

from timegraft.build import crown_decision
from timegraft.dating import crown_age, saturation_factor, timetree_plausibility
from timegraft.otol_static import CROWN_COLUMNS, Taxonomy, crown_ages
from timegraft.timetree import TimeTree

DATA = Path(__file__).parent / "data" / "otol"
ON = {"enabled": True, "rate_factor": 10, "saturation": 0.15}


def test_saturation_factor():
    assert saturation_factor(0.0, 0.15) == 1.0
    assert saturation_factor(0.0133, 0.15) == pytest.approx(1.047, abs=1e-3)  # saturation hides almost nothing
    assert saturation_factor(0.13, 0.15) == pytest.approx(2.325, abs=1e-3)
    # grows with distance, up to the cap
    assert saturation_factor(0.05, 0.15) < saturation_factor(0.1, 0.15) < saturation_factor(0.13, 0.15)


def test_saturation_factor_is_finite_at_and_above_the_plateau():
    # #136: from 0.9 of the plateau on, the factor stays at -ln(0.1) / 0.9
    at_cap = -math.log(0.1) / 0.9
    assert at_cap == pytest.approx(2.558, abs=1e-3)
    for d in (0.135, 0.137, 0.1499, 0.15, 0.16, 0.3, 10.0):
        assert math.isfinite(saturation_factor(d, 0.15))
        assert saturation_factor(d, 0.15) == pytest.approx(at_cap)
    # continuous at the cap, and below it as before
    assert saturation_factor(0.135 - 1e-9, 0.15) == pytest.approx(at_cap)
    assert saturation_factor(0.137, 0.15, cap=0.95) == pytest.approx(2.678, abs=1e-3)
    assert saturation_factor(0.2, 0.15, cap=0.99) == pytest.approx(-math.log(0.01) / 0.99)
    for bad in (0, 1, 1.5):
        with pytest.raises(ValueError):
            saturation_factor(0.1, 0.15, cap=bad)


def test_too_old_check_and_barcode_cap_work_beyond_the_plateau():
    # a genus beyond the plateau (d 0.2, barcode age 17.4 Ma at 0.0115): before #136 any TimeTree crown passed
    rate, d = 0.0115, 0.2
    kw = dict(method="rate", rate=rate, estimate="timetree_midpoint")
    old = crown_age("G", 2000.0, _tree(d), {}, plausibility=ON, suggested={"G": 1000.0}, **kw)
    assert old.plausibility == "implausible" and old.source == "midpoint_timetree_demoted"
    assert old.ratio_allowed == pytest.approx(10 * -math.log(0.1) / 0.9) and old.saturation_capped
    assert "saturation factor at its cap" in crown_decision(old, "sampled")
    ok = crown_age("G", 2000.0, _tree(d), {}, plausibility=ON, suggested={"G": 300.0}, **kw)
    assert ok.plausibility == "plausible" and ok.source == "timetree"
    # with only the stem above it, the barcodes bound the crown too
    capped = crown_age("G", 2000.0, _tree(d), {}, plausibility={**ON, "barcode_cap": True}, **kw)
    assert capped.upper_source == "barcodes" and math.isfinite(capped.upper)
    assert capped.upper == pytest.approx(d / rate * 10 * -math.log(0.1) / 0.9)
    assert capped.saturation_capped and "below the barcode cap" in crown_decision(capped)
    # the midpoint against the stem (177 Ma) is within it; it is not moved
    assert capped.source == "midpoint" and capped.age == pytest.approx(math.sqrt(d / rate * 1800.0))
    # below the cap nothing is flagged
    young = crown_age("G", 2000.0, _tree(0.05), {}, plausibility=ON, suggested={"G": 10.0}, **kw)
    assert not young.saturation_capped and "saturation" not in crown_decision(young)


@pytest.mark.parametrize("tt, barcode, d, verdict", [
    (69.05, 1.16, 0.0133, "implausible"),   # Ruditapes in the analysis: 59 times the barcode age at 1.3%
    (443.7, 11.93, 0.137, "implausible"),   # Haliclona: 37 times, saturation allows about 26 (capped, #136)
    (193.1, 8.12, 0.0934, "implausible"),   # Hydra
    (20.0, 5.0, 0.05, "plausible"),         # a typical genus: four times the barcode minimum
    (60.0, 5.0, 0.14, "plausible"),         # near saturation, much older crowns are possible
    (3.0, 5.0, 0.05, "plausible"),          # younger than the barcode minimum, within a faster rate
    (1.15, 13.8, 0.16, "implausible_young"),  # Gammarus: 4 of 184 species known to TimeTree, all close
])
def test_timetree_plausibility(tt, barcode, d, verdict):
    got, ratio, allowed = timetree_plausibility(tt, barcode, d)
    assert got == verdict
    assert ratio == pytest.approx(tt / barcode)


def _tree(d):
    return dendropy.Tree.get(data=f"(A:{d},B:{d});", schema="newick", rooting="force-rooted")


def test_implausible_timetree_crown_is_demoted_to_an_upper_bound():
    # barcode age 1.3 Ma (d 0.013 at rate 0.01); TimeTree says 69 Ma, stem 232 Ma
    kw = dict(method="rate", rate=0.01, suggested={"G": 69.0}, estimate="timetree_midpoint")
    used = crown_age("G", 232, _tree(0.013), {}, **kw)
    assert (used.source, used.age, used.plausibility) == ("timetree", 69.0, "")  # no test, as before
    demoted = crown_age("G", 232, _tree(0.013), {}, plausibility=ON, **kw)
    assert demoted.source == "midpoint_timetree_demoted" and demoted.plausibility == "implausible"
    assert demoted.age == pytest.approx(math.sqrt(1.3 * 69.0))
    assert demoted.upper == 69.0 and demoted.upper_source == "timetree"  # still the upper bound
    assert demoted.timetree_ratio == pytest.approx(69.0 / 1.3) and demoted.ratio_allowed < 11
    # a plausible TimeTree crown stays the answer
    kept = crown_age("G", 232, _tree(0.05), {}, plausibility=ON, **{**kw, "suggested": {"G": 20.0}})
    assert (kept.source, kept.age, kept.plausibility) == ("timetree", 20.0, "plausible")
    off = crown_age("G", 232, _tree(0.013), {}, plausibility={"enabled": False}, **kw)
    assert off.source == "timetree" and off.plausibility == ""
    # the fraction method has no age from the barcodes to test against
    frac = crown_age("G", 232, _tree(0.013), {}, method="fraction", fraction=0.5, suggested={"G": 69.0},
                     estimate="timetree_midpoint", plausibility=ON)
    assert frac.source == "timetree" and frac.plausibility == ""
    # with other estimates TimeTree is only ever an upper bound; the test is still recorded
    mid = crown_age("G", 232, _tree(0.013), {}, plausibility=ON, **{**kw, "estimate": "midpoint"})
    assert mid.source == "midpoint" and mid.plausibility == "implausible"


def test_too_young_timetree_crown_is_not_used():
    # barcode age 13.8 Ma; TimeTree 1.15 Ma, from species that do not span the crown; stem 53 Ma
    kw = dict(method="rate", rate=0.01, suggested={"G": 1.15}, estimate="timetree_midpoint", plausibility=ON)
    young = crown_age("G", 53, _tree(0.138), {}, **kw)
    assert young.plausibility == "implausible_young" and young.upper_source == "stem"
    assert young.source == "midpoint" and young.age == pytest.approx(math.sqrt(13.8 * 0.9 * 53))
    assert "too young" in crown_decision(young, "sampled") and "stem cap" in crown_decision(young, "sampled")
    before = crown_age("G", 53, _tree(0.138), {}, **{**kw, "plausibility": None})
    assert (before.source, before.age) == ("timetree", 1.15)


def test_crown_decision():
    kw = dict(method="rate", rate=0.01, suggested={"G": 69.0}, estimate="timetree_midpoint", plausibility=ON)
    demoted = crown_age("G", 232, _tree(0.013), {}, **kw)
    text = crown_decision(demoted, "sampled")
    assert text.startswith("timetree[sampled] implausible (ratio 53.1 > ") and "midpoint of barcodes" in text
    kept = crown_age("G", 232, _tree(0.05), {}, **{**kw, "suggested": {"G": 20.0}})
    assert crown_decision(kept, "global_fallback") == "timetree[global_fallback] (plausible)"
    none = crown_age("G", 232, _tree(0.05), {}, method="rate", rate=0.01, estimate="timetree_midpoint")
    assert crown_decision(none) == "midpoint of barcodes and stem cap"
    assert crown_decision(crown_age("G", 50, _tree(0.05), {"G": 20.0}, method="rate", rate=0.01)) == "table"


def _fake(ages):
    def fetch(url, payload=None):
        ids = [int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")]
        return {"found_ids": ids, "precomputed_age": ages.get(frozenset(ids))}

    return fetch


@pytest.fixture(scope="module")
def taxonomy():
    return Taxonomy(DATA / "taxonomy.tsv", {"Mytilus", "Ostrea"}, context="Metazoa")


def test_sampled_species_crown(taxonomy):
    # TimeTree knows the two Mytilus species of OTT (6550, 6551), and a third (6549, from COL) that is
    # the one sampled with M. edulis
    tt = TimeTree(fetch=_fake({frozenset({6550, 6551}): 5.0, frozenset({6549, 6550}): 1.5}))
    rows = crown_ages(taxonomy, tt, ["Mytilus"], sampled={"Mytilus": {"Mytilus edulis", "Mytilus galloprovincialis"}},
                      species_ncbi={"Mytilus galloprovincialis": 6549})
    assert len(rows) == 1 and set(rows[0]) == set(CROWN_COLUMNS)
    row = rows[0]
    assert (row["crown_age"], row["crown_basis"], row["n_sampled_species"]) == ("1.5000", "sampled", 2)
    assert row["sampled_crown_age"] == "1.5000" and row["global_crown_age"] == "5.0000"
    assert row["query_ids"] == "6549+6550"
    # the global basis, as before #54
    row = crown_ages(taxonomy, tt, ["Mytilus"], sampled={"Mytilus": {"Mytilus edulis"}}, basis="global")[0]
    assert (row["crown_age"], row["crown_basis"], row["sampled_crown_age"]) == ("5.0000", "global", "")


def test_sampled_species_fallbacks(taxonomy):
    tt = TimeTree(fetch=_fake({frozenset({6550, 6551}): 5.0}))
    # one species sampled: its subtree is within a species, so no TimeTree crown
    row = crown_ages(taxonomy, tt, ["Mytilus"], sampled={"Mytilus": {"Mytilus edulis"}})[0]
    assert (row["crown_age"], row["crown_basis"], row["n_sampled_species"]) == ("", "single_sampled_species", 1)
    row = crown_ages(taxonomy, tt, ["Mytilus"], sampled={"Mytilus": {"Mytilus edulis"}}, single_species="global")[0]
    assert (row["crown_age"], row["crown_basis"]) == ("5.0000", "global_fallback")
    # sampled species TimeTree cannot date: the global crown
    row = crown_ages(taxonomy, tt, ["Mytilus"], sampled={"Mytilus": {"Mytilus edulis", "Mytilus x"}},
                     species_ncbi={"Mytilus x": 999})[0]
    assert (row["crown_age"], row["crown_basis"]) == ("5.0000", "global_fallback")
    # no species names in the records: the global crown
    row = crown_ages(taxonomy, tt, ["Mytilus"], sampled={})[0]
    assert (row["crown_age"], row["crown_basis"], row["n_sampled_species"]) == ("5.0000", "global", "")
    with pytest.raises(ValueError):
        crown_ages(taxonomy, tt, ["Mytilus"], basis="regional")


CAP = {**ON, "barcode_cap": True}


def test_barcode_cap_on_the_midpoint():
    # Marthasterias (#79): one species in two units, barcode age 1.29 Ma, stem 366.5 Ma, no TimeTree crown
    rate, d = 0.0115, 0.0148
    kw = dict(method="rate", rate=rate, estimate="timetree_midpoint", n_units=2, n_species=1)
    before = crown_age("G", 366.5, _tree(d), {}, plausibility=ON, **kw)
    assert before.source == "midpoint" and before.upper_source == "stem"
    assert before.age == pytest.approx(math.sqrt(d / rate * 0.9 * 366.5)) and before.age > 20
    capped = crown_age("G", 366.5, _tree(d), {}, plausibility=CAP, **kw)
    allowed = 10 * saturation_factor(d, 0.15)
    assert capped.upper_source == "barcodes" and capped.upper == pytest.approx(d / rate * allowed)
    # the midpoint against the stem (20.6 Ma) is more than the barcodes allow: it goes to their bound
    assert capped.source == "midpoint_barcode_max" and capped.age == pytest.approx(d / rate * allowed)
    assert 13 < capped.age < 14 and capped.lower == pytest.approx(d / rate)
    # where the midpoint against the stem is within the barcode bound, it stays: only the bound is reported
    mild = crown_age("G", 60.0, _tree(d), {}, plausibility=CAP, **kw)
    assert mild.upper_source == "barcodes" and mild.upper == pytest.approx(d / rate * allowed)
    assert mild.source == "midpoint" and mild.age == pytest.approx(math.sqrt(d / rate * 54.0))
    # where the stem is the tighter bound, it stays the bound
    near = crown_age("G", 10.0, _tree(d), {}, plausibility=CAP, **kw)
    assert near.upper_source == "stem" and near.upper == pytest.approx(9.0)
    # off by default, and with the plausibility test off
    assert crown_age("G", 366.5, _tree(d), {}, plausibility={**CAP, "barcode_cap": False}, **kw).upper_source == "stem"
    assert crown_age("G", 366.5, _tree(d), {}, plausibility={**CAP, "enabled": False}, **kw).upper_source == "stem"
    # the minimum estimate is unaffected: the cap is always above the barcode age
    low = crown_age("G", 366.5, _tree(d), {}, plausibility=CAP, **{**kw, "estimate": "minimum"})
    assert low.source == "rate" and low.age == pytest.approx(d / rate)


def test_barcode_cap_not_where_units_lump_species():
    # Callogorgia (#79): 9 species named in 3 units, COI too slow to tell them apart
    kw = dict(method="rate", rate=0.0115, estimate="timetree_midpoint", plausibility=CAP)
    lumped = crown_age("G", 244.3, _tree(0.0198), {}, n_units=3, n_species=9, **kw)
    assert lumped.upper_source == "stem" and lumped.age > 19
    # as many species as units is no lumping; without species counts the cap applies
    even = crown_age("G", 244.3, _tree(0.0198), {}, n_units=3, n_species=3, **kw)
    assert even.upper_source == "barcodes" and even.source == "midpoint_barcode_max"
    assert crown_age("G", 244.3, _tree(0.0198), {}, **kw).upper_source == "barcodes"


def test_barcode_cap_not_where_timetree_or_the_table_bound_the_crown():
    kw = dict(method="rate", rate=0.01, estimate="timetree_midpoint", plausibility=CAP, n_units=2, n_species=1)
    # a TimeTree crown is evidence about the node: it is tested (#54), not capped
    tt = crown_age("G", 232, _tree(0.013), {}, suggested={"G": 69.0}, **kw)
    assert tt.source == "midpoint_timetree_demoted" and tt.upper == 69.0 and tt.upper_source == "timetree"
    table = crown_age("G", 232, _tree(0.013), {"G": {"max": 100.0}}, **kw)
    assert table.upper_source == "table" and table.upper == 100.0
    # saturated distances allow any age, so there is no cap
    sat = crown_age("G", 400, _tree(0.16), {}, **kw)
    assert sat.upper_source == "stem"


def test_species_names_per_unit():
    from timegraft.build import species_names

    records = [{"unit_id": "U1", "species": "Marthasterias glacialis"},
               {"unit_id": "U1", "species": " Marthasterias  glacialis "},
               {"unit_id": "U1", "species": "Marthasterias sp."},
               {"unit_id": "U2", "species": "Marthasterias cf. glacialis"},
               {"unit_id": "U2", "species": "Marthasterias"},
               {"unit_id": "U2", "species": ""},
               {"unit_id": "U3", "species": "Callogorgia verticillata"},
               {"unit_id": "U3", "species": "Callogorgia gilberti"}]
    assert species_names(records) == {"U1": {"Marthasterias glacialis"},
                                      "U3": {"Callogorgia gilberti", "Callogorgia verticillata"}}


def test_crown_decision_with_the_barcode_cap():
    kw = dict(method="rate", rate=0.0115, estimate="timetree_midpoint", plausibility=CAP, n_units=2, n_species=1)
    mild = crown_age("G", 60.0, _tree(0.0148), {}, **kw)
    assert crown_decision(mild) == "midpoint of barcodes and stem cap, below the barcode cap"
    capped = crown_age("G", 366.5, _tree(0.0148), {}, **kw)
    assert crown_decision(capped) == "midpoint of barcodes and stem cap, at the barcode cap"


def test_barcode_cap_not_where_the_table_gives_only_a_minimum():
    # barcode age 1 Ma, stem 1,000 Ma, a table minimum of 20 Ma: the table is evidence about the crown, and the
    # barcode bound (about 10 Ma) would put the crown below it
    kw = dict(method="rate", rate=0.01, estimate="timetree_midpoint", plausibility=CAP, n_units=2, n_species=1)
    tabled = crown_age("G", 1000.0, _tree(0.01), {"G": {"min": 20.0}}, **kw)
    assert tabled.upper_source == "stem" and tabled.age >= 20.0
    assert tabled.age == pytest.approx(crown_age("G", 1000.0, _tree(0.01), {"G": {"min": 20.0}},
                                                 **{**kw, "plausibility": ON}).age)


def test_species_names_are_reduced_to_binomials():
    from timegraft.build import species_names

    records = [{"unit_id": "U1", "species": "Genus alpha"},
               {"unit_id": "U1", "species": "Genus alpha alpha"},
               {"unit_id": "U2", "species": "Genus alpha beta"},
               {"unit_id": "U2", "species": "Genus alpha Linnaeus, 1758"},
               {"unit_id": "U2", "species": "Genus (Subgenus) alpha"},
               {"unit_id": "U2", "species": "Genus (Subgenus) sp."}]
    names = species_names(records)
    assert names == {"U1": {"Genus alpha"}, "U2": {"Genus alpha"}}
    assert len(set().union(*names.values())) == 1


def test_plausibility_per_taxon_takes_the_most_specific_rank():
    """#83: by_taxon overrides the plateau and its cap for a class, and leaves the rest as they were."""
    from timegraft.dating import plausibility_for, taxa_from_source

    cfg = {"enabled": True, "saturation": 0.15, "saturation_cap": 0.9, "rate_factor": 10,
           "by_taxon": {"class": {"Insecta": {"saturation": 0.133, "saturation_cap": 0.965}},
                        "order": {"Hymenoptera": {"rate_factor": 8}}}}
    beetle, source = plausibility_for(cfg, {"genus": "Carabus", "order": "Coleoptera", "class": "Insecta"})
    assert source == "class:Insecta"
    assert beetle == {"enabled": True, "saturation": 0.133, "saturation_cap": 0.965, "rate_factor": 10}
    wasp, source = plausibility_for(cfg, {"order": "Hymenoptera", "class": "Insecta"})
    assert source == "order:Hymenoptera" and wasp["rate_factor"] == 8 and wasp["saturation"] == 0.15
    snail, source = plausibility_for(cfg, {"class": "Gastropoda"})
    assert source == "default" and "by_taxon" not in snail and snail["saturation"] == 0.15
    assert plausibility_for(cfg, None)[1] == "default"
    assert plausibility_for(None, {"class": "Insecta"}) == ({}, "default")
    assert taxa_from_source("class:Insecta") == {"class": "Insecta"} and taxa_from_source("default") == {}


def test_plausibility_per_taxon_rejects_other_settings_and_ranks():
    import pytest

    from timegraft.dating import plausibility_for

    with pytest.raises(ValueError, match="only"):
        plausibility_for({"by_taxon": {"class": {"Insecta": {"enabled": False}}}}, {"class": "Insecta"})
    with pytest.raises(ValueError, match="unknown ranks"):
        plausibility_for({"by_taxon": {"kingdom": {"Animalia": {"saturation": 0.1}}}}, {})


def test_the_insect_plateau_changes_the_allowance_only_for_insects():
    """The configured by_taxon entry: a lower plateau and a later cap raise the allowance near saturation."""
    from pathlib import Path

    import yaml

    from timegraft.dating import plausibility_for, saturation_factor

    root = Path(__file__).resolve().parents[1]
    cfg = yaml.safe_load(open(root / "config/config.yaml"))["markers"]["coi"]["crown_age"]["plausibility"]
    insect, _ = plausibility_for(cfg, {"class": "Insecta"})
    other, _ = plausibility_for(cfg, {"class": "Bivalvia"})
    assert other["saturation"] == cfg["saturation"] and other["saturation_cap"] == cfg["saturation_cap"]
    d = 0.13
    assert saturation_factor(d, insect["saturation"], insect["saturation_cap"]) > \
        saturation_factor(d, other["saturation"], other["saturation_cap"])
