"""Barcode-compliant records, longest representatives and alignments that overlap (#210)."""

import numpy as np
import pytest

from timegraft import alignment, filters
from timegraft.build import build_genus
from timegraft.units import representatives

BASES = np.array(list("ACGT"))
MARKER = {
    "align": "none",
    "distance": {"method": "k2p"},
    "crown_age": {"method": "rate", "rate": 0.0115, "cap_fraction": 0.9},
    "dating": {"method": "mpl"},
}


def _rec(rid, unit, seq, genus="G"):
    return {"record_id": rid, "unit_id": unit, "genus": genus, "sequence": seq}


def test_the_longest_record_represents_a_bin_counting_up_to_700_bases():
    recs = [_rec("r1", "B1", "ACGT" * 75),                # 300
            _rec("r2", "B1", "ACGT" * 164 + "AC"),        # 658
            _rec("r3", "B1", "ACGT" * 164 + "AN"),        # 657 unambiguous, one ambiguous
            _rec("r0", "B1", "ACGT" * 385)]               # 1,540: counts as 700, and beats r2 on length
    reps, _ = representatives(recs, rule="longest")
    assert reps[0]["record_id"] == "r0" and reps[0]["rule"] == "longest" and reps[0]["length"] == 1540
    # without the whole-gene record, the barcode without an ambiguous base wins
    reps, _ = representatives(recs[:3], rule="longest")
    assert reps[0]["record_id"] == "r2" and reps[0]["length"] == 658


def test_of_records_at_the_cap_the_one_with_fewest_bases_beyond_it_wins():
    recs = [_rec("a", "B1", "ACGT" * 387), _rec("b", "B1", "ACGT" * 177), _rec("c", "B1", "ACGT" * 172)]
    # a (1,548) and b (708) both count as 700 and beat c (688); b has 8 bases beyond 700, a has 848
    assert representatives(recs, rule="longest")[0][0]["record_id"] == "b"


def test_whole_gene_records_are_trimmed_to_the_barcode_however_many_there_are():
    rng = np.random.default_rng(1)
    gene = "".join(rng.choice(BASES, 1548))
    barcode = slice(48, 705)                                          # 657 bases
    short = ["-" * 48 + gene[barcode] + "-" * (1548 - 705)] * 2
    items = [(f"g{i}", gene) for i in range(3)] + [(f"s{i}", s) for i, s in enumerate(short)]
    # three of five sequences are whole-gene: counted over all, every column is covered by at least half
    assert len(alignment.trim(items, 0.5)[0][1]) == 1548
    # counted over the barcodes only, the whole-gene records lose their overhangs
    trimmed = alignment.trim(items, 0.5, max_length=700)
    assert {len(s) for _, s in trimmed} == {657} and trimmed[0][1] == gene[barcode]
    # with no sequence that short, the cover is counted over all of them
    assert len(alignment.trim(items[:3], 0.5, max_length=700)[0][1]) == 1548


def test_ties_are_broken_by_record_id_and_the_medoid_stays_the_default():
    recs = [_rec("b", "B1", "A" * 658), _rec("a", "B1", "C" * 658), _rec("c", "B1", "G" * 400)]
    assert representatives(recs, rule="longest")[0][0]["record_id"] == "a"
    assert representatives(recs)[0][0]["rule"] == "medoid"
    with pytest.raises(ValueError):
        representatives(recs, rule="shortest")


def test_a_reverse_complemented_record_has_its_own_reason():
    rng = np.random.default_rng(0)
    seq = None
    while seq is None:  # a random sequence with an open forward frame and none reverse-complemented
        s = "".join(rng.choice(BASES, 600))
        if filters.has_open_frame(s, 5) and not filters.has_open_frame(filters.reverse_complement(s), 5):
            seq = s
    assert filters.check_coi(seq, min_length=500) is None
    assert filters.check_coi(filters.reverse_complement(seq), min_length=500) == "reverse_complement"
    assert filters.check_coi(seq[:400], min_length=500) == "too_short"


def test_units_without_overlap_and_staggered_alignments_are_found():
    full = "ACGT" * 165
    aligned = [(f"F{i}", full) for i in range(4)]
    aligned += [("five", full[:320] + "-" * 340), ("three", "-" * 340 + full[340:])]
    check = alignment.overlap_check(aligned, {n for n, _ in aligned}, min_overlap=300, max_columns=860)
    assert check["min_pair_overlap"] == 0 and not check["too_long"]
    assert check["no_overlap"] == []  # each fragment still shares 320 sites with the four full sequences
    check = alignment.overlap_check(aligned, {n for n, _ in aligned}, min_overlap=400)
    assert sorted(check["no_overlap"]) == ["five", "three"]
    # a fragment the aligner put beyond the end of the others makes the alignment long
    stag = [(n, s + "-" * 400) for n, s in aligned[:4]] + [("off", "-" * 660 + "ACGT" * 100)]
    check = alignment.overlap_check(stag, {n for n, _ in stag}, min_overlap=300, max_columns=860)
    assert check["too_long"] and check["columns"] == 1060
    assert check["no_overlap"] == ["off"] and check["staggered"] == []  # listed once, under its first reason


def _mutate(rng, seq, n):
    seq = seq.copy()
    sites = rng.choice(len(seq), size=n, replace=False)
    seq[sites] = [rng.choice([b for b in "ACGT" if b != seq[i]]) for i in sites]
    return seq


def test_a_unit_without_overlap_is_set_aside_from_the_genus_subtree():
    rng = np.random.default_rng(5)
    root = BASES[rng.integers(0, 4, 600)]
    out = [(f"O{i}", "".join(_mutate(rng, _mutate(rng, root, 80), 5))) for i in range(3)]
    ingroup = [(f"G{i}", "".join(_mutate(rng, root, 8))) for i in range(6)]
    frag = "".join(_mutate(rng, root, 3))
    ingroup.append(("BOLD:AAA0001", "-" * 450 + frag[450:]))  # 150 sites; a BOLD id, with a colon
    marker = {**MARKER, "alignment_check": {"min_overlap": 300, "max_columns": 860}}
    tree, prov = build_genus("Genus", ingroup, out, 40.0, marker, {})
    assert prov["overlap_set_aside"] == "BOLD:AAA0001:no_overlap" and prov["overlap_action"] == "set_aside"
    assert prov["n_units"] == 6 and "BOLD:AAA0001" not in {l.taxon.label for l in tree.leaf_node_iter()}
    assert prov["aln_columns"] == 600 and int(prov["min_pair_overlap"]) > 500  # of the rebuilt genus
    _, flagged = build_genus("Genus", ingroup, out, 40.0,
                             {**marker, "alignment_check": {"min_overlap": 300, "action": "flag"}}, {})
    assert flagged["overlap_action"] == "flag" and flagged["n_units"] == 7
    assert flagged["min_pair_overlap"] == 150
    _, plain = build_genus("Genus", ingroup, out, 40.0, MARKER, {})  # no check configured: as before
    assert plain["overlap_set_aside"] == "" and plain["aln_columns"] == ""
