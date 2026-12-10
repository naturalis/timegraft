"""Alignment of coding genera and the per-genus choice of tree method (#148)."""

import shutil

import numpy as np
import pytest

from timegraft import alignment
from timegraft.build import ROUTE_DEFAULTS, align_genus, genus_tree, route
from timegraft.geneticcode import translate

needs_mafft = pytest.mark.skipif(shutil.which("mafft") is None, reason="MAFFT not installed")
CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "AGA", "AGG")]


def _coding(rng, n_codons):
    return "".join(rng.choice(CODONS) for _ in range(n_codons))


def _mutate(rng, seq, n):
    seq = list(seq)
    for i in rng.choice(len(seq), size=n, replace=False):
        seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    out = "".join(seq)
    # keep every codon open in frame 0
    return "".join(c if c not in ("TAA", "TAG", "AGA", "AGG") else "GCT" for c in (out[i:i + 3] for i in
                   range(0, len(out), 3)))


def test_trim_cuts_poorly_covered_ends_in_whole_codons():
    items = [("a", "AAACCCGGGTTT---------"), ("b", "---CCCGGGTTTAAA------"), ("c", "---CCCGGGTTT---GGGCCC")]
    out = alignment.trim(items, 0.5)
    assert [s for _, s in out] == ["CCCGGGTTT", "CCCGGGTTT", "CCCGGGTTT"]
    assert alignment.trim(items, 0) == items


def test_measures_count_gaps_frame_breaks_and_divergence():
    a = "ACGT" * 30
    b = "ACGA" * 30
    c = "AC-T" * 30  # single-base gaps: frame-breaking
    m = alignment.measures([("a", a), ("b", b), ("c", c), ("o", a)], {"a", "b", "c"})
    assert m["gap_cells"] == pytest.approx(30 / (4 * 120))
    assert m["frame_breaking"] == pytest.approx(1 / 3)
    assert m["max_p"] == pytest.approx(0.25)


@needs_mafft
def test_codon_alignment_puts_gaps_between_codons():
    rng = np.random.default_rng(2)
    base = _coding(rng, 120)
    seqs = [("a", base), ("b", _mutate(rng, base, 20)), ("c", _mutate(rng, base, 30))]
    # a codon deleted in one sequence, and one sequence a fragment starting at codon 40
    seqs.append(("d", base[:150] + base[153:]))
    seqs.append(("e", base[120:300]))
    from timegraft.build import align_mafft
    nt = align_mafft(seqs)
    out = alignment.codon_align(seqs, nt)
    assert len({len(s) for _, s in out}) == 1 and len(out[0][1]) % 3 == 0
    for (name, raw), (_, aligned) in zip(seqs, out):
        assert aligned.replace("-", "") == raw[: len(raw) - len(raw) % 3]
        assert all(len(run) % 3 == 0 for run in alignment.GAP_RUN.findall(aligned.strip("-")))
        assert translate(aligned.replace("---", ""), 5).count("*") == 0
    assert alignment.measures(out, {"a", "b", "c", "d", "e"})["frame_breaking"] == 0


@needs_mafft
def test_codon_alignment_gives_way_where_a_sequence_has_no_open_frame():
    rng = np.random.default_rng(3)
    base = _coding(rng, 60)
    stops = "TAAA" * 60  # a stop in every frame, under every code tried
    from timegraft.build import align_mafft
    items = [("a", base), ("b", stops)]
    assert alignment.codon_align(items, align_mafft(items)) is None
    aligned, how = align_genus(items, {"align": "codon", "trim": 0})
    assert how == "mafft (no open frame)"


def test_route_branches():
    rule = dict(ROUTE_DEFAULTS)
    good = {"gap_cells": 0.02, "frame_breaking": 0.0, "max_p": 0.1}
    assert route(20, good, rule)[0] == "ml"
    assert route(rule["ml_max_sequences"] + 1, good, rule)[0] == "k2p"
    assert route(20, {**good, "gap_cells": 0.5}, rule)[0] == "kmer"
    assert route(20, {**good, "frame_breaking": 0.2}, rule)[0] == "kmer"
    # divergence is flagged, not routed
    assert route(20, {**good, "max_p": 0.6}, rule)[0] == "ml"


def test_auto_records_route_and_measures_without_iqtree_for_large_genera():
    rng = np.random.default_rng(5)
    base = _coding(rng, 100)
    items = [(f"u{i}", _mutate(rng, base, 10)) for i in range(6)]
    marker = {"align": "none", "trim": 0.5, "tree": "auto", "distance": {"method": "k2p"},
              "route": {"ml_max_sequences": 3}}
    _, labels, tree, built = genus_tree("G", items, marker, {"u0", "u1", "u2", "u3"})
    assert built["route"] == "k2p" and built["method"] == "bionj" and "above 3" in built["route_reason"]
    assert float(built["aln_gap_cells"]) == 0 and built["divergence_flag"] == ""
    # a gappy alignment goes to k-mers, on the unaligned sequences
    gappy = [(n, s[:150] + "-" * 150) if i % 2 else (n, s) for i, (n, s) in enumerate(items)]
    marker = {**marker, "trim": 0, "route": {"max_gap_cells": 0.1}}
    _, _, _, built = genus_tree("G", gappy, marker, {"u0", "u1", "u2", "u3"})
    assert built["route"] == "kmer" and built["model"] == "kmer"
