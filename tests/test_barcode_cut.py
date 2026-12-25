"""#221: genera with only whole-gene COI records are cut to the barcode region found from reference barcodes."""
import csv
import gzip
import shutil
from pathlib import Path

import pytest

from timegraft import alignment, build

needs_mafft = pytest.mark.skipif(shutil.which("mafft") is None, reason="MAFFT not installed")
RECORDS = Path(__file__).resolve().parents[1] / "data/calibration/records_Arthropoda.tsv.gz"
CFG = {"align": "codon", "trim": 0.5, "trim_max_length": 700}


def _records(genus, low, high, n):
    csv.field_size_limit(10 ** 8)
    with gzip.open(RECORDS, "rt") as handle:
        rows = [(r["record_id"], r["sequence"]) for r in csv.DictReader(handle, delimiter="\t")
                if r["genus"] == genus and low <= len(r["sequence"]) <= high and not set(r["sequence"]) - set("ACGT")]
    return rows[:n]


def test_the_shipped_references_are_barcodes():
    refs = alignment.references("coi")
    assert len(refs) == 4 and {len(s) for _, s in refs} <= {652, 658}
    assert alignment.references("") == []


@needs_mafft
def test_whole_gene_records_alone_are_cut_to_the_barcode():
    """Polistes: four whole-gene records (1,500 bases or more) alone. Counted over all of them the cover keeps the whole gene; with the
    reference barcodes, the region is the one its barcodes give when aligned with them (#210), to within two
    codons at either end (as for 138 of the 148 records in data/compute/results/audit/barcode_cut)."""
    whole, barcodes = _records("Polistes", 1500, 2000, 4), _records("Polistes", 640, 670, 6)
    kept, how = build.align_genus(whole, CFG)
    assert len(kept[0][1]) > 1300 and how == "codon"
    cut, how = build.align_genus(whole, {**CFG, "trim_reference": "coi"})
    assert how == "codon" + build.BARCODE_CUT
    assert 640 <= len(cut[0][1]) <= 670
    truth = dict(build.align_genus(whole + barcodes, CFG)[0])
    raw = dict(whole)
    for name, seq in cut:
        piece, expected = seq.replace("-", ""), truth[name].replace("-", "")
        start, start_truth = raw[name].find(piece), raw[name].find(expected)
        assert start >= 0 and start_truth >= 0
        assert abs(start - start_truth) <= 6 and abs(start + len(piece) - start_truth - len(expected)) <= 6


@needs_mafft
def test_a_genus_with_a_barcode_is_not_changed():
    """With a sequence of at most trim_max_length bases the cover of those decides, as before: the same
    alignment, byte for byte, and the same note of how it was made."""
    items = _records("Polistes", 1001, 2000, 3) + _records("Polistes", 640, 670, 1)
    assert build.align_genus(items, {**CFG, "trim_reference": "coi"}) == build.align_genus(items, CFG)


REF = "A" * 658


def _placed(*spans, length=1200):
    """What MAFFT would give for references placed at these (start, end) columns of an alignment."""
    return {f"tg_reference_{i}": "-" * a + "A" * (b - a) + "-" * (length - b) for i, (a, b) in enumerate(spans)}


def test_no_cut_where_mafft_fails(monkeypatch):
    items = [("a", "ACG" * 400), ("b", "ACG" * 400)]

    def fails(*args, **kwargs):
        raise RuntimeError("mafft not found on PATH")

    monkeypatch.setattr(alignment, "_mafft", fails)
    assert alignment.reference_span(items, [("r", REF)] * 4, 350) == (None, "MAFFT failed")
    assert alignment.trim_with_reference(items, 0.5, 700, [("r", REF)] * 4) == (items, "not cut: MAFFT failed")


def test_one_placed_reference_does_not_set_the_cut(monkeypatch):
    """Review of PR 230: a single placement, the others partial or missing, falls back and is flagged."""
    items = [("a", "ACG" * 400)]
    placed = _placed((100, 758))
    placed.update({"tg_reference_1": "-" * 1200, "tg_reference_2": "-" * 600 + "A" * 200 + "-" * 400})
    monkeypatch.setattr(alignment, "_mafft", lambda *a, **k: placed)
    span, reason = alignment.reference_span(items, [("r", REF)] * 4, 350)
    assert span is None and reason == "1 of 4 placed"
    trimmed, note = alignment.trim_with_reference(items, 0.5, 700, [("r", REF)] * 4)
    assert trimmed == items and note == "not cut: 1 of 4 placed"


def test_conflicting_placements_do_not_set_the_cut(monkeypatch):
    """Two references at one place and two 400 columns on: no three agree, so no cut."""
    items = [("a", "ACG" * 400)]
    monkeypatch.setattr(alignment, "_mafft", lambda *a, **k: _placed((50, 708), (52, 710), (450, 1108),
                                                                     (452, 1110), length=1200))
    assert alignment.reference_span(items, [("r", REF)] * 4, 350) == (None, "0 of 4 agree")  # the median falls between the two groups


def test_three_agreeing_references_set_the_cut_and_an_outlier_is_left_out(monkeypatch):
    items = [("a", "ACG" * 400)]
    monkeypatch.setattr(alignment, "_mafft", lambda *a, **k: _placed((100, 758), (104, 760), (101, 757),
                                                                     (500, 1160)))
    span, reason = alignment.reference_span(items, [("r", REF)] * 4, 350)
    # medians of the three that agree: 101 and 758, widened to whole codons
    assert span == (99, 759) and reason == ""


def test_a_short_span_does_not_set_the_cut(monkeypatch):
    items = [("a", "ACG" * 400)]
    short = "A" * 300
    monkeypatch.setattr(alignment, "_mafft", lambda *a, **k: _placed((100, 400), (100, 400), (101, 400)))
    assert alignment.reference_span(items, [("r", short)] * 3, 350) == (None, "span of 303 columns")  # 99 to 402 in whole codons


@needs_mafft
def test_the_flag_reaches_how_the_genus_was_aligned(monkeypatch):
    whole = _records("Polistes", 1500, 2000, 3)
    monkeypatch.setattr(alignment, "reference_span", lambda *a, **k: (None, "2 of 4 agree"))
    kept, how = build.align_genus(whole, {**CFG, "trim_reference": "coi"})
    assert how == "codon" + build.BARCODE_NOT_CUT + " (2 of 4 agree)"
    assert kept == build.align_genus(whole, CFG)[0]
