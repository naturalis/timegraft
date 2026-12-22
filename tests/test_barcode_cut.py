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


def test_no_cut_where_the_reference_cannot_be_placed(monkeypatch):
    """MAFFT failing, or a span shorter than half trim_max_length, leaves the cover over all sequences."""
    items = [("a", "ACG" * 300), ("b", "ACG" * 300)]

    def fails(*args, **kwargs):
        raise RuntimeError("mafft not found on PATH")

    monkeypatch.setattr(alignment, "_mafft", fails)
    assert alignment.trim_with_reference(items, 0.5, 700, [("r", "ACG" * 200)]) == (items, False)
    monkeypatch.setattr(alignment, "_mafft", lambda *a, **k: {"tg_reference_0": "-" * 600 + "ACG" * 50 + "-" * 150})
    assert alignment.reference_span(items, [("r", "ACG" * 200)], 350) is None
    assert alignment.trim_with_reference(items, 0.5, 700, [("r", "ACG" * 200)]) == (items, False)


def test_the_span_is_the_median_of_the_references_in_whole_codons(monkeypatch):
    items = [("a", "ACG" * 400)]
    placed = {"tg_reference_0": "-" * 100 + "A" * 658 + "-" * 442, "tg_reference_1": "-" * 104 + "A" * 650 + "-" * 446,
              "tg_reference_2": "-" * 500 + "A" * 100 + "-" * 600}
    monkeypatch.setattr(alignment, "_mafft", lambda *a, **k: placed)
    start, end = alignment.reference_span(items, [("r", "")] * 3, 350)
    assert (start, end) == (102, 756)  # medians 104 and 754 (of three: the middle one), widened to codons
    assert start % 3 == 0 and end % 3 == 0
