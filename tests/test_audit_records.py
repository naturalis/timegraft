"""The step 0 audit of #210 (data/compute/audit_records.py), on small made-up data."""
import gzip
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "data/compute"))
spec = importlib.util.spec_from_file_location("audit_records", ROOT / "data/compute/audit_records.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)

from timegraft import geneticcode  # noqa: E402


def _coi():
    """A real COI barcode of the Iberian records, with an open frame under the invertebrate code."""
    with gzip.open(ROOT / "data/iberia/records.tsv.gz", "rt") as handle:
        next(handle)
        for line in handle:
            seq = line.rstrip("\n").split("\t")[-1].upper()
            if len(seq) >= 600 and set(seq) <= set("ACGT") and geneticcode.has_open_frame(seq, 5) \
                    and not geneticcode.has_open_frame(audit.revcomp(seq), 5):
                return seq
    raise AssertionError("no barcode found")


def test_lengths_and_floors():
    records = [{"record_id": "a", "unit_id": "B1", "sequence": "A" * 650},
               {"record_id": "b", "unit_id": "B1", "sequence": "A" * 250},
               {"record_id": "c", "unit_id": "B2", "sequence": "ACGT" * 60 + "N" * 400},  # 240 unambiguous
               {"record_id": "d", "unit_id": "B3", "sequence": "A" * 1500}]
    hist, floors, extra = audit.lengths("x", records)
    f = next(r for r in floors if r["floor"] == 500)
    assert f["records_below"] == 2 and f["units_without_record"] == 1 and f["units"] == 3
    assert extra["whole_gene"] == 1
    assert sum(r["records"] for r in hist) == 4


def test_reverse_complements_are_found_among_stop_codon_rejects():
    seq = _coi()
    records = [{"record_id": "fwd", "sequence": seq}, {"record_id": "rev", "sequence": audit.revcomp(seq)}]
    rejected = [{"record_id": "rev", "reason": "stop_codon", "genetic_code": "5"},
                {"record_id": "fwd", "reason": "too_short", "genetic_code": "5"}]
    out = audit.orientation("x", records, rejected)
    assert out["stop_codon"] == 1 and out["open_frame_reverse"] == 1 and out["examples"] == "rev"


def test_longest_caps_the_length_and_breaks_ties():
    rs = [{"record_id": "z", "sequence": "A" * 1500}, {"record_id": "b", "sequence": "A" * 700},
          {"record_id": "a", "sequence": "A" * 699 + "N"}, {"record_id": "c", "sequence": "A" * 400}]
    # the whole-gene record counts as 700; "b" and "z" tie on length and ambiguity, so the record id decides
    assert audit.longest(rs)["record_id"] == "b"


def test_representatives_compare_the_medoid_with_the_longest():
    filtered = [{"record_id": "r1", "unit_id": "B1", "genus": "G", "sequence": "A" * 300},
                {"record_id": "r2", "unit_id": "B1", "genus": "G", "sequence": "A" * 658},
                {"record_id": "r3", "unit_id": "B2", "genus": "G", "sequence": "A" * 658}]
    reps = [{"unit_id": "B1", "genus": "G", "record_id": "r1", "sequence": "A" * 300},
            {"unit_id": "B2", "genus": "G", "record_id": "r3", "sequence": "A" * 658}]
    summary, changes = audit.representatives("x", filtered, reps)
    assert summary["differ"] == 1 and summary["medoid_below_floor_longest_not"] == 1
    assert changes[0]["longest"] == "r2" and summary["gain_median"] == 358


def test_overlap_finds_fragments_at_opposite_ends():
    aligned = [("full", "ACGT" * 10), ("five", "ACGTACGTAC" + "-" * 30), ("three", "-" * 30 + "ACGTACGTAC")]
    o = audit.overlap(aligned)
    assert o["disjoint_pairs"] == 1 and o["disjoint"] == {"five", "three"} and o["min_pair"] == 0
    assert o["spans"]["three"] == (30, 39, 10) and o["median"]["full"] == 10


def test_the_cap_per_bin_on_a_package(tmp_path):
    duckdb = pytest.importorskip("duckdb")
    rows = [("P1", "B1", "G", "A" * 300), ("P2", "B1", "G", "A" * 300), ("P3", "B1", "G", "A" * 650),
            ("P4", "B2", "H", "A" * 650), ("P5", "B3", "H", "A" * 100)]
    con = duckdb.connect()
    con.execute("CREATE TABLE t (processid VARCHAR, bin_uri VARCHAR, genus VARCHAR, nuc VARCHAR, marker_code VARCHAR)")
    con.executemany("INSERT INTO t VALUES (?, ?, ?, ?, 'COI-5P')", rows)
    package = tmp_path / "p.parquet"
    con.execute(f"COPY t TO '{package}' (FORMAT parquet)")
    out = audit.cap(str(package), 2, {"G"})
    pkg = next(r for r in out if r["scope"] == "package" and r["floor"] == 500)
    assert pkg["units"] == 3 and pkg["units_with_record_at_floor"] == 2 and pkg["lost_by_record_id"] == 1
    gen = next(r for r in out if r["scope"] == "genera" and r["floor"] == 500)
    assert gen["units"] == 1 and gen["lost_by_record_id"] == 1
