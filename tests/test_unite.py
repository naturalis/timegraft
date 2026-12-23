"""Reading UNITE releases and preprocessing ITS records (#113)."""

import csv
import gzip
import os
import shlex
import shutil
import zipfile

import numpy as np
import pytest

from timegraft import its, unite

HEADERS = [
    "Boletus_edulis|MT345678|SH1234567.10FU|refs|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Boletales;"
    "f__Boletaceae;g__Boletus;s__Boletus_edulis",
    "Boletus_sp|MT345679|SH1234567.10FU|reps|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Boletales;"
    "f__Boletaceae;g__Boletus;s__Boletus_sp",
    "Russula_ochroleuca|UDB0001|SH7654321.10FU|refs|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Russulales;"
    "f__Russulaceae;g__Russula;s__Russula_ochroleuca",
    "Fungi_sp|KX000001|SH1111111.10FU|reps|k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Hypocreales;"
    "f__Hypocreales_fam_Incertae_sedis;g__Hypocreales_gen_Incertae_sedis;s__Hypocreales_sp",
    "Boletus_edulis|MT345680|SH1234567.10FU|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Boletales;"
    "f__Boletaceae;g__Boletus;s__Boletus_edulis",
]


def _write(path, headers=HEADERS):
    with open(path, "w") as fh:
        for i, h in enumerate(headers):
            fh.write(f">{h}\nacgu{'ACGT' * (10 + i)}\n")


def _read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_headers_give_unit_record_and_ranks():
    rec = unite.parse_header(HEADERS[0])
    assert rec["unit_id"] == "SH1234567.10FU" and rec["record_id"] == "MT345678"
    assert (rec["order"], rec["family"], rec["genus"], rec["species"]) == ("Boletales", "Boletaceae", "Boletus",
                                                                            "Boletus edulis")
    assert unite.parse_header(HEADERS[1])["species"] == ""  # Boletus_sp names no species
    open_ranks = unite.parse_header(HEADERS[3])
    assert open_ranks["genus"] == "" and open_ranks["family"] == "" and open_ranks["order"] == "Hypocreales"
    assert unite.parse_header(HEADERS[4])["record_id"] == "MT345680"  # releases without refs/reps
    with pytest.raises(ValueError, match="not a UNITE header"):
        unite.parse_header("BOLD:AAA0001|Alpha")


def test_convert_filters_by_taxa_and_caps_records_per_unit(tmp_path):
    src = tmp_path / "sh_general_release_dynamic_19.02.2025.fasta"
    _write(src)
    out = tmp_path / "records.tsv"
    counts = unite.convert(src, out, taxa={"order": {"Boletales"}}, max_per_unit=2)
    rows = _read(out)
    assert [r["record_id"] for r in rows] == ["MT345678", "MT345679"]
    assert counts == {"read": 5, "kept": 2, "filtered_out": 2, "over_max": 1, "no_genus": 0}
    assert rows[0]["sequence"].startswith("ACGTACGT")  # upper case, U read as T
    assert list(rows[0]) == list(unite.OUT_COLUMNS)
    with pytest.raises(ValueError, match="unknown ranks"):
        unite.convert(src, out, taxa={"subgenus": {"x"}})


def test_convert_reads_gzip_and_zip_and_records_the_release(tmp_path):
    src = tmp_path / "sh_general_release_dynamic_19.02.2025.fasta"
    _write(src)
    gz = tmp_path / "release.fasta.gz"
    gz.write_bytes(gzip.compress(src.read_bytes()))
    zp = tmp_path / "release.zip"
    with zipfile.ZipFile(zp, "w") as z:
        z.write(src, src.name)
    for path in (gz, zp):
        counts = unite.convert(path, tmp_path / "r.tsv")
        assert counts["kept"] == 5 and counts["no_genus"] == 1
    assert unite.release_of(src) == "19.02.2025" and unite.release_of(gz) == ""
    unite.write_source(tmp_path / "source.tsv", src, "", counts)
    source = {r["key"]: r["value"] for r in _read(tmp_path / "source.tsv")}
    assert source["release"] == "19.02.2025" and source["file"] == src.name and len(source["sha256"]) == 64
    assert source["kept"] == "5"


def _random(rng, n):
    return "".join(rng.choice(list("ACGT"), n))


@pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch not installed")
def test_chimeras_of_abundant_parents_are_rejected_denovo():
    rng = np.random.default_rng(4)
    a, b = _random(rng, 400), _random(rng, 400)
    chimera = a[:200] + b[200:]
    records = ([{"record_id": f"a{i}", "unit_id": "SH1", "genus": "G", "sequence": a} for i in range(6)]
               + [{"record_id": f"b{i}", "unit_id": "SH2", "genus": "G", "sequence": b} for i in range(6)]
               + [{"record_id": "c", "unit_id": "SH3", "genus": "G", "sequence": chimera}])
    kept, rejected = its.chimeras(records)
    assert [r["record_id"] for r in rejected] == ["c"] and rejected[0]["reason"] == "chimera"
    assert len(kept) == 12
    with pytest.raises(ValueError, match="needs a reference"):
        its.chimeras(records, method="reference")
    with pytest.raises(ValueError, match="denovo or reference"):
        its.chimeras(records, method="both")


def test_extraction_refuses_an_unknown_region():
    with pytest.raises(ValueError, match="region"):
        its.extract([{"record_id": "x", "sequence": "ACGT"}], region="LSU")


TOY = __import__("pathlib").Path(__file__).parent / "data" / "toy_its"


def _toy_records():
    return [{**unite.parse_header(h), "sequence": s} for h, s in unite._fasta(open(TOY / "unite.fasta"))]


@pytest.mark.skipif(shutil.which("ITSx") is None, reason="ITSx not installed")
def test_itsx_cuts_out_the_region_and_keeps_the_5_8s():
    records = _toy_records()
    kept, rejected, five_eight = its.extract(records, region="ITS2")
    assert len(kept) == len(records) and rejected == []
    assert all(100 < len(r["sequence"]) < len(o["sequence"]) for r, o in zip(kept, records))
    assert all(r["sequence"] in o["sequence"] for r, o in zip(kept, records))  # a piece, same strand
    assert [rid for rid, _ in five_eight] == [r["record_id"] for r in records]
    assert all(140 <= len(s) <= 170 for _, s in five_eight)  # the fungal 5.8S is about 155 to 160 bp
    # a sequence without ITS is rejected with the region as reason
    junk = {**records[0], "record_id": "junk", "sequence": "ACGT" * 150}
    kept, rejected, _ = its.extract([junk], region="ITS1")
    assert kept == [] and rejected[0]["reason"] == "no_ITS1"


@pytest.mark.skipif(shutil.which("ITSx") is None, reason="ITSx not installed")
def test_itsx_failure_is_not_taken_for_records_without_its(monkeypatch, tmp_path):
    fake = tmp_path / "ITSx"
    fake.write_text("#!/bin/sh\necho 'FATAL ERROR :: The specified profile database could not be found.'\nexit 0\n")
    fake.chmod(0o755)
    with pytest.raises(RuntimeError, match="ITSx failed"):
        its.extract(_toy_records()[:2], executable=str(fake))


@pytest.mark.skipif(shutil.which("ITSx") is None, reason="ITSx not installed")
def test_itsx_given_by_a_relative_path_still_runs(monkeypatch, tmp_path):
    (tmp_path / "tools").mkdir()
    # a wrapper, not a copy: the real ITSx finds its HMM profiles next to its own file, so a copy elsewhere
    # cannot run (srv-0002, Gate 1 metric 8); the relative path given to extract() is still what is tested
    wrapper = tmp_path / "tools" / "ITSx"
    wrapper.write_text(f'#!/bin/sh\nexec {shlex.quote(os.path.abspath(shutil.which("ITSx")))} "$@"\n')
    wrapper.chmod(0o755)
    monkeypatch.chdir(tmp_path)
    kept, rejected, _ = its.extract(_toy_records()[:2], executable="tools/ITSx")
    assert len(kept) == 2 and rejected == []
