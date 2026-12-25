"""Conversion and checks of case-study data, and criterion 2 (#185)."""

import shutil
import subprocess
from pathlib import Path

import pytest

from timegraft.case_study import check, convert, main, share
from timegraft.replicates import iter_rows, write_rows

REPO = Path(__file__).resolve().parents[1]
OPEN = "ATGGCACTA" * 12                    # no TAA or TAG in its first frame
OTHER = "GTGGCTCTTGGA" * 9
SAMPLES = [(f"s{i}", "stream", p, r) for i, (p, r) in enumerate((p, r) for p in (-500, 0, 100, 900) for r in range(1, 5))]


@pytest.fixture
def case(tmp_path):
    (tmp_path / "asvs.fasta").write_text(f">a1 size=3\n{OPEN[:50]}\n{OPEN[50:]}\n>a2\n{OTHER}\n")
    lines = ["sample\tasv_id\treads"] + [f"{s}\ta1\t{10 + i}" for i, (s, *_) in enumerate(SAMPLES)] + ["s0\ta2\t4"]
    (tmp_path / "asv_table.tsv").write_text("\n".join(lines) + "\n")
    lines = ["sample\tsite\tposition\treplicate\tdate\tmarker\tprimers\tbatch"]
    lines += [f"{s}\t{site}\t{p}\t{r}\t2027-01-18\tCOI\tmlCOIintF/jgHCO2198\tpcr{r}" for s, site, p, r in SAMPLES]
    (tmp_path / "samples.tsv").write_text("\n".join(lines) + "\n")
    return tmp_path


def findings(folder, level, **kw):
    return [text for found, text in check(folder, kw.get("design", "cbma"), kw.get("genera")).rows if found == level]


def test_a_good_case_has_no_errors_or_warnings(case):
    assert findings(case, "error") == [] and findings(case, "warning") == []
    assert main(["check", str(case), "--design", "cbma"]) == 0


@pytest.mark.parametrize("name, old, new, level, message", [
    ("asvs.fasta", ">a2", ">a1 other", "error", "names twice"),
    ("asvs.fasta", OTHER, OTHER + "-", "error", "other characters"),
    ("asvs.fasta", OTHER, OPEN, "warning", "more than one name: a1=a2"),
    ("asvs.fasta", ">a2", ">a3", "error", "1 ASVs without a sequence: a2"),
    ("asv_table.tsv", "s0\ta2\t4\n", "", "warning", "no sample has: a2"),
    ("asv_table.tsv", "s0\ta2\t4", "s0\ta2\t0.4", "error", "row 18 ('0.4')"),
    ("asv_table.tsv", "s0\ta2\t4", "s0\ta2\t", "error", "row 18 ('')"),
    ("asv_table.tsv", "s0\ta2", "s0\ta1", "error", "more than one row: s0/a1"),
    ("asv_table.tsv", "s3\ta1\t13", "s3\ta1\t0", "error", "samples without reads: s3"),
    ("samples.tsv", "s3\t", "s33\t", "error", "not in samples.tsv: s3"),
    ("samples.tsv", "s3\t", "s33\t", "error", "not in asv_table.tsv: s33"),
    ("samples.tsv", "2027-01-18", "18/1/2027", "error", "dates not written"),
    ("samples.tsv", "s3\tstream", "s3\t", "error", "no site for s3"),
    ("samples.tsv", "\tCOI\t", "\t18S\t", "error", "more than one value for marker: 18S, COI"),
])
def test_what_is_wrong_is_found(case, name, old, new, level, message):
    path = case / name
    text = path.read_text().replace(OPEN[:50] + "\n" + OPEN[50:], OPEN)
    assert old in text
    path.write_text(text.replace(old, new, 1))
    assert any(message in text for text in findings(case, level)), check(case, "cbma", None).rows


def test_reads_that_are_no_counts_are_noticed(case):
    path = case / "asv_table.tsv"
    head, rows = "sample\tasv_id\treads\n", [s for s, *_ in SAMPLES]
    path.write_text(head + "".join(f"{s}\ta1\t1\n" for s in rows))
    assert any("presence and absence" in t for t in findings(case, "warning"))
    path.write_text(head + "".join(f"{s}\ta1\t{900 + i}\n{s}\ta2\t{100 - i}\n" for i, s in enumerate(rows)))
    assert any("rarefied" in t for t in findings(case, "warning"))


def test_sequences_on_the_other_strand_are_noticed(case):
    coding = ("TCCGCGTCTTCTATATATCCACGCCGCCAGCAGCTAAAAGGAGTGAAGGTTTACTTCGAG"
              "ATATGAGGTGGAGATGAGCCCGTAACGTGCTTGCAACTGAGGTACATGCGGTTAGTACGA")        # open in one frame, and in none when reversed
    turned = coding.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    (case / "asvs.fasta").write_text(f">a1\n{turned}\n>a2\n{OPEN}\n")
    assert any("other strand: a1" in t for t in findings(case, "warning")) and not findings(case, "error")
    (case / "asvs.fasta").write_text(f">a1\n{turned}\n>a2\n{turned[:-3]}\n")
    assert any("other strand: a1, a2" in t for t in findings(case, "error"))
    (case / "asvs.fasta").write_text(f">a1\n{'TAACTAGATAACGTTATCTAGTTA' * 5}\n>a2\n{OPEN}\n")
    assert any("on either strand" in t for t in findings(case, "warning"))


def test_the_design_is_held_against_the_minimum(case):
    path = case / "samples.tsv"
    text = path.read_text()
    path.write_text(text.replace("\t-500\t", "\t50\t"))
    assert findings(case, "error") == ["design: no position upstream of the farm (below 0)"]
    path.write_text(text.replace("\t900\t", "\t100\t"))
    assert {t.split(":")[1].split(",")[0].strip() for t in findings(case, "error")} == {
        "3 positions", "no position at two distances downstream (above 0)"}
    path.write_text(text)
    assert findings(case, "error", design="edentity") == ["design: 16 samples, the minimum is 20"]


def test_the_list_of_genera(case):
    path = case / "genera.txt"
    path.write_text("Aaptos\r\nAbra\r\nCheirocratus sp.\r\nAbra\r\n")
    assert any("Cheirocratus sp." in t for t in findings(case, "error", genera=path))
    assert any("genera twice: Abra" in t for t in findings(case, "warning", genera=path))


def test_the_three_forms_of_a_table_give_the_same(tmp_path):
    fasta = tmp_path / "seqs.fasta"
    fasta.write_text(f">x\n{OPEN}\n>y\n{OTHER}\n>unused\n{OPEN}AC\n")
    wide = tmp_path / "wide.tsv"
    wide.write_text("# Constructed from biom file\n#OTU ID\ts1\ts2\ttaxonomy\nx\t3.0\t0.0\tk__A\ny\t1.0\t2.0\tk__B\n")
    sequences, table = convert(wide, "wide", ["taxonomy"], None, fasta)
    assert sequences == [("x", OPEN), ("y", OTHER)]
    want = {("s1", OPEN, 3), ("s1", OTHER, 1), ("s2", OTHER, 2)}

    def said(sequences, table):
        of = dict(sequences)
        return {(r["sample"], of[r["asv_id"]], r["reads"]) for r in table}

    assert said(sequences, table) == want
    dada = tmp_path / "seqtab.csv"            # as write.csv(seqtab) writes it
    dada.write_text(f'"","{OPEN}","{OTHER}"\n"s1",3,1\n"s2",0,2\n')
    sequences, table = convert(dada, "dada2", [], None, None)
    assert [name for name, _ in sequences] == ["asv_1", "asv_2"] and said(sequences, table) == want
    dwc = tmp_path / "occurrence.txt"
    dwc.write_text("eventID\tDNA_sequence\torganismQuantity\torganismQuantityType\n"
                   f"s1\t{OPEN}\t3\tDNA sequence reads\ns1\t{OTHER}\t1\tDNA sequence reads\n"
                   f"s2\t{OTHER}\t2\tDNA sequence reads\n")
    assert said(*convert(dwc, "dwc", [], None, None)) == want
    column = tmp_path / "column.tsv"
    column.write_text(f"asv\tsequence\ts1\ts2\nx\t{OPEN}\t3\t0\ny\t{OTHER}\t1\t2\n")
    assert said(*convert(column, "wide", [], "sequence", None)) == want


@pytest.mark.parametrize("text, drop, message", [
    ("id\ts1\ttaxonomy\nx\t3\tk__A\n", [], "'k__A' is not a number of reads"),
    ("id\ts1\nx\t0.25\n", [], "not a whole number"), ("id\ts1\nx\t-1\n", [], "not a whole number"),
    ("id\ts1\nz\t3\n", [], "1 ASVs have no sequence: z"), ("id\ts1\nx\t3\nx\t4\n", [], "ASVs twice: x"),
    ("id\ts1\ts1\nx\t3\t4\n", [], "columns twice: s1"), ("id\ts1\nx\t3\n", ["taxon"], "no column taxon"),
    ("id\ts1\ts2\ts3\nx\t3\n", [], "row 2: 2 fields"),
])
def test_a_table_that_cannot_be_converted(tmp_path, text, drop, message):
    (tmp_path / "t.tsv").write_text(text)
    (tmp_path / "f.fasta").write_text(f">x\n{OPEN}\n")
    with pytest.raises(ValueError, match=message.replace("(", r"\(")):
        convert(tmp_path / "t.tsv", "wide", drop, None, tmp_path / "f.fasta")


def test_convert_does_not_overwrite(tmp_path):
    (tmp_path / "t.tsv").write_text("id\ts1\nx\t3\n")
    (tmp_path / "f.fasta").write_text(f">x\n{OPEN}\n")
    command = ["convert", str(tmp_path / "t.tsv"), "--fasta", str(tmp_path / "f.fasta"), "--out", str(tmp_path / "case")]
    assert main(command) == 0 and main(command) == 2


def test_the_share_of_criterion_2(tmp_path):
    """m1 and m2 are of one genus and meet in s1 only; m3 is alone in its genus; p is placed; u is in no tree."""
    write_rows(tmp_path / "run/placement/placements.tsv",
               [{"asv_id": a, "status": s, "genus": g} for a, s, g in (
                   ("m1", "matched", "Aus"), ("m2", "matched_ambiguous", "Aus"), ("m3", "matched", "Bus"),
                   ("p", "placed", "Aus"), ("u", "unplaced", ""))], ("asv_id", "status", "genus"))
    write_rows(tmp_path / "asv_table.tsv",
               [{"sample": s, "asv_id": a, "reads": n} for s, a, n in (
                   ("s1", "m1", 10), ("s1", "m2", 20), ("s1", "u", 10), ("s2", "m1", 30), ("s2", "m3", 5), ("s2", "p", 25))],
               ("sample", "asv_id", "reads"))
    got = {r["part"]: (r["asvs"], r["asv_share"], r["read_share"]) for r in share(tmp_path, tmp_path / "run")}
    assert got == {"congeners": (2, 0.4, 0.3), "placed": (1, 0.2, 0.25), "either": (3, 0.6, 0.55),
                   "not in the tree": (1, 0.2, 0.1)}


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
def test_the_dry_run(tmp_path):
    done = subprocess.run(["bash", "data/cbma/dry_run.sh", str(tmp_path / "dry")], cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "5 ASVs in 15 samples" in done.stdout and "error\t" not in done.stdout
    assert {r["part"]: r["asvs"] for r in iter_rows(tmp_path / "dry/share.tsv")} == {
        "congeners": "0", "placed": "2", "either": "2", "not in the tree": "1"}
    assert (tmp_path / "dry/run/replicates/diversity/intervals.tsv").is_file()
