"""Conversion and checks of case-study data, and criterion 2 (#185)."""

import shutil
import subprocess
from pathlib import Path

import pytest

from timegraft.case_study import check, convert, find_placements, main, positions, share
from timegraft.replicates import iter_rows, write_rows
from timegraft.sample_pd import WHERE, WHERE_COLUMNS

REPO = Path(__file__).resolve().parents[1]
OPEN = "ATGGCACTA" * 12                    # no TAA or TAG in its first frame
OTHER = "GTGGCTCTTGGA" * 9
SAMPLES = [(f"s{i}", "stream", p, r)
           for i, (p, r) in enumerate((p, r) for p in (-500, 0, 100, 900) for r in range(1, 5))]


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
    ("asvs.fasta", ">a2", ">A1", "error", "upper and lower case, which is one name to the tree: A1/a1"),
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
              "ATATGAGGTGGAGATGAGCCCGTAACGTGCTTGCAACTGAGGTACATGCGGTTAGTACGA")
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
        "3 positions", "12 samples", "no position at two distances downstream (above 0)"}
    path.write_text(text)
    path.write_text(text.replace("\tCOI\tmlCOIintF/jgHCO2198", "\tITS\tITS3ngs/ITS4ngs"))
    assert findings(case, "error", design="edentity") == ["design: 16 samples, the minimum is 20"]


def with_samples(case, samples):
    """The case with these (position, replicate, date), one library each."""
    names = [f"s{i}" for i in range(len(samples))]
    (case / "asv_table.tsv").write_text("sample\tasv_id\treads\n" + "".join(
        f"{s}\ta{1 + (i > 0)}\t{10 + i}\n" for i, s in enumerate(names)))
    lines = ["sample\tsite\tposition\treplicate\tdate\tmarker\tprimers\tbatch"]
    lines += [f"{s}\tstream\t{p}\t{r}\t{d}\tCOI\tx\tpcr{i % 3}" for i, (s, (p, r, d)) in enumerate(zip(names, samples))]
    (case / "samples.tsv").write_text("\n".join(lines) + "\n")


def test_replicates_are_counted_and_not_libraries(case):
    day, later = "2027-01-18", "2027-06-18"
    # 16 libraries, but of one sample at each position; the replicate is written in two ways
    with_samples(case, [(p, r, day) for p in (-500, 0, 100, 900) for r in ("1", "1", "01", "1.0")])
    errors = findings(case, "error")
    assert "design: 4 samples, the minimum is 15" in errors
    assert "design: positions with fewer than 3 replicates: -500 (1), 0 (1), 100 (1), 900 (1)" in errors
    assert any("which count once: s0=s1=s2=s3" in t for t in findings(case, "warning"))
    # one replicate on four dates is no four replicates, but they are samples
    with_samples(case, [(p, 1, f"2027-0{m}-01") for p in (-500, 0, 100, 900) for m in (1, 2, 3, 4)])
    assert [t for t in findings(case, "error")] == [
        "design: positions with fewer than 3 replicates: -500 (1), 0 (1), 100 (1), 900 (1)"]
    # numbers of replicates come back at every position and date
    with_samples(case, [(p, r, d) for p in (-500, 0, 100, 900) for r in (1, 2, 3) for d in (day, later)])
    assert findings(case, "error") == []


def test_one_position_written_in_two_ways(case):
    day = "2027-01-18"
    with_samples(case, [(p, r, day) for p in ("-500", "0", "100", "100.0") for r in range(1, 5)])
    assert {"design: 3 positions, the minimum is 4", "design: no position at two distances downstream (above 0)",
            "design: 12 samples, the minimum is 15"} == set(findings(case, "error"))
    for odd in ("nan", "inf", "farm"):
        with_samples(case, [(p, r, day) for p in ("-500", "0", "100", "900", odd) for r in range(1, 5)])
        assert findings(case, "error") == [
            "design: positions have to be distances from the farm in numbers, upstream negative"]


def test_the_marker_of_the_case(case):
    path = case / "samples.tsv"
    text = path.read_text()
    for marker, design, right in (("18S", "cbma", False), ("CO1", "cbma", True), ("COI", "edentity", False),
                                  ("ITS2", "edentity", True), ("ITS", "edentity", False), ("ITS", "cbma", False)):
        path.write_text(text.replace("\tCOI\t", f"\t{marker}\t"))
        assert any("the marker is" in t for t in findings(case, "error", design=design)) != right, marker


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
    ("id\ts1\ts2\nx\t3\t\n", [], "x, column s2: no number of reads"), ("id\ts1\nx\t0\n", [], "no reads in it"),
    ("id\ts1\nz\t3\n", [], "1 ASVs have no sequence: z"), ("id\ts1\nx\t3\nx\t4\n", [], "ASVs twice: x"),
    ("id\ts1\ts1\nx\t3\t4\n", [], "columns twice: s1"), ("id\ts1\nx\t3\n", ["taxon"], "no column taxon"),
    ("id\ts1\ts2\ts3\nx\t3\n", [], "row 2: 2 fields"),
])
def test_a_table_that_cannot_be_converted(tmp_path, text, drop, message):
    (tmp_path / "t.tsv").write_text(text)
    (tmp_path / "f.fasta").write_text(f">x\n{OPEN}\n")
    with pytest.raises(ValueError, match=message.replace("(", r"\(")):
        convert(tmp_path / "t.tsv", "wide", drop, None, tmp_path / "f.fasta")


def test_an_empty_cell_is_zero_only_if_said(tmp_path):
    (tmp_path / "t.tsv").write_text("id\ts1\ts2\nx\t3\t\n")
    (tmp_path / "f.fasta").write_text(f">x\n{OPEN}\n")
    command = ["convert", str(tmp_path / "t.tsv"), "--fasta", str(tmp_path / "f.fasta"),
               "--out", str(tmp_path / "case")]
    assert main(command) == 2 and not (tmp_path / "case").exists()
    assert main([*command, "--blank-is-zero"]) == 0
    assert (tmp_path / "case/asv_table.tsv").read_text() == "sample\tasv_id\treads\ns1\tx\t3\n"


@pytest.mark.parametrize("kind, reads, again, message", [
    ("relative reads", "3", "", "raw reads are"), ("normalized reads", "3", "", "raw reads are"),
    ("individuals", "3", "", "raw reads are"), ("DNA sequence reads", "", "", "no number of reads"),
    ("DNA sequence reads", "3", f"s1\t{OPEN}\t4\tDNA sequence reads\n", "the same sequence again for s1")])
def test_darwin_core_that_is_refused(tmp_path, kind, reads, again, message):
    (tmp_path / "o.txt").write_text("eventID\tDNA_sequence\torganismQuantity\torganismQuantityType\n"
                                    f"s1\t{OPEN}\t{reads}\t{kind}\n{again}")
    with pytest.raises(ValueError, match=message):
        convert(tmp_path / "o.txt", "dwc", [], None, None)


def test_names_that_differ_in_case_only(tmp_path):
    (tmp_path / "t.tsv").write_text("id\ts1\nx\t3\nX\t4\n")
    (tmp_path / "f.fasta").write_text(f">x\n{OPEN}\n>X\n{OTHER}\n")
    with pytest.raises(ValueError, match="upper and lower case: X/x"):
        convert(tmp_path / "t.tsv", "wide", [], None, tmp_path / "f.fasta")


def test_convert_does_not_overwrite(tmp_path):
    (tmp_path / "t.tsv").write_text("id\ts1\nx\t3\n")
    (tmp_path / "f.fasta").write_text(f">x\n{OPEN}\n")
    command = ["convert", str(tmp_path / "t.tsv"), "--fasta", str(tmp_path / "f.fasta"),
               "--out", str(tmp_path / "case")]
    assert main(command) == 0 and main(command) == 2


def placements(path, *found):
    write_rows(path, [{"asv_id": a, "status": s, "genus": g} for a, s, g in found], ("asv_id", "status", "genus"))


def reads(folder, *found):
    write_rows(folder / "asv_table.tsv", [{"sample": s, "asv_id": a, "reads": n} for s, a, n in found],
               ("sample", "asv_id", "reads"))


def test_the_share_of_criterion_2(tmp_path):
    """m1 and m2 are of one genus and meet in s1 only; m3 is alone in its genus; p is placed; u is in no tree."""
    placements(tmp_path / "placements.tsv", ("m1", "matched", "Aus"), ("m2", "matched_ambiguous", "Aus"),
               ("m3", "matched", "Bus"), ("p", "placed", "Aus"), ("u", "unplaced", ""))
    reads(tmp_path, ("s1", "m1", 10), ("s1", "m2", 20), ("s1", "u", 10), ("s2", "m1", 30), ("s2", "m3", 5),
          ("s2", "p", 25))
    got = {r["part"]: (r["asvs"], r["asv_share"], r["read_share"])
           for r in share(tmp_path, tmp_path / "placements.tsv")}
    assert got == {"congeners": (2, 0.4, 0.3), "placed": (1, 0.2, 0.25), "either": (3, 0.6, 0.55),
                   "matched, several genera": (0, 0, 0), "matched, no genus": (0, 0, 0),
                   "not in the tree": (1, 0.2, 0.1)}


def test_an_uncertain_genus_makes_no_congeners(tmp_path):
    placements(tmp_path / "placements.tsv", ("x1", "matched_ambiguous", "Aus;Bus"),
               ("x2", "matched_ambiguous", "Aus;Bus"),
               ("m1", "matched", "Aus"), ("n1", "matched", ""), ("n2", "matched", ""))
    reads(tmp_path, *(("s1", a, 10) for a in ("x1", "x2", "m1", "n1", "n2")))
    got = {r["part"]: r["asvs"] for r in share(tmp_path, tmp_path / "placements.tsv")}
    assert got == {"congeners": 0, "placed": 0, "either": 0, "matched, several genera": 2, "matched, no genus": 2,
                   "not in the tree": 0}


def test_a_table_that_cannot_be_shared(tmp_path):
    placements(tmp_path / "placements.tsv", ("m1", "matched", "Aus"), ("m2", "matched", "Aus"))
    for table, message in (((("s1", "m1", 3), ("s1", "m1", 4)), "m1 again for s1"), ((("s1", "m1", 0),), "no reads"),
                           ((("s1", "m1", ""),), "no number of reads"),
                           ((("s1", "m3", 1),), "lacks 1 of the ASVs: m3")):
        reads(tmp_path, *table)
        with pytest.raises(ValueError, match=message):
            share(tmp_path, tmp_path / "placements.tsv")
    reads(tmp_path, ("s1", "m1", 3))
    placements(tmp_path / "placements.tsv", ("m1", "matched", "Aus"), ("m1", "placed", "Aus"))
    with pytest.raises(ValueError, match="more than one row"):
        share(tmp_path, tmp_path / "placements.tsv")


def test_where_placements_are_and_where_the_share_goes(tmp_path):
    case, run = tmp_path / "case", tmp_path / "run"
    case.mkdir()
    reads(case, ("s1", "m1", 3))
    placements(run / "placement/placements.tsv", ("m1", "matched", "Aus"))         # a run that was given the ASVs
    placements(tmp_path / "mapped/placements.tsv", ("m1", "matched", "Aus"))       # sample_pd --asvs
    inner = run / "placement/placements.tsv"
    assert find_placements(run) == (inner, run) == find_placements(inner)
    assert find_placements(tmp_path / "mapped")[1] == tmp_path / "mapped"
    with pytest.raises(ValueError, match="no table of placements"):
        find_placements(case)
    for where in (run, run / "deeper"):
        assert main(["share", str(case), str(inner), "--out", str(where)]) == 2
    assert not list(run.rglob("share.tsv"))
    assert main(["share", str(case), str(run)]) == 0 and (case / "share.tsv").is_file()
    assert main(["share", str(case), str(tmp_path / "mapped")]) == 2              # what is there stays
    placements(run / "placements.tsv", ("m1", "matched", "Aus"))
    with pytest.raises(ValueError, match="two tables"):
        find_placements(run)


def sits(path, samples):
    """``where.tsv`` with, per sample, the shares of ASVs in grafted and in placed units; the reads are the reverse."""
    rows = []
    for sample, shares in samples.items():
        for i, kind in enumerate(WHERE):
            share_of = "" if shares is None else shares[i] if i < 2 else 0
            other = "" if shares is None else shares[1 - i] if i < 2 else 0
            rows.append({"sample": sample, "where": kind, "units": 1, "units_share": share_of, "abundance": 1,
                         "abundance_share": other})
    write_rows(path, rows, WHERE_COLUMNS)


def test_positions_are_compared_by_what_their_samples_consist_of(tmp_path, capsys):
    case, diversity = tmp_path / "case", tmp_path / "diversity"
    at = {"a": "100", "b": "100.0", "c": "-20", "d": "-20", "e": "0"}
    write_rows(case / "samples.tsv", [{"sample": s, "position": p} for s, p in at.items()], ("sample", "position"))
    sits(diversity / "where.tsv", {"a": (1, 0), "b": (0.5, 0.5), "c": (0.25, 0.75), "d": None, "e": (0, 1)})
    assert main(["positions", str(case), str(diversity), "--out", str(diversity)]) == 2
    assert main(["positions", str(case), str(diversity)]) == 0
    got = [r for r in iter_rows(case / "positions.tsv") if r["where"] == "grafted_unit"]
    assert [(r["share_of"], float(r["position"]), r["samples"], *(float(r[c]) for c in ("median", "lowest", "highest")))
            for r in got] == [("asvs", -20, "1", .25, .25, .25), ("asvs", 0, "1", 0, 0, 0),
                              ("asvs", 100, "2", .75, .5, 1),
                              ("reads", -20, "1", .75, .75, .75), ("reads", 0, "1", 1, 1, 1),
                              ("reads", 100, "2", .25, 0, .5)]
    assert "asvs\tplaced_unit\t-20: 75.0%, 0: 100.0%, 100" in capsys.readouterr().out
    assert main(["positions", str(case), str(diversity)]) == 2                    # what is there stays


@pytest.mark.parametrize("samples, message", [
    (("a", "b", "x"), "no position for x"), (("a",), "lacks samples of samples.tsv: b"), (("a", "b"), "not one row")])
def test_positions_that_cannot_be_compared(tmp_path, samples, message):
    write_rows(tmp_path / "samples.tsv", [{"sample": s, "position": "0"} for s in "ab"], ("sample", "position"))
    where = tmp_path / "where.tsv"
    sits(where, dict.fromkeys(samples, (1, 0)))
    if message == "not one row":
        where.write_text("".join(where.read_text().splitlines(keepends=True)[:-1]))
    with pytest.raises(ValueError, match=message):
        positions(tmp_path, where)


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
def test_the_dry_run(tmp_path):
    done = subprocess.run(["bash", "data/cbma/dry_run.sh", str(tmp_path / "dry")],
                          cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "5 ASVs in 15 samples" in done.stdout and "error\t" not in done.stdout
    assert {r["part"]: r["asvs"] for r in iter_rows(tmp_path / "dry/case/share.tsv")} == {
        "congeners": "0", "placed": "2", "either": "2", "matched, several genera": "0", "matched, no genus": "0",
        "not in the tree": "1"}
    assert (tmp_path / "dry/diversity/diversity.tsv").is_file()
    assert {(r["taxa"], r["tree"]) for r in iter_rows(tmp_path / "dry/diversity/modes.tsv")} == {
        (taxa, tree) for taxa in ("all", "grafted") for tree in ("full", "polytomy", "none")}
    assert {r["where"] for r in iter_rows(tmp_path / "dry/case/positions.tsv") if float(r["median"])} == {
        "grafted_unit", "placed_asv", "not_in_tree"}
