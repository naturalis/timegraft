"""BCDM data package conversion."""

from timegraft.bcdm import convert, main
from timegraft.seqio import read_tsv

HEADER = ["processid", "sampleid", "bin_uri", "phylum", "class", "order", "family", "subfamily",
          "genus", "species", "country/ocean", "marker_code", "nuc"]
ROWS = [
    ["P1", "s1", "BOLD:AAA0001", "Mollusca", "Bivalvia", "Mytilida", "Mytilidae", "None", "Mytilus",
     "Mytilus edulis", "Portugal", "COI-5P", "acgt-acgt"],
    ["P2", "s2", "BOLD:AAA0002", "Annelida", "Polychaeta", "Phyllodocida", "Nereididae", "None", "Hediste",
     "None", "Spain", "COI-5P", "ACGTACGT"],
    ["P3", "s3", "BOLD:AAA0003", "Arthropoda", "Insecta", "Diptera", "Culicidae", "None", "Aedes",
     "None", "Portugal", "COI-5P", "ACGTACGT"],
    ["P4", "s4", "", "Mollusca", "Bivalvia", "Mytilida", "Mytilidae", "None", "Mytilus",
     "None", "Portugal", "COI-5P", "ACGTACGT"],
    ["P5", "s5", "BOLD:AAA0005", "Mollusca", "Bivalvia", "Mytilida", "Mytilidae", "None", "Mytilus",
     "None", "France", "COI-5P", "ACGTACGT"],
    ["P6", "s6", "BOLD:AAA0006", "Mollusca", "Bivalvia", "Mytilida", "Mytilidae", "None", "Mytilus",
     "None", "Portugal", "28S", "ACGTACGT"],
]


def test_convert_filters_and_maps(tmp_path):
    source = tmp_path / "bold.tsv"
    source.write_text("\n".join("\t".join(r) for r in [HEADER] + ROWS) + "\n")
    target = tmp_path / "records.tsv"
    counts = convert(source, target, taxa={"phylum": {"Mollusca", "Annelida"}}, countries={"Portugal", "Spain"})
    rows = read_tsv(target)
    assert [r["record_id"] for r in rows] == ["P1", "P2"]
    assert rows[0]["sequence"] == "ACGT-ACGT"
    assert rows[1]["species"] == ""  # 'None' is cleaned
    assert counts == {"read": 6, "kept": 2, "other_marker": 1, "no_unit": 1, "no_sequence": 0,
                      "taxon": 1, "country": 1, "unit_cap": 0}


def test_command_line(tmp_path, capsys):
    source = tmp_path / "bold.tsv"
    source.write_text("\n".join("\t".join(r) for r in [HEADER] + ROWS) + "\n")
    main([str(source), str(tmp_path / "out.tsv"), "--taxon", "family=Mytilidae", "--country", "Portugal"])
    assert "kept=1" in capsys.readouterr().out


def test_parquet_gives_the_same_records(tmp_path):
    duckdb = __import__("pytest").importorskip("duckdb")
    source = tmp_path / "bold.tsv"
    source.write_text("\n".join("\t".join(r) for r in [HEADER] + ROWS) + "\n")
    parquet = tmp_path / "bold.parquet"
    duckdb.execute(
        f"COPY (SELECT * FROM read_csv('{source}', delim='\t', header=true, all_varchar=true)) TO '{parquet}' (FORMAT parquet)"
    )
    filters = dict(taxa={"phylum": {"Mollusca", "Annelida"}}, countries={"Portugal", "Spain"})
    convert(source, tmp_path / "from_tsv.tsv", **filters)
    counts = convert(parquet, tmp_path / "from_parquet.tsv", **filters)
    assert read_tsv(tmp_path / "from_parquet.tsv") == read_tsv(tmp_path / "from_tsv.tsv")
    assert counts == {"read": 6, "kept": 2, "filtered_out": 4}


def test_exclude_and_cap_per_unit(tmp_path):
    rows = ROWS + [["P7", "s7", "BOLD:AAA0001", *ROWS[0][3:]], ["P8", "s8", "BOLD:AAA0001", *ROWS[0][3:]]]
    source = tmp_path / "bold.tsv"
    source.write_text("\n".join("\t".join(r) for r in [HEADER] + rows) + "\n")
    names = tmp_path / "phyla.txt"
    names.write_text("Arthropoda\n")
    main([str(source), str(tmp_path / "a.tsv"), "--exclude", f"phylum=@{names}", "--max-per-unit", "2"])
    kept = read_tsv(tmp_path / "a.tsv")
    assert [r["record_id"] for r in kept] == ["P1", "P2", "P5", "P7"]  # P3 is an insect, P8 is a third record of AAA0001
    duckdb = __import__("pytest").importorskip("duckdb")
    parquet = tmp_path / "bold.parquet"
    duckdb.execute(
        f"COPY (SELECT * FROM read_csv('{source}', delim='\t', header=true, all_varchar=true)) TO '{parquet}' (FORMAT parquet)"
    )
    main([str(parquet), str(tmp_path / "b.tsv"), "--exclude", f"phylum=@{names}", "--max-per-unit", "2"])
    assert sorted(r["record_id"] for r in read_tsv(tmp_path / "b.tsv")) == ["P1", "P2", "P5", "P7"]


def test_the_cap_keeps_the_longest_unambiguous_records(tmp_path):
    """#210: with --max-per-unit, a BIN keeps its best records, not its first by process id: the longest by
    unambiguous bases up to 700, then the fewest ambiguous bases, then the fewest bases beyond 700, then the
    process id; both routes agree."""
    def row(pid, seq):
        return [pid, "s", "BOLD:AAA0001", *ROWS[0][3:12], seq]
    rows = [row("P1", "A" * 300), row("P2", "A" * 650 + "N"), row("P3", "A" * 650), row("P4", "A" * 1500),
            row("P5", "A" * 700), row("P6", "A" * 200)]
    source = tmp_path / "bold.tsv"
    source.write_text("\n".join("\t".join(r) for r in [HEADER] + rows) + "\n")
    counts = convert(source, tmp_path / "a.tsv", max_per_unit=3)
    # P4 (1,500) and P5 (700) tie at the cap of 700; then P3 beats P2 on ambiguity
    assert [r["record_id"] for r in read_tsv(tmp_path / "a.tsv")] == ["P3", "P4", "P5"]  # in file order
    assert counts["kept"] == 3 and counts["unit_cap"] == 3
    duckdb = __import__("pytest").importorskip("duckdb")
    parquet = tmp_path / "bold.parquet"
    duckdb.execute(
        f"COPY (SELECT * FROM read_csv('{source}', delim='\t', header=true, all_varchar=true)) TO '{parquet}' (FORMAT parquet)"
    )
    convert(parquet, tmp_path / "b.tsv", max_per_unit=3)
    assert sorted(r["record_id"] for r in read_tsv(tmp_path / "b.tsv")) == ["P3", "P4", "P5"]
    # of the two at the cap, P5 goes first: it has no bases beyond the barcode, P4 has 800
    for src, out in ((source, "c.tsv"), (parquet, "d.tsv")):
        convert(src, tmp_path / out, max_per_unit=1)
        assert [r["record_id"] for r in read_tsv(tmp_path / out)] == ["P5"]


def test_the_cap_does_not_let_noncompliant_records_displace_a_compliant_one(tmp_path):
    """#210 review: the cap ranks before the record filter, so records the filter would reject for length or
    ambiguity go after every record it would keep; both routes agree."""
    from timegraft.filters import check_coi

    def row(pid, seq):
        return [pid, "s", "BOLD:AAA0001", *ROWS[0][3:12], seq]
    good = "ATG" * 200 + "A"  # 601 bases, an open frame
    rows = [row("P1", "ACGTN" * 140), row("P2", "ACGTN" * 135), row("P3", "A" * 498 + "NN" + "A" * 200),
            row("P4", good), row("P5", "A" * 499)]
    source = tmp_path / "bold.tsv"
    source.write_text("\n".join("\t".join(r) for r in [HEADER] + rows) + "\n")
    # P1 and P2 are long but 20% ambiguous, P3 has 698 unambiguous bases and passes, P5 is too short
    assert [check_coi(r[-1], min_length=500) for r in rows] == ["too_ambiguous", "too_ambiguous", None, None,
                                                                "too_short"]
    convert(source, tmp_path / "a.tsv", max_per_unit=2)
    assert [r["record_id"] for r in read_tsv(tmp_path / "a.tsv")] == ["P3", "P4"]
    duckdb = __import__("pytest").importorskip("duckdb")
    parquet = tmp_path / "bold.parquet"
    duckdb.execute(
        f"COPY (SELECT * FROM read_csv('{source}', delim='\t', header=true, all_varchar=true)) TO '{parquet}' (FORMAT parquet)"
    )
    convert(parquet, tmp_path / "b.tsv", max_per_unit=2)
    assert sorted(r["record_id"] for r in read_tsv(tmp_path / "b.tsv")) == ["P3", "P4"]


def test_the_500_bases_are_unambiguous_bases():
    from timegraft.filters import check_coi
    seq = "ATG" * 166 + "AN"  # 500 bases, 499 of them A, C, G or T
    assert check_coi(seq, min_length=500) == "too_short"
    assert check_coi(seq[:-1] + "A", min_length=500) is None


def test_the_cap_audit_counts_bins_at_the_cap_that_kept_no_record(tmp_path):
    import importlib.util
    from pathlib import Path
    spec = importlib.util.spec_from_file_location("audit_cap", Path(__file__).parents[1] / "data" / "compute" / "audit_cap.py")
    audit_cap = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit_cap)
    records = [{"record_id": f"a{i}", "unit_id": "A"} for i in range(3)] + \
              [{"record_id": f"b{i}", "unit_id": "B"} for i in range(3)] + [{"record_id": "c", "unit_id": "C"}]
    kept = [{"record_id": "a0", "unit_id": "A"}]
    rejected = [{"record_id": "a1", "unit_id": "A", "reason": "stop_codon"}] + \
               [{"record_id": f"b{i}", "unit_id": "B", "reason": r} for i, r in
                enumerate(["stop_codon", "reverse_complement", "stop_codon"])] + \
               [{"record_id": "c", "unit_id": "C", "reason": "too_short"}]
    rows = audit_cap.audit(records, kept, rejected, cap=3)
    assert rows[0] == {"scope": "all", "cap": 3, "units": 3, "units_without_kept_record": 2,
                       "reasons": "reverse_complement+stop_codon:1;too_short:1"}
    assert rows[1]["units"] == 2 and rows[1]["units_without_kept_record"] == 1
