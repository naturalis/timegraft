"""The quality report (#153) on a small hand-made run: one unit per outcome, two shards, two replicates."""

import csv
import gzip
import hashlib
import json
import random
import shutil

import dendropy
import pytest

from timegraft.build import TooFewRetained, _single_unit
from timegraft.quality import CLASS_COLUMNS, FLAGS, NODE_AGES, clades, judge, main, read_baseline, tip_labels

U = {k: f"BOLD:{k}" for k in ("A1", "A2", "A3", "B1", "B2", "C1", "S1", "N1", "N2", "M1", "R1")}


def table(path, columns, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows([columns, *body])


def tree(*units):
    return "(" + ",".join(f"'{U[u]}':1.0" for u in units) + ")"


@pytest.fixture
def run(tmp_path):
    """A1 to A3, B1, B2 in genus subtrees, C1 a single; S1 set aside and placed, N1 placed, N2 not; M1's genus is
    not in the backbone; R1's records are rejected. A2 has one rejected record and stays."""
    out = tmp_path / "run"
    genus = {"A1": "Alpha", "A2": "Alpha", "A3": "Alpha", "B1": "Beta", "B2": "Beta", "C1": "Gamma", "S1": "Beta",
             "M1": "Musa"}
    classes = {"Alpha": "Insecta", "Beta": "Insecta", "Gamma": "Arachnida", "Musa": "Liliopsida"}
    table(tmp_path / "records.tsv", ("record_id", "unit_id", "genus", "class"),
          [(f"{u}_1", U[u], genus.get(u, ""), classes.get(genus.get(u), "")) for u in U]
          + [("A2_2", U["A2"], "Alpha", "Arachnida"), ("A2_3", U["A2"], "Alpha", "Insecta"),
             ("R1_2", U["R1"], "Rho", ""), ("N1_2", U["N1"], "", "Insecta")])
    table(out / "genera/taxonomy.tsv", ("genus", "class"), classes.items())
    table(out / "provenance.tsv", ("genus", "crown_source", "crown_plausibility"),
          [("Alpha", "timetree", "plausible"), ("Beta", "midpoint_timetree_demoted", "implausible"), ("Gamma", "", "")])
    table(out / "backbone/genera.tsv", ("genus", "concordance_flag", "placement_action"),
          [("Alpha", "review", ""), ("Beta", "flag", "reanchored"), ("Gamma", "", "")])
    table(out / "backbone/node_ages.tsv", ("node", "n_genera", "age", "source", "timetree_node_check",
                                           "calibration_outlier"),
          [("n0", 3, "3.0000", "timetree_higher_taxa_fit", "match", ""),
           ("n1", 2, "2.0000", "timetree_fit", "wider", "")])
    table(out / "units/representatives.tsv", ("unit_id", "genus"), [(U[u], g) for u, g in genus.items()])
    table(out / "units/unassigned.tsv", ("unit_id", "reason"), [(U["N1"], "no_genus"), (U["N2"], "no_genus")])
    table(out / "units/rejected.tsv", ("record_id", "unit_id", "reason"),
          [("A2_2", U["A2"], "too_short"), ("R1_1", U["R1"], "too_short"), ("R1_2", U["R1"], "stop_codon")])
    table(out / "genera/missing_from_backbone.tsv", ("genus", "n_units"), [("Musa", 1)])
    table(out / "genera/singles.tsv", ("genus", "unit_id"), [("Gamma", U["C1"])])
    table(out / "units_placed.tsv", ("unit_id", "reason", "status"),
          [(U["S1"], "screen_isolated", "genus_stem"), (U["N1"], "no_genus", "placed"),
           (U["N2"], "no_genus", "unplaced")])
    subtree = {"Alpha": tree("A1", "A2", "A3") + "n1;", "Beta": tree("B1", "B2") + ";"}
    grafted = f"(({tree('A1', 'A2', 'A3')}n1:1,{tree('B1', 'B2')}:1)n2:1,'{U['C1']}':3);"
    (out / "grafted.tre").write_text(grafted)
    (out / "timegraft.tre").write_text(f"({grafted[:-1]}:1,'{U['S1']}':4,'{U['N1']}':4);")
    (out / "backbone/backbone.tre").write_text("((Alpha:2,Beta:2)n2:1,Gamma:3)n1;")
    table(out / "replicates/seeds.tsv", ("replicate", "seed"), [(1, 11), (2, 12)])
    (out / "replicates/backbone").mkdir()
    for r, age in (("001", 1.9), ("002", 2.1)):
        (out / f"replicates/backbone/{r}.tre").write_text(f"[&R] (Gamma:3,(Beta:{age},Alpha:{age}):{3 - age});")
    for i, g in enumerate(subtree):
        table(out / f"subtrees/shard_{i}.tsv", ("genus", "newick", "crown_age"), [(g, subtree[g], 1.0)])
        table(out / f"replicates/genus/shard_{i}.tsv.gz", ("replicate", "genus", "newick", "crown_age"),
              [(r, g, subtree[g], 1.0) for r in (1, 2)])
    return tmp_path


def report(run, *extra, size=("--replicates", "2")):
    code = main([str(run / "records.tsv"), str(run / "run"), "--out", str(run / "quality"), *size, *extra])
    if code == 2:
        return code, {}, {}
    with open(run / "quality/quality_report.tsv", newline="") as handle:
        checks = {r["check"]: r for r in csv.DictReader(handle, delimiter="\t")}
    with gzip.open(run / "quality/quality_units.tsv.gz", "rt", newline="") as handle:
        units = {r["unit_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return code, checks, units


def failed(checks):
    return {name for name, c in checks.items() if c["result"] == "fail"}


def edit(path, old, new):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        text = handle.read()
    assert old in text
    with opener(path, "wt") as handle:
        handle.write(text.replace(old, new, 1))


def test_every_outcome_is_accounted_for(run):
    code, checks, units = report(run)
    assert code == 0 and not failed(checks) and len(checks) == 12
    status = {u: units[U[u]]["status"] for u in U}
    assert status == {**dict.fromkeys(("A1", "A2", "A3", "B1", "B2", "C1"), "grafted"), "S1": "placed", "N1": "placed",
                      "N2": "not_placed", "M1": "not_in_backbone", "R1": "rejected"}
    assert units[U["S1"]]["reason"] == "genus_stem: screen_isolated"
    assert checks["every replicate holds the tips of every genus subtree"]["value"] == "4 of 4"
    text = (run / "quality/quality_report.md").read_text()
    assert "All 12 checks passed" in text and "| placed | 2 |" in text


def test_the_report_is_the_same_twice_and_leaves_the_run_alone(run):
    before = {p: p.read_bytes() for p in (run / "run").rglob("*") if p.is_file()}
    report(run)
    first = {p.name: p.read_bytes() for p in (run / "quality").iterdir()}
    report(run)
    assert first == {p.name: p.read_bytes() for p in (run / "quality").iterdir()}
    assert before == {p: p.read_bytes() for p in (run / "run").rglob("*") if p.is_file()}
    with pytest.raises(SystemExit):
        main([str(run / "records.tsv"), str(run / "run"), "--out", str(run / "run/quality"), "--replicates", "2"])


ACCOUNTED = "units accounted for"
REPLICATE = "every replicate holds the tips of every genus subtree"
BACKBONES = "every replicate backbone holds the genera of the point backbone"
PARTS = "grafted.tre holds the tips of its parts, each in one part"
ABSENT = "no genus of missing_from_backbone.tsv is in the backbone"
RECORDS = "the records are those of the manifest"
FILES = "the files of the tree set are those of its replicates and shards"
OWN = "the manifest is that of the run"
NUMBER = "the tree set has the replicates it should have"
REJECTIONS = "every rejection is of a record that was read, once"


@pytest.mark.parametrize("path, old, new, expected", [
    # a tip lost from one replicate, and one that appears in it
    ("replicates/genus/shard_0.tsv.gz", f"'{U['A2']}':1.0,", "", {REPLICATE}),
    ("replicates/genus/shard_1.tsv.gz", f"'{U['B2']}'", f"'{U['N1']}'", {REPLICATE}),
    # a genus lost from one replicate; a genus of one replicate twice, the other replicate without it
    ("replicates/genus/shard_1.tsv.gz", "2\tBeta", "2\tDelta", {REPLICATE}),
    ("replicates/genus/shard_1.tsv.gz", "2\tBeta", "1\tBeta", {REPLICATE}),
    ("replicates/backbone/002.tre", "Gamma:3,", "", {BACKBONES,
                                                    "every replicate backbone holds the clades of the point backbone"}),
    # a clade of the point backbone lost, and a replicate far younger than the point tree
    ("replicates/backbone/002.tre", "(Gamma:3,(Beta:2.1,", "(Beta:3,(Gamma:2.1,",
     {"every replicate backbone holds the clades of the point backbone"}),
    ("replicates/backbone/002.tre", "(Gamma:3,(Beta:2.1,Alpha:2.1):", "(Gamma:1.5,(Beta:0.6,Alpha:0.6):",
     {"point backbone ages at the centre of the replicates (Gate 1, 2c iii)"}),
    # a tip that ends before the others, which changes no clade and not the height of any node
    ("replicates/backbone/002.tre", "Alpha:2.1", "Alpha:0.1", {BACKBONES}),
    # a unit lost from the point trees (#213), or in the final tree without a placement
    ("timegraft.tre", f",'{U['S1']}':4", "", {ACCOUNTED}),
    ("timegraft.tre", f"'{U['A1']}':1.0,", "", {ACCOUNTED}),
    ("grafted.tre", f"'{U['A1']}':1.0,", "", {ACCOUNTED, PARTS}),
    ("timegraft.tre", ");", f",'{U['N2']}':4);", {ACCOUNTED}),
    # a rejected record without a reason, so not every record of the unit is explained
    ("units/rejected.tsv", "stop_codon", "", {ACCOUNTED}),
    ("genera/missing_from_backbone.tsv", "Musa", "Other", {ACCOUNTED}),
    ("units_placed.tsv", "no_genus\tunplaced", "\tunplaced", {ACCOUNTED}),
    ("timegraft.tre", ");", f",'{U['C1']}':4);", {"no unit twice in a tree or in units_placed.tsv"}),
    ("timegraft.tre", ");", ",'BOLD:X9':4);", {"no tip or placement without records"}),
    # a replicate number that the assembler, which compares text, would pass over
    ("replicates/genus/shard_0.tsv.gz", "1\tAlpha", "01\tAlpha", {REPLICATE}),
    ("replicates/seeds.tsv", "2\t12", "02\t12", {NUMBER}),
    ("replicates/seeds.tsv", "2\t12", "3\t12", {NUMBER}),
    ("replicates/seeds.tsv", "2\t12", "1\t12", {NUMBER}),
    # a rejection of a record that is not in the input leaves the real one unexplained; so does one for another unit
    ("units/rejected.tsv", "R1_2", "NOT_AN_INPUT_RECORD", {ACCOUNTED, REJECTIONS}),
    ("units/rejected.tsv", "A2_2", "A2_9", {REJECTIONS}),
    ("units/rejected.tsv", "R1_2", "R1_1", {ACCOUNTED, REJECTIONS}),
    ("units/rejected.tsv", f"R1_2\t{U['R1']}", f"R1_2\t{U['A1']}", {ACCOUNTED, REJECTIONS}),
    # rows that the assembler cannot read
    ("replicates/genus/shard_0.tsv.gz", ")n1;", "n1;", {REPLICATE}),
    ("replicates/genus/shard_0.tsv.gz", "('", "'", {REPLICATE}),
    ("replicates/genus/shard_1.tsv.gz", "\t1.0\n", "\tNA\n", {REPLICATE}),
    ("replicates/genus/shard_1.tsv.gz", "\t1.0\n", "\tnan\n", {REPLICATE}),
    ("replicates/genus/shard_1.tsv.gz", "\t1.0\n", "\t-1\n", {REPLICATE}),
    ("replicates/genus/shard_1.tsv.gz", "':1.0", "'", {REPLICATE}),
    ("replicates/backbone/001.tre", "(Gamma", "Gamma", {BACKBONES}),
    ("replicates/backbone/001.tre", "Gamma:3", "Gamma", {BACKBONES}),
    ("replicates/backbone/001.tre", "Gamma:3", "Gamma:-3", {BACKBONES}),
])
def test_a_planted_error_fails_its_check(run, path, old, new, expected):
    edit(run / "run" / path, old, new)
    code, checks, _ = report(run)
    assert code == 1 and failed(checks) == expected


@pytest.mark.parametrize("path", ["units_placed.tsv", "grafted.tre", "replicates/genus/shard_1.tsv.gz",
                                  "replicates/seeds.tsv", "genera/singles.tsv", "units/unassigned.tsv",
                                  "backbone/node_ages.tsv", "provenance.tsv"])
def test_missing_evidence_is_an_error_and_not_a_pass(run, path):
    (run / "run" / path).unlink()
    assert report(run)[0] == 2
    assert not (run / "quality").exists()


@pytest.mark.parametrize("path", ["grafted.tre", "timegraft.tre", "backbone/backbone.tre", "subtrees/shard_0.tsv"])
def test_a_malformed_tree_of_the_point_run_is_an_error(run, path):
    edit(run / "run" / path, ")", "")
    assert report(run)[0] == 2


def test_files_that_the_assembler_would_read_too(run):
    """It takes every shard_*.tsv.gz, the later row winning, and the first backbone file with the number."""
    extra = run / "run/replicates/genus/shard_99.tsv.gz"
    table(extra, ("replicate", "genus", "newick", "crown_age"), [(1, "Alpha", tree("A1", "A3") + ";", 1.0)])
    assert failed(report(run)[1]) == {FILES}
    extra.unlink()
    folder = run / "run/replicates/backbone"
    shutil.copy(folder / "001.tre", folder / "1.tre")
    assert failed(report(run)[1]) == {FILES}
    (folder / "1.tre").unlink()
    (folder / "002.tre").rename(folder / "2.tre")
    assert failed(report(run)[1]) == {FILES, BACKBONES}


def drop_replicate_2(run):
    folder = run / "run/replicates"
    edit(folder / "seeds.tsv", "2\t12\n", "")
    (folder / "backbone/002.tre").unlink()
    for path in (folder / "genus").iterdir():
        with gzip.open(path, "rt") as handle:
            lines = [line for line in handle if not line.startswith("2\t")]
        with gzip.open(path, "wt") as handle:
            handle.writelines(lines)


def test_a_replicate_lost_from_every_table_is_noticed_if_the_number_is_known(run):
    drop_replicate_2(run)
    code, checks, _ = report(run)
    assert code == 1 and failed(checks) == {NUMBER, FILES, BACKBONES, REPLICATE}
    assert "2 missing, 0 repeated, 0 rows invalid" in checks[REPLICATE]["detail"]
    assert checks[REPLICATE]["value"] == "2 of 4"
    # without the number it cannot be, and the report says so
    code, checks, _ = report(run, size=["--exploratory"])
    assert code == 0 and checks[NUMBER]["result"] == "not verified"
    text = (run / "quality/quality_report.md").read_text()
    assert "not a release validation" in text and "11 checks passed and 1 could not be verified" in text


def test_the_size_of_the_tree_set_has_to_be_given(run):
    with pytest.raises(SystemExit):
        report(run, size=[])


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_the_manifest_of_the_build_gives_the_number_the_seeds_and_the_records(run):
    seeds, path = run / "run/replicates/seeds.tsv", run / "manifest.json"

    def manifest(n=2, seeds_sha=sha256(seeds), records_sha=sha256(run / "records.tsv"), records=...):
        records = {"sha256": records_sha} if records is ... else records
        path.write_text(json.dumps({"inputs": {"records": records},
                                    "configuration": {"effective": {"replicates": {"n": n}},
                                                      "seeds": {"seeds_tsv_sha256": seeds_sha}}}))
        return report(run, size=["--manifest", str(path)])

    text = lambda: (run / "quality/quality_report.md").read_text()
    # a run without a manifest of its own: the one given fits, but that does not show that it is of this run
    code, checks, _ = manifest()
    assert code == 0 and checks[OWN]["result"] == "not verified" and "Not a release validation" in text()
    own = run / "run/manifest.json"
    own.write_text(path.read_text())
    code, checks, _ = manifest()
    assert code == 0 and checks[OWN]["result"] == "pass" and "ot a release validation" not in text()
    own.write_text(path.read_text().replace('"n": 2', '"n":  2'))
    assert manifest()[0] == 2                                # another manifest than that of the run
    own.unlink()
    code, checks, _ = manifest()
    assert code == 0 and checks[NUMBER]["result"] == "pass" and checks[NUMBER]["value"] == "2 of 2"
    assert checks[RECORDS]["result"] == "pass"
    assert NUMBER in failed(manifest(n=3)[1])
    table = {"sha256": sha256(run / "records.tsv")}
    # the manifest of build 1 has the records left out next to them
    checks = manifest(records={"records": table, "dropped_records": {"sha256": "d"}, "counts": {"retained": 1}})[1]
    assert checks[RECORDS]["result"] == "pass"
    assert failed(manifest(records={"records": {"sha256": "d"}, "dropped_records": table})[1]) == {RECORDS}
    for unknown in ({"records": None, "dropped_records": table}, {"dropped_records": table}, {}, "x", None):
        assert manifest(records=unknown)[0] == 2
    assert manifest(n=None)[0] == manifest(seeds_sha=None)[0] == manifest(records_sha=None)[0] == 2
    before = sha256(seeds), sha256(run / "records.tsv")
    edit(seeds, "12", "13")
    checks = manifest(2, *before)[1]
    assert failed(checks) == {NUMBER} and "not the one of the manifest" in checks[NUMBER]["detail"]
    edit(seeds, "13", "12")
    # a unit lost from the records that is in no tree: nothing else in the run shows it
    edit(run / "records.tsv", f"M1_1\t{U['M1']}\tMusa\tLiliopsida\n", "")
    assert failed(manifest(2, *before)[1]) == {RECORDS}
    assert report(run)[0] == 0


def test_a_unit_in_the_subtrees_of_two_genera(run):
    """The trees of the point run are right and every genus has the same tips in all replicates, which are assembled
    with A1 twice."""
    for path in ("subtrees/shard_1.tsv", "replicates/genus/shard_1.tsv.gz"):
        edit(run / "run" / path, tree("B1", "B2"), tree("B1", "B2", "A1"))
    edit(run / "run/replicates/genus/shard_1.tsv.gz", tree("B1", "B2") + ";", tree("B1", "B2", "A1") + ";")
    checks = report(run)[1]
    assert failed(checks) == {PARTS} and checks[PARTS]["detail"] == U["A1"]


def test_a_unit_in_a_subtree_and_a_single(run):
    edit(run / "run/genera/singles.tsv", U["C1"], U["A1"])
    checks = report(run)[1]
    assert failed(checks) == {PARTS} and checks[PARTS]["value"] == "2"    # C1 is lost and A1 is there twice


def test_a_genus_twice_among_the_singles_is_an_error(run):
    edit(run / "run/genera/singles.tsv", "Gamma", f"Gamma\t{U['C1']}\nGamma")
    assert report(run)[0] == 2


def test_a_genus_that_is_only_said_to_be_missing_from_the_backbone(run):
    """A1 is lost from every tree, and its genus called missing, which would explain it."""
    for path in ("grafted.tre", "timegraft.tre", "subtrees/shard_0.tsv"):
        edit(run / "run" / path, f"'{U['A1']}':1.0,", "")
    for _ in range(2):
        edit(run / "run/replicates/genus/shard_0.tsv.gz", f"'{U['A1']}':1.0,", "")
    edit(run / "run/genera/missing_from_backbone.tsv", "Musa", "Alpha\t1\nMusa")
    code, checks, units = report(run)
    assert code == 1 and failed(checks) == {ACCOUNTED, ABSENT}
    assert units[U["A1"]]["status"] == "unaccounted" and units[U["M1"]]["status"] == "not_in_backbone"
    # nor without a tree set, where the run was given its backbone
    shutil.rmtree(run / "run/replicates")
    (run / "run/backbone/backbone.tre").rename(run / "given.tre")
    assert report(run, size=["--point-only"])[0] == 2
    assert failed(report(run, "--backbone", str(run / "given.tre"), size=["--point-only"])[1]) == {ACCOUNTED, ABSENT}


def test_rows_are_counted_by_what_is_wrong_with_them(run):
    """A row lost, one twice and one malformed: each genus and replicate that is right counts once."""
    path = run / "run/replicates/genus/shard_1.tsv.gz"
    edit(path, "1\tBeta", "2\tBeta")
    edit(run / "run/replicates/genus/shard_0.tsv.gz", ")n1;", "n1;")
    row = report(run)[1][REPLICATE]
    assert row["value"] == "1 of 4"
    assert row["detail"].startswith("1 missing, 1 repeated, 1 rows invalid; replicate 1, Alpha")


def test_a_truncated_file_is_an_error(run):
    path = run / "run/replicates/genus/shard_0.tsv.gz"
    path.write_bytes(path.read_bytes()[:-12])
    assert report(run)[0] == 2


def test_a_run_without_a_tree_set_needs_the_flag(run):
    assert report(run, size=["--point-only"])[0] == 2     # it has one
    shutil.rmtree(run / "run/replicates")
    assert report(run)[0] == 2
    code, checks, _ = report(run, size=["--point-only"])
    assert code == 0 and len(checks) == 5
    assert "no replicate was checked" in (run / "quality/quality_report.md").read_text()


def test_the_genus_report_of_the_build_is_read(run):
    path = run / "genera.tsv"
    table(path, ("genus", "built", "reason"), [("Alpha", "yes", "subtree"), ("Musa", "no", "not_in_backbone")])
    code, checks, _ = report(run, "--genera-report", str(path))
    assert code == 0 and checks["genera accounted for"]["value"] == "2 of 2"
    edit(path, "not_in_backbone", "unaccounted")
    code, checks, _ = report(run, "--genera-report", str(path))
    assert code == 1 and failed(checks) == {"genera accounted for"}


@pytest.mark.parametrize("text", ["'BOLD:A1';", "A;", "(A:1,'B b':2)n1:3;",
                                  "[&R] ((A,B)0.9:1,('it''s':1,C_d:1e-05):2);",
                                  "( 'a(b' : 1 ,\n(c:.5,'d[x];,':1.)'n)1':+2E3 ) root ;", "((((A:1,B:1):1):1,C:3));"])
def test_tip_labels_agree_with_dendropy(text):
    parsed = dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True)
    assert tip_labels(text) == [leaf.taxon.label for leaf in parsed.leaf_node_iter()]


def test_a_genus_the_screen_left_with_one_unit(run):
    """Such a genus is a one-tip subtree in the shard table and in the replicates, not a row of singles.tsv (#210)."""
    for path in ("subtrees/shard_1.tsv", "replicates/genus/shard_1.tsv.gz"):
        edit(run / "run" / path, tree("B1", "B2"), f"'{U['B1']}'")
    edit(run / "run/replicates/genus/shard_1.tsv.gz", tree("B1", "B2"), f"'{U['B1']}'")
    for path in ("grafted.tre", "timegraft.tre"):
        edit(run / "run" / path, tree("B1", "B2"), f"'{U['B1']}'")
    edit(run / "run/timegraft.tre", ");", f",'{U['B2']}':4);")
    edit(run / "run/units_placed.tsv", "no_genus", f"no_genus\tplaced\n{U['B2']}\tscreen_no_overlap")
    code, checks, units = report(run)
    assert code == 0, failed(checks)
    assert units[U["B1"]]["status"] == "grafted" and units[U["B2"]]["status"] == "placed"


def class_rows(run):
    with open(run / "quality/quality_classes.tsv", newline="") as handle:
        return {r["class"]: r for r in csv.DictReader(handle, delimiter="\t")}


def test_the_counts_per_class(run):
    report(run)
    got = class_rows(run)
    assert list(got) == ["Arachnida", "Insecta", "Liliopsida", "(no class)", "(above class)", "(all)"]
    insects = got["Insecta"]
    # A2 is an insect by two records to one; N1 has a class and no genus; S1 is set aside
    assert (insects["units"], insects["units_with_genus"], insects["genera"]) == ("7", "6", "2")
    assert [insects[f] for f in FLAGS] == ["1", "1", "1", "1"]
    assert float(insects["units_set_aside_rate"]) == pytest.approx(1000 / 7, abs=1e-5)
    assert float(insects["units_set_aside_rate_with_genus"]) == pytest.approx(1000 / 6, abs=1e-5)
    assert (insects["nodes"], insects["nodes_timetree"], insects["crowns_timetree"], insects["crowns_midpoint"]) == (
        "1", "1", "1", "1")
    assert got["(above class)"]["nodes_higher_taxa"] == "1" and got["(above class)"]["units_set_aside_rate"] == ""
    assert (got["(all)"]["units"], got["(all)"]["nodes"], got["(all)"]["timetree_flagged"]) == ("11", "2", "1")
    assert insects["flagged"] == "not judged: small"


def test_node_ages_of_another_backbone_are_refused(run):
    edit(run / "run/backbone/node_ages.tsv", "2.0000", "2.5000")
    assert report(run)[0] == 2


def test_a_genus_the_screen_left_with_one_unit_has_no_crown(run):
    """As the shard builder writes it for such a genus."""
    row = _single_unit("Gamma", TooFewRetained(U["C1"], {}, {}), 3.0, [])[1]
    assert row["crown_source"]
    edit(run / "run/provenance.tsv", "Gamma\t\t", f"Gamma\t{row['crown_source']}\t")
    report(run)
    got = class_rows(run)["Arachnida"]
    assert (got["genera"], got["crowns"], got["crowns_other"]) == ("1", "0", "0")


@pytest.mark.parametrize("source,kind", [
    ("timetree_fit", "timetree"), ("timetree_fit_outlier", "timetree"), ("timetree_attached", "timetree"),
    ("timetree_higher_taxa_fit", "higher_taxa"), ("timetree_tree", "reference_tree"),
    ("timetree_tree_fit", "reference_tree"), ("timetree_tree_fit_outlier", "reference_tree"),
    ("configured", "configured"), ("interpolated_reference_unmatched", "interpolated")])
def test_where_a_node_age_comes_from(run, source, kind):
    edit(run / "run/backbone/node_ages.tsv", "\ttimetree_fit\t", f"\t{source}\t")
    assert report(run)[0] == 0
    got = class_rows(run)["Insecta"]
    assert [k for k in NODE_AGES if got[f"nodes_{k}"] == "1"] == [kind]


def test_units_with_conflicting_genera_are_counted_apart(run):
    edit(run / "run/units_placed.tsv", f"{U['N1']}\tno_genus", f"{U['N1']}\tgenus_conflict")
    report(run)
    got = class_rows(run)["Insecta"]
    assert (got["units_genus_conflict"], got["units_set_aside"]) == ("1", "1")


def class_row(name, n, *counts, named=0):
    return dict.fromkeys(CLASS_COLUMNS, "") | {"class": name, "units": n, "units_with_genus": named} | dict(
        zip(FLAGS, counts))


def test_the_flag_rule_of_g24():
    # most units of Known have no genus: it is judged all the same, for all its units
    classes = [class_row("Known", 1000, 1, 20, 0, 5, named=300), class_row("Edge", 5000, 5, 50, 0, 0, named=1000),
               class_row("New", 2000, 5, 82, 0, 0), class_row("Small", 999, 500, 500, 0, 0, named=999),
               class_row("(no class)", 5000, 4500, 4500, 4500, 4500)]
    baseline = {name: class_row(name, 1000, 1, 10, 0, 2, named=1000) for name in ("Known", "Edge")}
    judge(classes, baseline)
    # exactly twice is not more than twice; New is judged by the medians 1, 20, 0 and 0 of the three large classes
    assert {r["class"]: r["flagged"] for r in classes} == {
        "Known": "timetree_flagged", "Edge": "no", "New": "genera_flagged;units_set_aside",
        "Small": "not judged: small", "(no class)": ""}
    assert classes[0]["baseline_rate"] == "reference run" and classes[2]["baseline_rate"] == "median of classes"
    # what the rates over units with a genus would flag is given next to it, and decides nothing
    assert [r["flagged_with_genus"] for r in classes[:4]] == [
        "not judged: small", "genera_flagged;units_set_aside", "not judged: small", "not judged: small"]
    judge(classes, None)
    assert classes[0]["flagged"] == "not judged: no baseline"


def test_a_saved_baseline_is_not_rounded(run):
    """1 in 3,000 is saved as a rate of 0.333333 per 1,000 units, of which 1 in 1,500 is more than twice."""
    report(run)
    lines = (run / "quality/quality_classes.tsv").read_text().splitlines()
    row = dict.fromkeys(CLASS_COLUMNS, "0") | {"class": "Insecta", "units": "3000", "genera_flagged": "1",
                                               "genera_flagged_rate": "0.333333"}
    path = run / "baseline.tsv"
    path.write_text("\n".join([lines[0], "\t".join(row[k] for k in CLASS_COLUMNS)]) + "\n")
    classes = [class_row("Insecta", 1500, 1, 0, 0, 0)]
    judge(classes, read_baseline(path))
    assert classes[0]["flagged"] == "no"
    classes[0]["units"] = 1499
    judge(classes, read_baseline(path))
    assert classes[0]["flagged"] == "genera_flagged"


def test_the_classes_table_of_one_run_is_the_baseline_of_the_next(run):
    report(run)
    path = run / "baseline.tsv"
    shutil.copy(run / "quality/quality_classes.tsv", path)
    assert report(run, "--baseline", str(path))[0] == 0
    assert "No reference run" not in (run / "quality/quality_report.md").read_text()
    good = path.read_text()
    insects = next(line for line in good.splitlines(True) if line.startswith("Insecta"))
    for bad in ("nan", "-1", "1.5", ""):
        cells = insects.split("\t")
        cells[CLASS_COLUMNS.index("genera_flagged")] = bad
        path.write_text(good.replace(insects, "\t".join(cells)))
        assert report(run, "--baseline", str(path))[0] == 2, bad
    path.write_text(good + insects)
    assert report(run, "--baseline", str(path))[0] == 2


def test_a_point_backbone_with_unequal_tips_is_an_error(run):
    edit(run / "run/backbone/backbone.tre", "Alpha:2", "Alpha:1")
    assert report(run)[0] == 2


def test_a_clade_of_age_zero_is_compared_too(run):
    """It has no ratio of ages, but it is a clade, and a replicate without it has another tree."""
    def backbones(replicate_2):
        (run / "run/backbone/backbone.tre").write_text("((Alpha:0,Beta:0)n2:3,Gamma:3)n1;")
        (run / "run/replicates/backbone/001.tre").write_text("((Alpha:0,Beta:0):3,Gamma:3);")
        (run / "run/replicates/backbone/002.tre").write_text(replicate_2)
        return failed(report(run)[1])

    edit(run / "run/backbone/node_ages.tsv", "2.0000", "0.0000")
    assert not backbones("((Alpha:0.1,Beta:0.1):2.9,Gamma:3);")
    assert backbones("((Alpha:0,Gamma:0):3,Beta:3);") == {
        "every replicate backbone holds the clades of the point backbone"}


def test_clades_agree_with_dendropy():
    text = "[&R] (('A b':1.5,(B:1,C_c:1)0.9:0.5)n1:1,(D:2,E:2):0.5,F:2.5);"
    found = clades(text, {"A b": "x", "B": "x", "C_c": "x", "D": "x", "E": "y", "F": "x"})
    tree = dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True)
    nodes = [n for n in tree.preorder_node_iter() if not n.is_leaf()]
    assert [size for _, size, _, _ in found] == [len(n.leaf_nodes()) for n in nodes]
    assert [age for _, _, age, _ in found] == pytest.approx([2.5 - n.distance_from_root() for n in nodes])
    assert [group for *_, group in found] == ["(above class)", "x", "x", "(above class)"]
    turned = "(F:3,(E:1,D:1):2,((C_c:1,B:1):1,'A b':2):1);"   # another order and other lengths, the same clades
    assert {key for key, *_ in clades(turned)} == {key for key, *_ in found}
    clades("((A:1,B:1):1,C:2.0001);")          # as far apart as rounding may put them
    for bad in ("((A:1,B:1),C:2);", "((A:1,B:1):1,C:1);", "((A:1,B:1):1,C:3);", "((A:-1,B:-1):3,C:2);"):
        with pytest.raises(ValueError):        # an inner branch without a length, unequal tips, a negative branch
            clades(bad)


@pytest.mark.parametrize("text", ["", ";", "A", "()", "();", "(A,B)", "(A,B;", "A,B);", "(A,B));", "((A,B);",
                                  "(A,,B);", "(A,);", "(,A);", "(A,B);C;", "(A,B),C;", "(A B);", "(A:,B:1);",
                                  "(A:x,B:1);", "(A:1:2,B:1);",
                                  "('A,B);", "(A,B)n m;", "(A,B)(C,D);", "[c (A,B);", "(A;B);", "(A:nan,B:1);",
                                  "A(B,C);"])
def test_what_is_not_a_tree(text):
    with pytest.raises(ValueError):
        tip_labels(text)


def test_edges_without_a_length():
    for text in ("A;", "(A:1,B:1);", "((A:1,B:1)x:1,C:2)root;", "((A:1,B:1):1,(C:1,D:1):1):5;", "((A:1,B:1):1);"):
        assert tip_labels(text, dated=True) == tip_labels(text)
    for text in ("(A,B:1);", "((A:1,B:1),C:2);", "((A:1,B:1)x,C:2):1;", "(C:2,(A:1,B:1));", "(C:2,(A:1,(B:1,D:1)):1);"):
        assert tip_labels(text)
        with pytest.raises(ValueError, match="no branch length"):
            tip_labels(text, dated=True)


def test_random_strings_are_trees_when_dendropy_says_so():
    """Trees with one character lost, doubled or changed. What dendropy cannot read is never accepted."""
    rng = random.Random(153)
    accepted = 0
    for _ in range(3000):
        text = list("((A:1,'b c':2)n1:3,(D:1.5,E:2)0.9:1e-1,F:4)r;")
        i = rng.randrange(len(text))
        text[i:i + 1] = rng.choice(["", text[i] * 2, rng.choice("(),:;'1x")])
        text = "".join(text)
        try:
            labels = tip_labels(text)
        except ValueError:
            continue
        accepted += 1
        parsed = dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True)
        assert labels == [leaf.taxon.label for leaf in parsed.leaf_node_iter()], text
    assert accepted > 300
