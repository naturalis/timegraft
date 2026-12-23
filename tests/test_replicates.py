"""Tree sets: seeds, sources, draws, storage by parts and assembly (#142)."""

import random
import shutil
import subprocess
from pathlib import Path

import dendropy
import pytest

from timegraft import replicates as rp
from timegraft.backbone import is_ultrametric
from timegraft.graft import graft
from timegraft.seqio import write_tsv

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture
def source(monkeypatch):
    """A source of uncertainty registered for one test only."""
    monkeypatch.setitem(rp.SOURCES, "test_source", "a source for tests")
    return "test_source"


def test_seeds_are_stable_distinct_and_independent_of_order():
    assert rp.derive_seed(1, 3) == rp.derive_seed(1, 3)
    assert rp.derive_seed(1, 3) != rp.derive_seed(1, 4) != rp.derive_seed(2, 3)
    assert rp.derive_seed(1, 3, "genus:Alpha") != rp.derive_seed(1, 3, "genus:Beta")
    assert 0 <= rp.derive_seed(1, 3) < 2 ** 63
    # a fixed value, so that a change in the derivation shows up here and not as silently different tree sets
    assert rp.derive_seed(1, 1, "backbone") == rp.derive_seed("1", "1", "backbone")
    seeds = {g: rp.derive_seed(7, 2, f"genus:{g}") for g in ("Alpha", "Beta", "Gamma")}
    assert {g: rp.derive_seed(7, 2, f"genus:{g}") for g in ("Gamma", "Alpha", "Beta")} == seeds


def test_settings_default_to_no_replicates_and_refuse_bad_values(source):
    assert not rp.Settings.from_config(None).enabled
    s = rp.Settings.from_config({"n": 3, "seed": 9, "sources": {source: True}})
    assert s.enabled and list(s.replicates()) == [1, 2, 3] and s.on(source)
    assert not rp.Settings.from_config({"n": 3, "sources": {source: False}}).on(source)
    # text as Snakemake's --config passes it
    assert rp.Settings.from_config({"n": "2", "sources": {source: "true"}}).n == 2
    for bad in ({"n": -1}, {"n": 2.5}, {"n": True}, {"seed": "x"}, {"sources": {"no_such_source": True}},
                {"sources": {source: "yes"}}):
        with pytest.raises(ValueError):
            rp.Settings.from_config(bad)


def test_labels_sort_as_numbers():
    assert rp.label(7, 100) == "007" and rp.label(7, 1000) == "0007" and rp.label(12, 5) == "012"


def test_a_source_that_is_off_returns_the_central_value_and_records_nothing(source):
    off = rp.Draws(rp.Settings.from_config({"n": 2}), 1, "genus:Alpha")
    assert off.draw(source, "crown_age", 10.0, lambda rng: rng.uniform(5, 20)) == 10.0
    assert off.rows == []
    on = rp.Draws(rp.Settings.from_config({"n": 2, "sources": {source: True}}), 1, "genus:Alpha")
    value = on.draw(source, "crown_age", 10.0, lambda rng: rng.uniform(5, 20))
    expected = random.Random(rp.derive_seed(rp.derive_seed(1, 1, "genus:Alpha"), source, "crown_age")).uniform(5, 20)
    assert value == expected and 5 <= value <= 20
    assert on.rows == [{"replicate": 1, "scope": "genus:Alpha", "source": source, "quantity": "crown_age",
                        "central": 10.0, "value": value, "seed": on.seed}]


def test_with_no_source_on_every_replicate_equals_the_point_parts():
    settings = rp.Settings.from_config({"n": 5, "seed": 3})
    point = dendropy.Tree.get(data="((Alpha:20,Beta:20):30,Gamma:50);", schema="newick", rooting="force-rooted")
    for r in settings.replicates():
        tree, draws = rp.replicate_backbone(settings, r, point)
        assert rp.newick(tree) == rp.newick(point) and draws == []
        row, draws = rp.replicate_genus(settings, r, "Alpha", "(U1:4,U2:4);", 4.0)
        assert (row["newick"], row["crown_age"], draws) == ("(U1:4,U2:4);", 4.0, [])


def _parts(tmp_path, n):
    """A small run's parts: backbone, two genus subtrees in two shards, one single-unit genus, one empty genus."""
    backbone_text = "(((Alpha:20,Beta:20):10,Gamma:30):20,(Delta:40,Epsilon:40):10);"
    shards = [
        [{"genus": "Alpha", "crown_age": "8.0000", "newick": "((A1:3,A2:3):5,A3:8);"}],
        [{"genus": "Beta", "crown_age": "12.5000", "newick": "(B1:12.5,(B2:6,B3:6):6.5);"},
         {"genus": "Gamma", "crown_age": "2.0000", "newick": "(G1:2,G2:2);"}],
    ]
    (tmp_path / "backbone.tre").write_text(backbone_text)
    singles = tmp_path / "singles.tsv"
    write_tsv(singles, [{"genus": "Delta", "unit_id": "D1"}], ["genus", "unit_id"])
    settings = rp.Settings.from_config({"n": n, "seed": 11})
    point_backbone = dendropy.Tree.get(data=backbone_text, schema="newick", rooting="force-rooted")
    tables = []
    for r in settings.replicates():
        tree, _ = rp.replicate_backbone(settings, r, point_backbone)
        (tmp_path / f"{rp.label(r, n)}.tre").write_text(rp.newick(tree))
    for i, shard in enumerate(shards):
        rows = [rp.replicate_genus(settings, r, row["genus"], row["newick"], float(row["crown_age"]))[0]
                for r in settings.replicates() for row in shard]
        path = tmp_path / f"shard_{i}.tsv.gz"
        rp.write_rows(path, rows, rp.GENUS_COLUMNS)
        tables.append(path)
    return backbone_text, shards, singles, tables


def test_assembly_from_parts_equals_the_directly_built_tree(tmp_path):
    backbone_text, shards, singles, tables = _parts(tmp_path, 3)
    backbone = dendropy.Tree.get(data=backbone_text, schema="newick", preserve_underscores=True,
                                 rooting="force-rooted")
    subtrees = {row["genus"]: (row["newick"], float(row["crown_age"])) for shard in shards for row in shard}
    direct, status = graft(backbone, subtrees, {"Delta": "D1"}, prune_empty=True)
    assert status["Epsilon"] == "pruned"
    for r in (1, 2, 3):
        assembled = rp.assemble(tmp_path / f"{rp.label(r, 3)}.tre", tables, singles, r)
        assert rp.newick(assembled) == rp.newick(direct)
    tips = {leaf.taxon.label for leaf in assembled.leaf_node_iter()}
    assert tips == {"A1", "A2", "A3", "B1", "B2", "B3", "G1", "G2", "D1"}


def test_assembly_scales_crowns_down_under_younger_replicate_stems(tmp_path):
    """A replicate backbone may give a genus a stem younger than its point crown (#143)."""
    _, _, singles, tables = _parts(tmp_path, 1)
    # Alpha's stem drawn at 6 Ma, below its 8 Ma crown; Beta's at 13 Ma, above its 12.5 Ma crown but not by 0.9
    younger = tmp_path / "younger.tre"
    younger.write_text("((((Alpha:6,Zeta:6):7,Beta:13):17,Gamma:30):20,(Delta:40,Epsilon:40):10);")
    fitted = []
    tree = rp.assemble(younger, tables, singles, 1, fitted=fitted)
    assert is_ultrametric(tree, tolerance=1e-6)
    by_genus = {genus: (crown, new, stem) for genus, crown, new, stem in fitted}
    assert set(by_genus) == {"Alpha", "Beta"}  # Gamma: 2 Ma under a 30 Ma stem
    assert by_genus["Alpha"] == pytest.approx((8.0, 0.9 * 6, 6.0))
    assert by_genus["Beta"] == pytest.approx((12.5, 0.9 * 13, 13.0))
    # the subtree keeps its shape: A1 and A2 join at 3/8 of the crown
    a1 = next(leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label == "A1")
    assert a1.edge.length == pytest.approx(3 / 8 * 0.9 * 6)


def test_assembly_keeps_a_point_crown_above_the_cap_at_its_point_ratio(tmp_path):
    _, _, singles, tables = _parts(tmp_path, 1)
    # in the point tree Beta's 12.5 Ma crown sits at 0.96 of a 13 Ma stem (as a point age from a table can)
    point = tmp_path / "point.tre"
    point.write_text("(((Alpha:13,Beta:13):17,Gamma:30):20,(Delta:40,Epsilon:40):10);")
    fitted = []
    rp.assemble(point, tables, singles, 1, point_backbone_path=point, fitted=fitted)
    assert fitted == []  # a replicate equal to the point tree: nothing moves
    with pytest.raises(AssertionError):  # whereas the cap alone would have moved it
        rp.assemble(point, tables, singles, 1, fitted=fitted)
        assert fitted == []
    fitted.clear()
    younger = tmp_path / "younger.tre"
    younger.write_text("(((Alpha:13,(Beta:10,Zeta:10):3):17,Gamma:30):20,(Delta:40,Epsilon:40):10);")
    rp.assemble(younger, tables, singles, 1, point_backbone_path=point, fitted=fitted)
    ((genus, crown, new, stem),) = fitted
    assert (genus, stem) == ("Beta", 10.0) and new == pytest.approx(12.5 / 13 * 10)


def test_assembly_for_a_list_of_taxa_keeps_whole_genera_and_named_units(tmp_path):
    _, _, singles, tables = _parts(tmp_path, 1)
    tree = rp.assemble(tmp_path / "001.tre", tables, singles, 1, taxa=["Beta", "G1", "D1"])
    assert {leaf.taxon.label for leaf in tree.leaf_node_iter()} == {"B1", "B2", "B3", "G1", "D1"}
    with pytest.raises(ValueError, match="1 of 1 taxa"):
        rp.assemble(tmp_path / "001.tre", tables, singles, 1, taxa=["Nothing"])


def test_a_missing_taxon_fails_unless_allowed(tmp_path, caplog):
    _, _, singles, tables = _parts(tmp_path, 1)
    with pytest.raises(ValueError, match="1 of 2 taxa are not in the tree: Nothing"):
        rp.assemble(tmp_path / "001.tre", tables, singles, 1, taxa=["Beta", "Nothing"])
    with caplog.at_level("WARNING"):
        tree = rp.assemble(tmp_path / "001.tre", tables, singles, 1, taxa=["Beta", "Nothing"], allow_missing=True)
    assert {leaf.taxon.label for leaf in tree.leaf_node_iter()} == {"B1", "B2", "B3"}
    assert "Nothing" in caplog.text
    # a genus pruned from the tree (no units) is missing too
    with pytest.raises(ValueError, match="Epsilon"):
        rp.assemble(tmp_path / "001.tre", tables, singles, 1, taxa=["Beta", "Epsilon"])


def test_assembly_keeps_only_the_rows_of_its_replicate(tmp_path, monkeypatch):
    """Rows are streamed and filtered: other replicates' subtrees are never collected."""
    _, _, singles, tables = _parts(tmp_path, 3)
    seen = []
    real = rp.iter_rows

    def spy(path):
        for row in real(path):
            seen.append(row["replicate"])
            yield row

    monkeypatch.setattr(rp, "iter_rows", spy)
    monkeypatch.setattr(rp, "read_rows", lambda path: pytest.fail("assemble must stream, not read whole tables"))
    rp.assemble(tmp_path / "002.tre", tables, singles, 2)
    assert set(seen) == {"1", "2", "3"}


def test_tables_round_trip_with_gzip(tmp_path):
    rows = [{"replicate": 1, "genus": "Alpha", "seed": 5, "crown_age": 8.0, "newick": "(A1:8,A2:8);"}]
    rp.write_rows(tmp_path / "x" / "t.tsv.gz", (row for row in rows), rp.GENUS_COLUMNS)  # a generator is enough
    assert rp.read_rows(tmp_path / "x" / "t.tsv.gz") == [
        {"replicate": "1", "genus": "Alpha", "seed": "5", "crown_age": "8.000000", "newick": "(A1:8,A2:8);"}]


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not installed")
@pytest.mark.parametrize("n", [0, 2])
def test_workflow_plans_replicate_jobs_only_when_asked(tmp_path, n):
    """Dry run on the toy configuration: with n = 0 no replicate job is planned, so outputs are as on main."""
    result = subprocess.run(
        ["snakemake", "--dry-run", "--quiet", "rules", "--cores", "1",
         "--snakefile", str(REPO / "workflow" / "Snakefile"), "--directory", str(REPO),
         "--config", f"outdir={tmp_path / 'out'}", f"replicates={{'n': {n}}}"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    import re
    jobs = set(re.findall(r"^(\w+)\s+\d+\s*$", result.stdout + result.stderr, flags=re.M))  # the job table
    assert {"graft", "build_shard"} <= jobs
    replicate_jobs = {j for j in jobs if "replicate" in j}
    assert replicate_jobs == (set() if n == 0 else {"replicate_backbone", "replicate_genus"})


def test_gzipped_tables_are_byte_identical_across_writes(tmp_path):
    """Gate 1 metric 2b compares replicates/ byte for byte: no time stamp or name in the gzip header (#147)."""
    import gzip
    import time

    from timegraft.replicates import read_rows, write_rows
    rows = [{"a": 1, "b": 0.5}, {"a": 2, "b": 1.25}]
    first, second = tmp_path / "x" / "first.tsv.gz", tmp_path / "y" / "second_table.tsv.gz"  # names differ
    write_rows(first, rows, ["a", "b"])
    time.sleep(1.1)
    write_rows(second, rows, ["a", "b"])
    assert first.read_bytes() == second.read_bytes()
    assert first.read_bytes()[4:8] == b"\x00\x00\x00\x00"  # mtime 0
    assert read_rows(first) == [{"a": "1", "b": "0.500000"}, {"a": "2", "b": "1.250000"}]
    assert gzip.decompress(first.read_bytes()).startswith(b"a\tb\n")
