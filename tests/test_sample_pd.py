"""Diversity of samples by unit abundance on a finished run (#65)."""

import hashlib
import re
import shutil
import subprocess

import pytest
import yaml

from test_subtree import REPO, manifest, run  # noqa: F401  (run is a fixture)
from timegraft import treeset
from timegraft.replicates import iter_rows, write_rows
from timegraft.rooting_diagnostics import load_config
from timegraft.sample_pd import WHERE, main, map_asvs, read_asvs, read_table, where_they_sit
from timegraft.seqio import read_fasta, read_tsv
from timegraft.subtree import Run, check_outputs

TABLE = [("s1", "A1", 5), ("s1", "A9", 3), ("s1", "N5", 2), ("s2", "N3", 1), ("s2", "E1", 1), ("s2", "D9", 6),
         ("s2", "Z9", 8), ("s3", "A1", 1), ("s3", "A2", 1), ("s4", "N5", 1)]


def measure(folder, table, *extra, out="pd"):
    (folder / "table.tsv").write_text(table)
    return main([str(folder / "run"), "--table", str(folder / "table.tsv"), "--configfile",
                 str(folder / "config.yaml"), "--out", str(folder / out), *extra])


def long(rows=TABLE):
    return "sample\tunit_id\tabundance\n" + "".join(f"{s}\t{u}\t{a}\n" for s, u, a in rows)


def table(path):
    return list(iter_rows(path)) if path.suffix == ".gz" else read_tsv(path)


def test_the_values_are_those_of_the_whole_trees(run):  # noqa: F811
    assert measure(run, long()) == 0
    loaded = Run(run / "run", load_config([str(run / "config.yaml")]))
    samples = {}
    for s, u, a in TABLE:
        if u not in ("N5", "Z9"):
            samples.setdefault(s, {})[u] = float(a)
    got = {(r["metric"], r["sample"], r["sample_b"], int(r["replicate"])): float(r["value"])
           for r in table(run / "pd/replicates.tsv.gz")}
    n = 0
    for r, tree in loaded.replicates(range(1, 5), run):
        alpha, beta, _ = treeset.metrics(tree, samples)
        for row in alpha:
            for m in treeset.ALPHA_METRICS:
                assert got[m, row["sample"], "", r] == pytest.approx(row[m], abs=1e-5, nan_ok=True)
                n += 1
        for row in beta:
            for m in treeset.BETA_METRICS:
                assert got[m, row["sample_a"], row["sample_b"], r] == pytest.approx(row[m], abs=1e-5)
                n += 1
    assert n == len(got) == 4 * (3 * len(treeset.ALPHA_METRICS) + 3 * len(treeset.BETA_METRICS))
    # s3 is two units of one genus, 2 Ma apart: its PD is the path to the root of the whole tree, and one more tip
    point = {(r["metric"], r["sample"]): r["point"] for r in table(run / "pd/diversity.tsv") if not r["sample_b"]}
    assert float(point["faith_pd", "s3"]) == pytest.approx(70 + 2)
    assert float(point["mpd", "s3"]) == pytest.approx(4)


def test_what_is_not_in_the_tree_is_reported(run):  # noqa: F811
    assert measure(run, long()) == 0
    cover = {r["sample"]: r for r in table(run / "pd/coverage.tsv")}
    assert [cover["s1"][c] for c in ("units", "units_in_tree")] == ["3", "2"]
    assert float(cover["s1"]["abundance_share"]) == pytest.approx(0.8)
    assert float(cover["s2"]["abundance_share"]) == pytest.approx(0.5)
    assert float(cover["s4"]["units_share"]) == 0
    missing = {(r["sample"], r["unit_id"]): (float(r["abundance_share"]), r["reason"])
               for r in table(run / "pd/missing.tsv")}
    assert missing == {("s1", "N5"): (0.2, "unplaced: no_genus"), ("s4", "N5"): (1.0, "unplaced: no_genus"),
                       ("s2", "Z9"): (0.5, "no unit or genus of the run; species need --records")}
    assert "s4" not in {r["sample"] for r in table(run / "pd/diversity.tsv")}   # nothing to measure


def where(path):
    """sample -> kind of place -> units and abundance, after checking that shares are right and add up."""
    found = {}
    for r in table(path):
        found.setdefault(r["sample"], {})[r["where"]] = (int(r["units"]), float(r["abundance"]))
        assert r["where"] in WHERE
    for r in table(path):
        for i, column in enumerate(("units", "abundance")):
            total = sum(v[i] for v in found[r["sample"]].values())
            assert float(r[f"{column}_share"]) == pytest.approx(found[r["sample"]][r["where"]][i] / total, abs=1e-6)
    assert all(tuple(kinds) == WHERE for kinds in found.values())
    return {s: {k: v for k, v in kinds.items() if v[0]} for s, kinds in found.items()}


def test_where_the_units_of_a_sample_sit(run):  # noqa: F811
    """A9 and D9 are on the stem of their genus, N3 is placed by similarity, N5 is in no tree and Z9 is unknown."""
    assert measure(run, long()) == 0
    assert where(run / "pd/where.tsv") == {
        "s1": {"grafted_unit": (1, 5), "placed_unit": (1, 3), "not_in_tree": (1, 2)},
        "s2": {"grafted_unit": (1, 1), "placed_unit": (2, 7), "not_in_tree": (1, 8)},
        "s3": {"grafted_unit": (2, 2)}, "s4": {"not_in_tree": (1, 1)}}


def test_where_the_asvs_of_a_sample_sit():
    placements = [{"asv_id": a, "status": s} for a, s in (
        ("a", "matched"), ("b", "matched"), ("c", "matched_ambiguous"), ("d", "placed"), ("e", "unplaced"))]
    tip_of = {"a": "A1", "b": "N1", "c": "c", "d": "d"}
    got = where_they_sit({"s": dict(zip("abcde", (1.0, 2.0, 3.0, 4.0, 10.0))), "none": {}}, tip_of, {"N1"}, placements)
    assert {r["where"]: (r["units"], r["abundance"], r["abundance_share"]) for r in got if r["sample"] == "s"} == dict(
        zip(WHERE, ((1, 1, 0.05), (1, 2, 0.1), (1, 3, 0.15), (1, 4, 0.2), (1, 10, 0.5))))
    assert [(r["where"], r["units"], r["units_share"]) for r in got if r["sample"] == "none"] == [
        (k, 0, "") for k in WHERE]


@pytest.mark.parametrize("extra", [(), ("--whole",)])
@pytest.mark.parametrize("unit", ["A1", "N3"])  # one of a genus subtree, and one placed after grafting
def test_samples_with_one_unit_in_the_tree(run, unit, extra):  # noqa: F811
    """Faith's PD of one unit is its path to the root, and samples that share it are alike; MPD needs two units."""
    rows = [("s1", unit, 5), ("s1", "Z9", 3), ("s2", unit, 1), ("s3", "Z9", 1)]
    assert measure(run, long(rows[:2]), *extra, out="one") == 0
    assert measure(run, long(rows), "--trees", *extra) == 0
    trees = [(run / "pd/point.tre").read_text(), *(run / "pd/replicates.tre").read_text().splitlines()]
    assert len(trees) == 5 and all(tree.startswith(f"{unit}:") for tree in trees)
    loaded = Run(run / "run", load_config([str(run / "config.yaml")]))
    samples = {"s1": {unit: 5.0}, "s2": {unit: 1.0}}
    for folder, names in (("one", ["s1"]), ("pd", ["s1", "s2"])):
        got = {(r["metric"], r["sample"], r["sample_b"], int(r["replicate"])): float(r["value"])
               for r in table(run / folder / "replicates.tsv.gz")}
        n = 0
        for r, tree in loaded.replicates(range(1, 5), run):
            alpha, beta, _ = treeset.metrics(tree, {s: samples[s] for s in names})
            for row in alpha:
                assert row["faith_pd"] > 0
                for m in treeset.ALPHA_METRICS:
                    assert got[m, row["sample"], "", r] == pytest.approx(row[m], abs=1e-5, nan_ok=True)
                    n += 1
            for row in beta:
                for m in treeset.BETA_METRICS:
                    assert got[m, row["sample_a"], row["sample_b"], r] == pytest.approx(row[m], abs=1e-5)
                    n += 1
        assert n == len(got)
    values = {(r["metric"], r["sample_b"]): r for r in table(run / "pd/diversity.tsv") if r["sample"] == "s1"}
    assert float(values["faith_pd", ""]["point"]) > 0 and values["mpd", ""]["point"] == ""
    assert float(values["unifrac_unweighted", "s2"]["median"]) == 0 and float(values["phylosor", "s2"]["median"]) == 1
    rank, = table(run / "pd/pd_ranks.tsv")
    assert float(rank["share_a_greater"]) == float(rank["share_b_greater"]) == 0
    cover = {r["sample"]: float(r["abundance_share"]) for r in table(run / "pd/coverage.tsv")}
    assert cover == {"s1": 0.625, "s2": 1.0, "s3": 0.0}


@pytest.mark.parametrize("rows, missing", [
    ([("s1", "N5", 2), ("s1", "Z9", 2), ("s2", "Z9", 1)], 3), ([("s1", "A1", 0), ("s2", "Z9", 0)], 0)])
def test_samples_without_any_unit_in_the_tree_still_get_their_coverage(run, rows, missing):  # noqa: F811
    assert measure(run, long(rows), "--trees") == 0
    assert (run / "pd/point.tre").read_text() == (run / "pd/replicates.tre").read_text() == ""
    for name in ("diversity.tsv", "pd_ranks.tsv", "replicates.tsv.gz"):
        assert (run / "pd" / name).exists() and table(run / "pd" / name) == []
    assert (run / "pd/diversity.tsv").read_text().split() == list(treeset.INTERVAL_COLUMNS)
    cover = table(run / "pd/coverage.tsv")
    assert [r["sample"] for r in cover] == ["s1", "s2"] and all(r["units_in_tree"] == "0" for r in cover)
    assert len(table(run / "pd/missing.tsv")) == missing


def test_a_table_that_can_be_read_two_ways_is_refused(run, capsys):  # noqa: F811
    text = "unit_id\tsample\ts2\nA1\t2\t5\nA2\t3\t7\n"
    assert measure(run, text) == 1
    assert "--format long or --format wide" in capsys.readouterr().err
    assert measure(run, text, "--format", "wide") == 0
    assert {r["sample"]: float(r["abundance"]) for r in table(run / "pd/coverage.tsv")} == {"sample": 5, "s2": 12}
    path = run / "table.tsv"
    assert read_table(path, "wide") == {"sample": {"A1": 2.0, "A2": 3.0}, "s2": {"A1": 5.0, "A2": 7.0}}
    with pytest.raises(ValueError, match="needs one named abundance"):
        read_table(path, "long")
    path.write_text("unit_id\tsample\tabundance\nA1\ts1\t2\n")
    with pytest.raises(ValueError, match="can be a long table"):
        read_table(path)
    assert read_table(path, "long") == {"s1": {"A1": 2.0}}
    path.write_text("sample\tunit_id\tabundance\tsite\ns1\tA1\t2\tx\n")
    assert read_table(path) == {"s1": {"A1": 2.0}}
    path.write_text("sample\tunit_id\treads\ns1\tA1\t2\n")   # not silently 1
    with pytest.raises(ValueError, match="needs one named abundance"):
        read_table(path)
    path.write_text("unit_id\ts1\nA1\t2\n")
    assert read_table(path) == {"s1": {"A1": 2.0}}
    with pytest.raises(ValueError, match="it is not long"):
        read_table(path, "long")


def test_a_wide_table_gives_the_same(run):  # noqa: F811
    units = sorted({u for _, u, _ in TABLE})
    names = ["s1", "s2", "s3", "s4"]
    cells = {(s, u): a for s, u, a in TABLE}
    wide = "\t".join(["unit_id", *names]) + "\n" + "".join(
        "\t".join([u, *(str(cells.get((s, u), 0)) for s in names)]) + "\n" for u in units)
    assert measure(run, long(), out="long") == 0 and measure(run, wide, out="wide") == 0
    for name in ("diversity.tsv", "pd_ranks.tsv", "coverage.tsv", "missing.tsv", "replicates.tsv.gz"):
        assert (run / "long" / name).read_bytes() == (run / "wide" / name).read_bytes()


def test_asv_tables_are_checked(tmp_path):
    fasta, path = tmp_path / "a.fasta", tmp_path / "t.tsv"
    fasta.write_text(">x\nACGT\n>y\nACGA\n")
    path.write_text("sample\tasv_id\treads\ns1\tx\t3\ns1\ty\t0\ns1\tx\t2\n")
    assert read_asvs(fasta, path) == ([("x", "ACGT"), ("y", "ACGA")], {"s1": {"x": 5.0}})
    for text, message in (("s1\tz\t1", "line 2: z has no sequence"), ("s1\tx\tmany", "line 2: needs"),
                          ("s1\tx\t-1", "line 2: -1.0 reads"), ("", "no samples")):
        path.write_text(f"sample\tasv_id\treads\n{text}\n")
        with pytest.raises(ValueError, match=message):
            read_asvs(fasta, path)


def test_names_that_differ_only_in_case_are_refused(run, tmp_path):  # noqa: F811
    """The tree's namespace takes them for one name, and a tip would get the other spelling."""
    fasta, path = tmp_path / "a.fasta", tmp_path / "t.tsv"
    path.write_text("sample\tasv_id\treads\ns1\tx\t3\n")
    for names, message in ((("x", "x"), "x occurs twice"), (("x", "X"), "X and x differ only in upper and lower case")):
        fasta.write_text("".join(f">{name}\nACGT\n" for name in names))
        with pytest.raises(ValueError, match=message):
            read_asvs(fasta, path)
    loaded = Run(run / "run", load_config([str(run / "config.yaml")]))
    for name, there in (("A1", "A1"), ("a1", "A1"), ("AUS", "Aus"), ("n3", "N3")):
        with pytest.raises(ValueError, match=rf"names of units or genera.*: {name} \({there}\)"):
            map_asvs(loaded, loaded.point(), [("ok", "ACGT"), (name, "ACGT")], 1)


def test_tables_are_checked(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text("sample\tunit_id\ns1\tA1\ns1\tA1\ns1\tA2\n")
    assert read_table(path) == {"s1": {"A1": 2.0, "A2": 1.0}}
    for text, message in (
            ("sample\tunit_id\tabundance\ns1\tA1\tmany\n", "line 2: abundance 'many'"),
            ("sample\tunit_id\tabundance\ns1\tA1\t\n", "line 2: abundance ''"),
            ("sample\tunit_id\tabundance\ns1\tA1\t-1\n", "abundance '-1'"),
            ("sample\tunit_id\tabundance\ns1\tA1\tnan\n", "abundance 'nan'"),
            ("sample\tunit_id\tabundance\ns1\tA1\n", "line 2: 2 fields"),
            ("sample\tunit_id\n\tA1\n", "no unit or no sample"),
            ("unit_id\ts1\ts1\nA1\t1\t1\n", "occurs twice"), ("bin\ts1\nA1\t1\n", "needs the columns"),
            ("sample\tunit_id\n", "no samples")):
        path.write_text(text)
        with pytest.raises(ValueError, match=message):
            read_table(path)


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
def test_the_results_are_those_of_the_workflow(tmp_path):
    """The same samples given to the run and measured afterwards: the same intervals, ranks and values."""
    samples = [("a", "BOLD:AAA0001", 10), ("a", "BOLD:AAA0003", 1), ("b", "BOLD:AAZ0002", 2), ("b", "BOLD:AAA0009", 5),
               ("c", "BOLD:AAA0002", 1), ("c", "BOLD:AAA0006", 4), ("c", "BOLD:AAA0010", 3), ("c", "BOLD:AAZ0002", 1)]
    (tmp_path / "samples.tsv").write_text(long(samples))
    outdir, overlay = tmp_path / "out", tmp_path / "overlay.yaml"
    sources = ("backbone_polytomies", "genus_crowns", "genus_roots", "genus_rate", "placement_stems")
    overlay.write_text(yaml.safe_dump({
        "outdir": str(outdir), "samples": str(tmp_path / "samples.tsv"), "asvs": None, "asv_table": None,
        "replicates": {"n": 4, "seed": 5, "sources": dict.fromkeys(sources, True)}}))
    configs = [str(REPO / "config/config.yaml"), str(overlay)]
    subprocess.run(["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow/Snakefile"),
                    "--directory", str(REPO), "--configfile", *configs], check=True)
    assert main([str(outdir), "--table", str(tmp_path / "samples.tsv"), "--configfile", *configs,
                 "--out", str(tmp_path / "pd")]) == 0
    for ours, theirs, keys in (("diversity.tsv", "intervals.tsv", ("metric", "sample", "sample_b")),
                               ("pd_ranks.tsv", "pd_ranks.tsv", ("sample_a", "sample_b"))):
        mine, workflow = table(tmp_path / "pd" / ours), table(outdir / "replicates/diversity" / theirs)
        assert len(mine) == len(workflow) > 0
        for a, b in zip(sorted(mine, key=lambda r: [r[k] for k in keys]),
                        sorted(workflow, key=lambda r: [r[k] for k in keys])):
            assert a.keys() == b.keys()
            for column in a:
                if column in keys:
                    assert a[column] == b[column]
                else:
                    assert float(a[column]) == pytest.approx(float(b[column]), rel=2e-5, abs=1e-5)


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
@pytest.mark.parametrize("height", ["rate", "terminal"])
def test_asvs_on_a_finished_run_are_those_of_the_workflow(tmp_path, height):
    """One run is given the ASVs and the other is not; mapping them onto the second changes nothing in its folder and
    gives the placements, tables, intervals and values per replicate of the first."""
    toy = tmp_path / "samples"
    toy.mkdir()
    asvs = dict(read_fasta(REPO / "tests/data/toy/asvs.fasta"))
    anchor = next(r["sequence"] for r in read_tsv(REPO / "tests/data/toy/records.tsv")
                  if r["unit_id"] == "BOLD:AAA0008")
    # asv_03 goes next to AAA0008. Two more go there before it, one that no sample has and one with 0 reads. With
    # height: terminal each halves the edge that the next one joins. The unit itself is in a sample too
    asvs = {"asv_00": asvs["asv_03"], "asv_zero": asvs["asv_03"], **asvs, "asv_unit": anchor}
    (toy / "asvs.fasta").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in asvs.items()))
    (toy / "asv_table.tsv").write_text((REPO / "tests/data/toy/asv_table.tsv").read_text()
                                       + "estuary_1\tasv_zero\t0\nestuary_1\tasv_unit\t10\n")
    sources = ("backbone_polytomies", "genus_crowns", "genus_roots", "genus_rate", "placement_stems")
    runs = {"with": (str(toy / "asvs.fasta"), str(toy / "asv_table.tsv")), "without": (None, None)}
    for name, (asvs, asv_table) in runs.items():
        (tmp_path / f"{name}.yaml").write_text(yaml.safe_dump({
            "outdir": str(tmp_path / name), "samples": None, "asvs": asvs, "asv_table": asv_table,
            "markers": {"coi": {"placement": {"height": height}}},
            "replicates": {"n": 4, "seed": 5, "sources": dict.fromkeys(sources, True)}}))
        subprocess.run(["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile",
                        str(REPO / "workflow/Snakefile"), "--directory", str(REPO), "--configfile",
                        str(REPO / "config/config.yaml"), str(tmp_path / f"{name}.yaml")], check=True)

    def state():
        return {p: (p.stat().st_mtime_ns, p.stat().st_size) for p in (tmp_path / "without").rglob("*")}

    before = state()
    command = [str(tmp_path / "without"), "--asvs", str(toy / "asvs.fasta"), "--asv-table", str(toy / "asv_table.tsv"),
               "--configfile", str(REPO / "config/config.yaml"), str(tmp_path / "without.yaml"), "--trees"]
    assert main([*command, "--out", str(tmp_path / "pd")]) == 0
    assert state() == before
    assert table(tmp_path / "pd/placements.tsv") == table(tmp_path / "with/placement/placements.tsv")
    assert {r["status"] for r in table(tmp_path / "pd/placements.tsv")} == {"matched", "placed", "unplaced"}
    keys = ("metric", "sample", "sample_b")
    mine, workflow = (sorted(table(path), key=lambda r: [r[k] for k in keys])
                      for path in (tmp_path / "pd/diversity.tsv", tmp_path / "with/replicates/diversity/intervals.tsv"))
    assert len(mine) == len(workflow) > 0
    for a, b in zip(mine, workflow):
        assert [a[k] for k in keys] == [b[k] for k in keys]
        for column in a.keys() - set(keys):
            assert float(a[column]) == pytest.approx(float(b[column]), rel=2e-5, abs=1e-5)
    where = {r["asv_id"]: r for r in table(tmp_path / "pd/placements.tsv")}
    assert {where[a]["unit_id"] for a in ("asv_00", "asv_zero", "asv_03", "asv_unit")} == {"BOLD:AAA0008"}
    ours = {(r["metric"], r["sample"], r["sample_b"], r["replicate"]): float(r["value"])
            for r in table(tmp_path / "pd/replicates.tsv.gz")}
    n = 0
    for metric in (*treeset.ALPHA_METRICS, *treeset.BETA_METRICS):
        for r in table(tmp_path / f"with/replicates/diversity/{metric}.tsv.gz"):
            key = (metric, r.get("sample") or r["sample_a"], r.get("sample_b", ""), r["replicate"])
            assert ours[key] == pytest.approx(float(r["value"]), rel=2e-5, abs=1e-5, nan_ok=True)
            n += 1
    assert n == len(ours) > 0
    tips = {(r["sample"], r["unit_id"]): float(r["abundance"]) for r in table(tmp_path / "pd/sample_tips.tsv")}
    assert tips == {(r["sample"], r["unit_id"]): float(r["abundance"])
                    for r in table(tmp_path / "with/placement/sample_tips.tsv") if float(r["abundance"])}
    assert len((tmp_path / "pd/point.tre").read_text().splitlines()) == 1
    assert len((tmp_path / "pd/replicates.tre").read_text().splitlines()) == 4
    missing = {r["unit_id"]: r["reason"] for r in table(tmp_path / "pd/missing.tsv")}
    assert missing == {"asv_04": "no unit near enough"}
    # one ASV by itself, placed on the tree, has the PD it has next to the others
    placed = next(r["asv_id"] for r in table(tmp_path / "pd/placements.tsv") if r["status"] == "placed")
    (tmp_path / "one.tsv").write_text(f"sample\tasv_id\treads\none\t{placed}\t3\nnone\tasv_04\t2\n")
    one = [*command, "--asv-table", str(tmp_path / "one.tsv")]
    assert main([*one, "--out", str(tmp_path / "one")]) == main([*one, "--whole", "--out", str(tmp_path / "one2")]) == 0
    values = [[r for r in table(tmp_path / name / "replicates.tsv.gz") if r["metric"] == "faith_pd"]
              for name in ("one", "one2")]
    assert [r["sample"] for r in values[0]] == ["one"] * 4 and all(float(r["value"]) > 0 for r in values[0])
    for a, b in zip(*values, strict=True):
        assert float(a["value"]) == pytest.approx(float(b["value"]), abs=1e-5)
    # units and replicates put together whole give the same
    assert main([*command, "--whole", "--out", str(tmp_path / "whole")]) == 0
    for a, b in zip(table(tmp_path / "pd/replicates.tsv.gz"), table(tmp_path / "whole/replicates.tsv.gz"), strict=True):
        assert float(a["value"]) == pytest.approx(float(b["value"]), abs=1e-5, nan_ok=True)


def test_the_manifest_gives_the_settings_and_earlier_results_are_kept(run, capsys):  # noqa: F811
    assert measure(run, long(), out="config") == 0
    given = manifest(run)
    path = run / "config.yaml"
    path.write_text(path.read_text().replace("placement_stems: true", "placement_stems: false"))
    (run / "table.tsv").write_text(long())
    command = [str(run / "run"), "--table", str(run / "table.tsv"), "--out", str(run / "manifest"), *given]
    assert main(command) == 0
    known = lambda out: {r["what"]: r["value"] for r in read_tsv(run / out / "run.tsv")}
    assert known("config")["settings"] == "unverified" and not known("config")["manifest_sha256"]
    assert known("manifest")["settings"] == "manifest_unverified"      # the run has no manifest of its own
    sha = hashlib.sha256((run / "manifest.json").read_bytes()).hexdigest()
    assert known("manifest")["manifest_sha256"] == sha
    written = {p.name for p in (run / "manifest").iterdir()} - {"outputs.tsv"}
    assert {r["output"] for r in read_tsv(run / "manifest/outputs.tsv")} == written
    check_outputs(run / "manifest", written)
    shutil.copy(run / "manifest.json", run / "run/manifest.json")
    command[command.index("--out") + 1] = str(run / "own")
    assert main(command) == 0 and known("own")["settings"] == "manifest"
    (run / "run/manifest.json").write_text("{}")
    command[command.index("--out") + 1] = str(run / "other")
    assert main(command) == 1 and not (run / "other/run.tsv").exists()
    command[command.index("--out") + 1] = str(run / "manifest")
    (run / "run/manifest.json").unlink()
    values = [(run / out / "diversity.tsv").read_text() for out in ("config", "manifest")]
    assert values[0] == values[1]
    capsys.readouterr()
    assert main(command) == 1 and "already holds" in capsys.readouterr().err


def test_nothing_is_left_of_a_call_that_fails(run, capsys):  # noqa: F811
    path = run / "run/units_placed.tsv"
    path.write_text(path.read_text().replace("C1;C2", "C8;C9"))
    assert measure(run, long(), "--whole") == 1
    assert "lacks 1 " in capsys.readouterr().err and not list((run / "pd").iterdir())


def test_what_counts_as_a_unit(run):  # noqa: F811
    """A genus that is kept as a tip without units is no unit, and one that was not attempted is not in the tree."""
    for path in (run / "backbone.tre", run / "run/timegraft.tre", *(run / "run/replicates/backbone").iterdir()):
        path.write_text(re.sub(r"\b(Eus|E1):([\d.]+)", r"(\1:\2,Gus:\2):0", path.read_text()))
    config = run / "config.yaml"
    config.write_text(config.read_text().replace("prune_empty: true", "prune_empty: false"))
    path = run / "run/units_placed.tsv"
    placed = list(iter_rows(path))
    write_rows(path, [*placed, placed[-1] | {"unit_id": "N6", "status": "not_attempted"}], tuple(placed[0]))
    samples = long([("s1", "Gus", 1), ("s1", "N6", 1), ("s1", "A9", 1), ("s1", "E1", 1)])
    assert measure(run, samples) == 0
    assert where(run / "pd/where.tsv") == {"s1": {"grafted_unit": (1, 1), "placed_unit": (1, 1), "not_in_tree": (2, 2)}}
    assert {r["unit_id"]: r["reason"] for r in table(run / "pd/missing.tsv")} == {
        "Gus": "a genus without units", "N6": "not_attempted: no_genus"}
    given, = table(run / "pd/inputs.tsv")
    assert given == {"input": "table", "sha256": hashlib.sha256((run / "table.tsv").read_bytes()).hexdigest()}
    write_rows(path, [*placed, placed[-1] | {"unit_id": "N6", "status": "lost"}], tuple(placed[0]))
    assert measure(run, samples, out="none") == 1
