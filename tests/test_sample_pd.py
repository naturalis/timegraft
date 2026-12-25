"""Diversity of samples by unit abundance on a finished run (#65)."""

import shutil
import subprocess

import pytest
import yaml

from test_subtree import REPO, manifest, run  # noqa: F401  (run is a fixture)
from timegraft import treeset
from timegraft.replicates import iter_rows
from timegraft.rooting_diagnostics import load_config
from timegraft.sample_pd import main, read_asvs, read_table
from timegraft.seqio import read_tsv
from timegraft.subtree import Run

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
    gives the placements, tables and intervals of the first."""
    toy = REPO / "tests/data/toy"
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
    assert len((tmp_path / "pd/point.tre").read_text().splitlines()) == 1
    assert len((tmp_path / "pd/replicates.tre").read_text().splitlines()) == 4
    missing = {r["unit_id"]: r["reason"] for r in table(tmp_path / "pd/missing.tsv")}
    assert missing == {"asv_04": "no unit near enough"}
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
    values = [(run / out / "diversity.tsv").read_text() for out in ("config", "manifest")]
    assert values[0] == values[1]
    capsys.readouterr()
    assert main(command) == 1 and "already holds" in capsys.readouterr().err


def test_nothing_is_left_of_a_call_that_fails(run, capsys):  # noqa: F811
    path = run / "run/units_placed.tsv"
    path.write_text(path.read_text().replace("C1;C2", "C8;C9"))
    assert measure(run, long(), "--whole") == 1
    assert "lacks 1 " in capsys.readouterr().err and not list((run / "pd").iterdir())
