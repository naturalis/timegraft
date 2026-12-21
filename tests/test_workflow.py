"""End-to-end run of the Snakemake workflow on the toy data."""

import shutil
import subprocess
from pathlib import Path

import dendropy
import pytest

from timegraft.dating import is_ultrametric, root_age
from timegraft.seqio import read_tsv

REPO = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
def test_toy_workflow(tmp_path):
    outdir = tmp_path / "out"
    subprocess.run(
        [
            "snakemake",
            "--cores", "2",
            "--quiet", "rules",
            "--snakefile", str(REPO / "workflow" / "Snakefile"),
            "--directory", str(REPO),
            "--config", f"outdir={outdir}",
        ],
        check=True,
    )
    tree = dendropy.Tree.get(
        path=str(outdir / "timegraft.tre"), schema="newick", preserve_underscores=True, rooting="force-rooted"
    )
    tips = {leaf.taxon.label for leaf in tree.leaf_node_iter()}
    # the ten units with a genus, plus the unit without a genus that was placed
    assert tips == {f"BOLD:AAA{i:04d}" for i in range(1, 11)} | {"BOLD:AAZ0002"}
    # the genus shards carry each unit's genetic code, for align: codon (#148), and the default aligns by codons
    shard_rows = [r for p in sorted((outdir / "genera").glob("shard_*.tsv")) for r in read_tsv(p)]
    assert shard_rows and all(r["genetic_code"] for r in shard_rows)
    assert {r["align"] for r in read_tsv(outdir / "provenance.tsv") if r["status"] == "subtree"} == {"codon"}
    units_placed = {r["unit_id"]: r for r in read_tsv(outdir / "units_placed.tsv")}
    assert units_placed["BOLD:AAZ0002"]["status"] == "placed"
    assert units_placed["BOLD:AAZ0002"]["nearest_units"] == "BOLD:AAA0009"
    assert units_placed["BOLD:AAZ0001"]["status"] == "unplaced"
    assert is_ultrametric(tree, tolerance=1e-6)
    assert root_age(tree) == pytest.approx(50.0)

    status = {r["genus"]: r for r in read_tsv(outdir / "provenance.tsv")}
    assert status["Alpha"]["crown_source"] == "table"
    assert status["Alpha"]["crown_age"] == "8.0000"
    assert status["Delta"]["status"] == "single_unit"
    assert status["Epsilon"]["status"] == "pruned"
    for genus in ("Alpha", "Beta", "Gamma"):
        assert status[genus]["rooting"] == "outgroup"
        assert float(status[genus]["crown_age"]) < float(status[genus]["stem_age"])
        assert int(status[genus]["root_alternatives"]) >= 1
        assert float(status[genus]["pd_rel_range"]) >= 0.0
    # root uncertainty (#34): crown age ranges only where the age comes from the barcodes
    assert status["Alpha"]["crown_age_min"] == ""
    for genus in ("Beta", "Gamma"):
        if status[genus]["crown_source"].startswith("rate"):
            row = status[genus]
            assert float(row["crown_age_min"]) <= float(row["crown_age"]) <= float(row["crown_age_max"])
    assert status["Delta"]["root_alternatives"] == ""

    placements = {r["asv_id"]: r for r in read_tsv(outdir / "placement" / "placements.tsv")}
    assert {a: r["status"] for a, r in placements.items()} == {
        "asv_01": "matched", "asv_02": "matched", "asv_03": "placed", "asv_04": "unplaced", "asv_05": "placed",
    }
    assert placements["asv_03"]["unit_id"] == "BOLD:AAA0008"
    placed = dendropy.Tree.get(path=str(outdir / "placement" / "timegraft_placed.tre"), schema="newick",
                               preserve_underscores=True, rooting="force-rooted")
    assert is_ultrametric(placed, tolerance=1e-6)
    assert {"asv_03", "asv_05"} <= {l.taxon.label for l in placed.leaf_node_iter()}

    screened = read_tsv(outdir / "units" / "screened.tsv")  # every unit gets a screening decision (#38)
    assert len(screened) == len(read_tsv(outdir / "units" / "representatives.tsv"))
    assert {r["decision"] for r in screened} <= {"keep", "other_genus", "isolated", "kept_whole_genus"}
    alpha = {r["sample"]: r for r in read_tsv(outdir / "diversity" / "alpha.tsv")}
    assert set(alpha) == {"estuary_1", "estuary_2", "marina_1"}
    assert alpha["estuary_2"]["richness"] == "3"
    for row in alpha.values():  # diversity with the genus crowns at their bounds brackets the estimate
        assert float(row["faith_pd_crown_min"]) <= float(row["faith_pd"]) + 1e-6
        assert float(row["faith_pd"]) <= float(row["faith_pd_crown_max"]) + 1e-6
    assert len(read_tsv(outdir / "diversity" / "beta.tsv")) == 3

    summary = read_tsv(outdir / "validation" / "summary.tsv")
    assert {(r["method"], r["stratum"]) for r in summary} >= {("k2p", "all"), ("kmer", "genus")}
    assert (outdir / "validation" / "saturation.png").stat().st_size > 0

    rejected = {r["record_id"]: r for r in read_tsv(outdir / "units" / "rejected.tsv")}
    assert {k: r["reason"] for k, r in rejected.items()} == {
        "BAD_stop": "stop_codon", "BAD_short": "too_short",
        "BAD_vertebrate_stop": "stop_codon", "BAD_standard_stop": "stop_codon",
    }
    # genetic code per record: from the shipped mapping, the record's own column, or the default
    assert (rejected["BAD_vertebrate_stop"]["genetic_code"], rejected["BAD_vertebrate_stop"]["genetic_code_source"]) == ("2", "table")
    assert (rejected["BAD_standard_stop"]["genetic_code"], rejected["BAD_standard_stop"]["genetic_code_source"]) == ("1", "column")
    assert (rejected["BAD_stop"]["genetic_code"], rejected["BAD_stop"]["genetic_code_source"]) == ("5", "default")
    assert {r["genetic_code"] for r in read_tsv(outdir / "units" / "filtered.tsv")} == {"5"}


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None
                    or not any(shutil.which(e) for e in ("iqtree3", "iqtree2", "iqtree")),
                    reason="snakemake, vsearch or IQ-TREE not installed")
def test_toy_workflow_with_ml_genus_trees_and_their_bootstrap_trees(tmp_path):
    """tree: ml end to end, with genus topologies drawn in a small tree set (#149)."""
    outdir = tmp_path / "out"
    extra = tmp_path / "ml.yaml"
    extra.write_text(
        "markers:\n  coi:\n    tree: ml\n    ml:\n      model: HKY+G4\n      bootstrap_trees: 5\n      threads: 8\n"
        "replicates:\n  n: 3\n  sources:\n    genus_topologies: true\n"
    )
    subprocess.run(
        ["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow" / "Snakefile"),
         "--directory", str(REPO), "--configfile", str(REPO / "config" / "config.yaml"), str(extra),
         "--config", f"outdir={outdir}"],
        check=True,
    )
    status = {r["genus"]: r for r in read_tsv(outdir / "provenance.tsv")}
    for genus in ("Alpha", "Beta", "Gamma"):
        assert status[genus]["tree_method"] == "ml topology, k2p lengths"
        assert status[genus]["tree_model"].startswith("HKY")
    tree = dendropy.Tree.get(path=str(outdir / "timegraft.tre"), schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    assert is_ultrametric(tree, tolerance=1e-6)
    tops = [r for i in range(len(list((outdir / "subtrees").glob("topologies_*.tsv"))))
            for r in read_tsv(outdir / "subtrees" / f"topologies_{i}.tsv")]
    assert {r["genus"] for r in tops} >= {"Beta", "Gamma"} and all(1 <= int(r["tree"]) <= 5 for r in tops)
    draws = [r for i in range(len(list((outdir / "replicates" / "draws").glob("shard_*.tsv"))))
             for r in read_tsv(outdir / "replicates" / "draws" / f"shard_{i}.tsv")]
    assert any(r["source"] == "genus_topologies" for r in draws)


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None
                    or shutil.which("ITSx") is None, reason="snakemake, vsearch or ITSx not installed")
def test_toy_its_workflow_from_a_unite_release(tmp_path):
    """marker: its end to end (#113): UNITE reader, ITSx, chimera check, k-mer genus trees, placement."""
    outdir = tmp_path / "out"
    subprocess.run(
        ["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow" / "Snakefile"),
         "--directory", str(REPO), "--configfile", str(REPO / "config" / "config.yaml"),
         str(REPO / "tests" / "data" / "toy_its" / "config.yaml"), "--config", f"outdir={outdir}"],
        check=True,
    )
    source = {r["key"]: r["value"] for r in read_tsv(outdir / "units" / "source.tsv")}
    assert source["source"] == "UNITE" and source["kept"] == "17" and source["filtered_out"] == "1"
    records = {r["record_id"]: r for r in read_tsv(outdir / "units" / "preprocessed.tsv")}
    raw = {r["record_id"]: r for r in read_tsv(outdir / "units" / "records.tsv")}
    assert set(records) == set(raw)
    assert all(len(records[k]["sequence"]) < len(raw[k]["sequence"]) for k in records)  # ITS2 cut out
    assert (outdir / "units" / "5_8S.fasta").read_text().count(">") == 17
    status = {r["genus"]: r for r in read_tsv(outdir / "provenance.tsv")}
    assert {g for g, r in status.items() if r["status"] == "subtree"} == {"Boletus", "Rhizopogon", "Suillus",
                                                                           "Tylopilus"}
    tree = dendropy.Tree.get(path=str(outdir / "timegraft.tre"), schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    assert is_ultrametric(tree, tolerance=1e-6) and len(tree.leaf_nodes()) == 16
    alpha = {r["sample"]: r for r in read_tsv(outdir / "diversity" / "alpha.tsv")}
    assert set(alpha) == {"soil_1", "soil_2"} and float(alpha["soil_2"]["faith_pd"]) > 0
    # the table of records rejected by preprocessing is an input of the filter: when the filter runs again
    # without it, it is made again rather than missed
    (outdir / "units" / "rejected_preprocessing.tsv").unlink()
    subprocess.run(
        ["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow" / "Snakefile"),
         "--directory", str(REPO), "--configfile", str(REPO / "config" / "config.yaml"),
         str(REPO / "tests" / "data" / "toy_its" / "config.yaml"), "--config", f"outdir={outdir}",
         "--forcerun", "filter_records"],
        check=True,
    )
    assert (outdir / "units" / "rejected_preprocessing.tsv").exists()


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
def test_placement_heights_do_not_follow_the_crown_rate(tmp_path):
    """#222 review: with placement.rate set, changing crown_age.rate (as recalibration for model-based lengths
    would) leaves the ages placed units are attached at unchanged, in the point tree and its tree set."""
    placed = {}
    for rate in ("0.0115", "0.02"):
        extra = tmp_path / f"r{rate}.yaml"
        extra.write_text(f"markers:\n  coi:\n    crown_age:\n      rate: {rate}\n    placement:\n      rate: 0.0115\n"
                         "replicates:\n  n: 2\n")
        outdir = tmp_path / rate
        subprocess.run(
            ["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow" / "Snakefile"),
             "--directory", str(REPO), "--configfile", str(REPO / "config" / "config.yaml"), str(extra),
             "--config", f"outdir={outdir}"],
            check=True,
        )
        placed[rate] = ([(r["unit_id"], r["attach_age"]) for r in read_tsv(outdir / "units_placed.tsv")],
                        read_tsv(outdir / "replicates" / "draws" / "placement.tsv"))
    assert placed["0.0115"] == placed["0.02"]
    ages = [float(a) for _, a in placed["0.02"][0] if a]
    assert ages and all(a > 0 for a in ages)


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not installed")
def test_best_lengths_with_tree_sets_need_an_opt_in(tmp_path):
    """#220: lengths best is calibrated for point trees only; tree sets under it are refused unless opted in."""
    def dry(extra_text):
        extra = tmp_path / "extra.yaml"
        extra.write_text(extra_text)
        return subprocess.run(
            ["snakemake", "--cores", "1", "--dry-run", "--quiet", "rules", "--snakefile",
             str(REPO / "workflow" / "Snakefile"), "--directory", str(REPO), "--configfile",
             str(REPO / "config" / "config.yaml"), str(extra), "--config", f"outdir={tmp_path / 'out'}"],
            capture_output=True, text=True)
    refused = dry("markers:\n  coi:\n    ml:\n      lengths: best\nreplicates:\n  n: 2\n")
    assert refused.returncode != 0 and "experimental variant" in refused.stdout + refused.stderr
    assert dry("markers:\n  coi:\n    ml:\n      lengths: best\n      experimental: true\nreplicates:\n  n: 2\n").returncode == 0
    assert dry("markers:\n  coi:\n    ml:\n      lengths: best\nreplicates:\n  n: 0\n").returncode == 0
