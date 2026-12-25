"""The cost analysis of #150 (data/compute/analyse.py) on a made-up run."""
import base64
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("analyse", ROOT / "data/compute/analyse.py")
analyse = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analyse)


def test_fit_recovers_a_power_law():
    a, b = analyse.fit([(n, 0.05 * n ** 1.7) for n in (10, 20, 50, 100, 200)])
    assert abs(a - 0.05) < 1e-6 and abs(b - 1.7) < 1e-9
    assert analyse.fit([(10, 1.0), (10, 2.0), (10, 3.0)]) is None


def _record(meta, target, rule, start, end, job):
    name = base64.urlsafe_b64encode(target.encode()).decode().rstrip("=")
    (meta / name).write_text(json.dumps({"rule": rule, "starttime": start, "endtime": end, "job_hash": job}))


def test_jobs_are_counted_once_and_only_in_the_run(tmp_path):
    meta = tmp_path / ".snakemake" / "metadata"
    meta.mkdir(parents=True)
    _record(meta, "results/run/subtrees/shard_0.tsv", "build_shard", 0, 10, 1)
    _record(meta, "results/run/subtrees/roots_0.tsv", "build_shard", 0, 10, 1)
    _record(meta, "results/run/subtrees/shard_1.tsv", "build_shard", 5, 8, 2)
    _record(meta, "results/other/subtrees/shard_0.tsv", "build_shard", 0, 99, 3)
    assert analyse.jobs(tmp_path / "results/run", tmp_path) == [("build_shard", 0, 10), ("build_shard", 5, 8)]


def _run(tmp_path, monkeypatch, routes, extra=(), replicate_seconds=0):
    """A made-up run: genus rows per route, two rule records, a replicate rule; then the analysis."""
    run = tmp_path / "results/run"
    (run / "subtrees").mkdir(parents=True)
    (run / "subtrees" / "x.tsv").write_text("x" * 1000)
    meta = tmp_path / ".snakemake" / "metadata"
    meta.mkdir(parents=True)
    _record(meta, "results/run/subtrees/shard_0.tsv", "build_shard", 0, 1000, 1)
    _record(meta, "results/run/units/screened.tsv", "screen_units", 0, 100, 2)
    if replicate_seconds:
        _record(meta, "results/run/replicates/backbone/seeds.tsv", "replicate_backbone", 0, replicate_seconds, 3)
    rows = ["genus\tstatus\tn_units\toutgroup\troute\ttree_method\talign_seconds\ttree_seconds"]
    for route, a, b, sizes in routes:
        for n in sizes:
            rows.append(f"{route}{n}\tsubtree\t{n}\tO1;O2\t{route}\t{route}\t{0.01 * n:.3f}\t{a * (n + 2) ** b:.3f}")
    rows.append("G9\tpruned\t\t\t\t\t\t")
    (run / "provenance.tsv").write_text("\n".join(rows) + "\n")
    (tmp_path / "cfg.yaml").write_text("replicates:\n  n: 100\n")
    sizes = tmp_path / "sizes.tsv"
    sizes.write_text("genus\tn_units\tn_records\n" + "".join(f"S{i}\t{n}\t{n}\n" for i, n in enumerate((3, 30, 90, 500))))
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["analyse.py", str(run), str(out), "--workdir", str(tmp_path), "--cores", "4",
                                      "--configfile", str(tmp_path / "cfg.yaml"), "--genus-sizes", str(sizes), *extra])
    analyse.main()
    return out, (out / "estimate.md").read_text()


ML = ("ml", 0.05, 1.7, (5, 10, 20, 40, 80))
K2P = ("k2p", 1e-4, 2.0, (120, 200, 400, 800))


def test_estimate_and_verdict(tmp_path, monkeypatch):
    out, text = _run(tmp_path, monkeypatch, [ML, K2P])
    assert "1,675 units in 10 genera, 100 replicates" in text and "Gate 1, metric 5: passes under linear scaling only** at the frozen" in text
    assert "Not yet measured: how screen_units grows" in text and "- ml (5 genera" in text and "- k2p (4 genera" in text
    assert (out / "fits.tsv").read_text().count("\n") == 4  # alignment, ml, k2p, and the header
    rules = analyse.read_tsv(out / "rules.tsv")
    assert {r["rule"]: float(r["job_seconds"]) for r in rules} == {"build_shard": 1000, "screen_units": 100}


def test_a_route_without_measurements_is_not_free(tmp_path, monkeypatch):
    # the release has a genus of 500 units, above the ML size limit, and the run has no K2P genus to fit
    _, text = _run(tmp_path, monkeypatch, [ML])
    assert "no measurement of the tree, route k2p" in text and "not judged" in text and "passes" not in text


def test_lower_ml_limits_are_tried_before_fewer_replicates(tmp_path, monkeypatch):
    # ML is dear and the tree set too: the frozen settings fail, and both a lower ML limit (at 100 replicates)
    # and 50 replicates (at the frozen limit) would fit; the gate's order takes the lower limit
    dear_ml = ("ml", 200.0, 1.7, (5, 10, 20, 40, 80))
    _, text = _run(tmp_path, monkeypatch, [dear_ml, K2P], extra=["--budget-days", "7"], replicate_seconds=464600)
    table = {tuple(row.split(" | ")[:2]): row for row in text.splitlines() if row.startswith("| ") and row[2].isdigit()}
    assert table[("| 100", "100")].endswith("| no |")
    assert table[("| 50", "100")].endswith("| yes |") and table[("| 100", "50")].endswith("| yes |")
    assert "fallback** ML size limit 50, 100 replicates" in text


def test_bold_missing_values_are_not_units(tmp_path):
    """genus_sizes.py and large_genera.py read BOLD's 'None', 'NA' and 'null' as missing, as timegraft.bcdm does."""
    import subprocess

    duckdb = __import__("pytest").importorskip("duckdb")
    con = duckdb.connect()
    con.execute("CREATE TABLE t(bin_uri VARCHAR, genus VARCHAR, family VARCHAR, marker_code VARCHAR, nuc VARCHAR)")
    rows = [(f"BOLD:A{i}", "Aus", "F", "COI-5P", "ACGT") for i in range(3)]
    rows += [("None", "None", "F", "COI-5P", "ACGT")] * 5 + [("NA", "Aus", "F", "COI-5P", "ACGT"),
                                                            ("", "Aus", "F", "COI-5P", "ACGT"),
                                                            ("BOLD:A9", "Aus", "F", "COI-5P", "null")]
    con.executemany("INSERT INTO t VALUES (?, ?, ?, ?, ?)", rows)
    package = tmp_path / "p.parquet"
    con.execute(f"COPY t TO '{package}' (FORMAT PARQUET)")
    out = tmp_path / "sizes.tsv"
    subprocess.run([sys.executable, str(ROOT / "data/compute/genus_sizes.py"), str(package), str(out)], check=True)
    assert analyse.read_tsv(out) == [{"genus": "Aus", "n_units": "3", "n_records": "3"}]
    sys.path.insert(0, str(ROOT / "data/compute"))
    import bold_sql
    cols = bold_sql.columns(con, str(package))
    q = f"SELECT DISTINCT bin_uri FROM read_parquet('{package}') WHERE genus = 'Aus' AND {bold_sql.present(cols['bin'])}"
    assert sorted(r[0] for r in con.execute(q).fetchall()) == ["BOLD:A0", "BOLD:A1", "BOLD:A2", "BOLD:A9"]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"data/compute/{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(ROOT / "data/compute"))
    spec.loader.exec_module(module)
    return module


def test_slice_takes_whole_genera_up_to_the_target():
    slice_genera = _load("slice_genera")
    sizes = {f"G{i}": n for i, n in enumerate((5, 50, 500, 1, 20, 200, 2000, 7))}
    genera = slice_genera.draw(sizes, 300, seed=150)
    total = sum(sizes[g] for g in genera)
    assert total >= 300 and genera == sorted(genera)
    assert slice_genera.draw(sizes, 300, seed=150) == genera  # the same seed, the same slice
    assert slice_genera.draw(sizes, 10 ** 9, seed=1) == sorted(sizes)


def test_script_memory_names_jobs_by_their_script():
    script_memory = _load("script_memory")
    cmd = ["/env/bin/python3.15", "/home/u/timegraft/.snakemake/scripts/tmpq5w8l9d6.treeset_diversity.py"]
    assert script_memory.kind(cmd, "python3.15") == "treeset_diversity"
    assert script_memory.kind(["/env/bin/vsearch", "--usearch_global"], "vsearch") == "vsearch"
    assert script_memory.kind(["/usr/bin/bash"], "bash") is None


def _provenance(run, sizes):
    run.mkdir(parents=True, exist_ok=True)
    rows = ["genus\tstatus\tn_units\toutgroup\troute\ttree_method\talign_seconds\ttree_seconds"]
    rows += [f"G{i}\tsubtree\t{n}\tO1;O2\tml\tml\t{0.01 * n:.3f}\t{0.05 * (n + 2) ** 1.7:.3f}" for i, n in enumerate(sizes)]
    (run / "provenance.tsv").write_text("\n".join(rows) + "\n")


def test_exponents_from_two_runs(tmp_path, monkeypatch):
    slice_scaling = _load("slice_scaling")
    assert abs(slice_scaling.exponent(10, 100, 40, 200) - 2.0) < 1e-12
    meta = tmp_path / ".snakemake" / "metadata"
    meta.mkdir(parents=True)
    _provenance(tmp_path / "results/ref", [50] * 20)      # 1,000 units
    _provenance(tmp_path / "results/slice", [50] * 80)    # 4,000 units
    # placement quadratic; the tree set's diversity linear per replicate, with 100 and 20 replicates
    _record(meta, "results/ref/units_placed.tsv", "place_units", 0, 100, 1)
    _record(meta, "results/slice/units_placed.tsv", "place_units", 0, 1600, 2)
    _record(meta, "results/ref/replicates/diversity/intervals.tsv", "treeset_diversity", 0, 1000, 3)
    _record(meta, "results/slice/replicates/diversity/intervals.tsv", "treeset_diversity", 0, 800, 4)
    (tmp_path / "memory.tsv").write_text("name\tprocesses\tpeak_mb\ntreeset_diversity\t1\t2048\n")
    (tmp_path / "sizes.tsv").write_text("genus\tn_units\tn_records\nA\t8000\t8000\n")
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["slice_scaling.py", str(tmp_path / "results/ref"), str(tmp_path / "results/slice"),
                                      str(tmp_path / "memory.tsv"), str(tmp_path / "sizes.tsv"), str(out),
                                      "--workdir", str(tmp_path), "--rules", "place_units", "treeset_diversity"])
    slice_scaling.main()
    rows = {r["rule"]: r for r in analyse.read_tsv(out / "scaling.tsv")}
    assert abs(float(rows["place_units"]["exponent"]) - 2.0) < 1e-9
    assert abs(float(rows["treeset_diversity"]["exponent"]) - 1.0) < 1e-9
    assert float(rows["treeset_diversity"]["release_memory_gib"]) == 4.0  # 2 GiB at 4,000 units, twice the units
    assert rows["place_units"]["release_memory_gib"] == ""


def test_measured_exponents_and_sharding_change_the_prediction(tmp_path, monkeypatch):
    # a dear tree-set diversity step, run as one job; the release is 623 units, 0.37 times the run's 1,675
    scaling = tmp_path / "scaling.tsv"
    scaling.write_text("rule\texponent\trelease_units\trelease_memory_gib\n"
                       "replicate_backbone\t1.0\t623\t500\n")
    _, linear = _run(tmp_path / "a", monkeypatch, [ML, K2P], replicate_seconds=10 ** 6)
    _, sharded = _run(tmp_path / "b", monkeypatch, [ML, K2P], replicate_seconds=10 ** 6,
                      extra=["--scaling", str(scaling), "--sharded", "replicate_backbone", "--node-memory-gib", "1154"])
    assert "Sharded by replicate: replicate_backbone, 100 jobs" in sharded
    # 0.9 * 1154 GiB at 500 GiB a job: two at a time, so 50 waves of 1/100 of the step, half the time
    days = lambda text: float(text.split("at the frozen settings (")[1].split(" days")[0]) if "frozen settings (" in text else None
    row = lambda text: next(r for r in text.splitlines() if r.startswith("| 100 | 100 |"))
    lin_days, sh_days = float(row(linear).split(" | ")[4]), float(row(sharded).split(" | ")[4])
    assert sh_days < lin_days and abs(sh_days / lin_days - 0.5) < 0.05
    assert "exponents measured on the slice" in sharded
    assert "on condition that replicate_backbone is sharded by replicate (#152)" in sharded


def test_a_measured_exponent_replaces_linear_scaling(tmp_path, monkeypatch):
    # the release (623 units) is smaller than the run (1,675), so an exponent below one makes the step dearer
    # than linear scaling would, and an exponent above one cheaper
    days = lambda text: float(next(r for r in text.splitlines() if r.startswith("| 100 | 100 |")).split(" | ")[4])
    _, linear = _run(tmp_path / "a", monkeypatch, [ML, K2P], replicate_seconds=10 ** 6)
    results = {}
    for b in ("0.5", "2.0"):
        scaling = tmp_path / f"scaling{b}.tsv"
        scaling.write_text(f"rule\texponent\trelease_units\trelease_memory_gib\nreplicate_backbone\t{b}\t623\t\n")
        _, results[b] = _run(tmp_path / b, monkeypatch, [ML, K2P], replicate_seconds=10 ** 6,
                             extra=["--scaling", str(scaling)])
    assert days(results["0.5"]) > days(linear) > days(results["2.0"])
    f = 623 / 1675
    assert abs(days(results["2.0"]) / days(linear) - f) < 0.05


def test_a_pass_with_every_exponent_measured_is_not_also_a_failure(tmp_path, monkeypatch):
    # with nothing left scaled linearly, the verdict line stands alone: no "does not fit" after it
    scaling = tmp_path / "scaling.tsv"
    scaling.write_text("rule\texponent\trelease_units\trelease_memory_gib\n"
                       "screen_units\t1.0\t623\t\nreplicate_backbone\t1.0\t623\t\n")
    _, text = _run(tmp_path / "a", monkeypatch, [ML, K2P], extra=["--scaling", str(scaling)])
    assert "Gate 1, metric 5: passes** at the frozen settings" in text
    assert "does not fit" not in text and "Not yet measured" not in text
