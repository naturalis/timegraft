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
    assert "1,675 units in 10 genera, 100 replicates" in text and "Gate 1, metric 5: passes** at the frozen" in text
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
