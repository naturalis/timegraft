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


def test_estimate_and_verdict(tmp_path, monkeypatch):
    run = tmp_path / "results/run"
    (run / "subtrees").mkdir(parents=True)
    (run / "subtrees" / "x.tsv").write_text("x" * 1000)
    meta = tmp_path / ".snakemake" / "metadata"
    meta.mkdir(parents=True)
    _record(meta, "results/run/subtrees/shard_0.tsv", "build_shard", 0, 1000, 1)
    _record(meta, "results/run/units/screened.tsv", "screen_units", 0, 100, 2)
    rows = ["genus\tstatus\tn_units\toutgroup\troute\ttree_method\talign_seconds\ttree_seconds"]
    for i, n in enumerate((5, 10, 20, 40, 80)):
        rows.append(f"G{i}\tsubtree\t{n}\tO1;O2\tml\tml\t{0.01 * n:.3f}\t{0.05 * (n + 2) ** 1.7:.3f}")
    rows.append("G9\tpruned\t\t\t\t\t\t")
    (run / "provenance.tsv").write_text("\n".join(rows) + "\n")
    (tmp_path / "cfg.yaml").write_text("replicates:\n  n: 100\n")
    sizes = tmp_path / "sizes.tsv"
    sizes.write_text("genus\tn_units\tn_records\n" + "".join(f"S{i}\t{n}\t{n}\n" for i, n in enumerate((3, 30, 90, 500))))
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["analyse.py", str(run), str(out), "--workdir", str(tmp_path), "--cores", "4",
                                      "--configfile", str(tmp_path / "cfg.yaml"), "--genus-sizes", str(sizes)])
    analyse.main()
    text = (out / "estimate.md").read_text()
    assert "155 units in 6 genera, 100 replicates" in text and "Gate 1, metric 5: passes" in text
    assert (out / "fits.tsv").read_text().count("\n") == 3
    rules = analyse.read_tsv(out / "rules.tsv")
    assert {r["rule"]: float(r["cpu_seconds"]) for r in rules} == {"build_shard": 1000, "screen_units": 100}
