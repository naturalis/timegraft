"""Tests of the metric 1 launcher (run_metric1.sh) and its pass rule (compare_gate.py), on stubs (#147).

    python -m pytest -q data/gates/gate-1/runs/test_metric1.py

The launcher is run on a throwaway repository whose benchmark scripts are stubs: they record how they were called
(the cache they were given, online or offline) and write what the real ones would, so that each refusal, each
failed step and both verdicts of the pass rule are exercised without the hours of the real runs. The real
monitor.py and merge_caches.py are used.
"""

import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[3]
BM = "data/iberia/consistency/benchmark"
sys.path.insert(0, str(HERE))
from compare_gate import EXPECTED  # noqa: E402

HEADER = "metric\tname\tlegacy\tdefault\tthreshold\tstatus\tnote\n"
REF = HEADER + "".join(f"{m}\tx\t\tok\t\tpass\t\n" for m in EXPECTED) + "9\tz\t\t\t\treport\t\n"

RUN_EXPERIMENTS = r"""#!/usr/bin/env bash
set -euo pipefail
BENCH=$1; OFFLINE=${5:-}
[ -s "$BENCH_CACHE" ] || exit 2
echo "cache=$BENCH_CACHE offline=$OFFLINE cache_only=${TIMEGRAFT_CACHE_ONLY:-}" >> "$BENCH/calls.txt"
[ -n "${STUB_FAIL_EXPERIMENTS:-}" ] && exit 1
mkdir -p "$BENCH/exp/default_clean" "$BENCH/exp/inject/s1/default" "$BENCH/exp/noise/s1/default"
echo '{"cb:Abra": {"id": 1}, "col:316691:match:q=Live": {"id": "L"}, "col:316691:match:q=None": {}}' > "$BENCH/exp/default_clean/cache.json"
echo '{"cb:Bufo": {"id": 2}}' > "$BENCH/exp/inject/s1/default/cache.json"
echo '{"cb:Abra": {"id": 999}}' > "$BENCH/exp/noise/s1/default/cache.json"
if [ -n "${STUB_CONFLICT:-}" ]; then echo '{"cb:Bufo": {"id": 3}}' > "$BENCH/exp/default_clean/cache.json"; fi
"""
RUN_DOWNSTREAM = "#!/usr/bin/env bash\nset -eu\nmkdir -p \"$1/exp/downstream\"\necho downstream >> \"$1/calls.txt\"\n"
EVALUATE = r"""import os, sys
from pathlib import Path
bench, out = Path(sys.argv[1]), Path(sys.argv[2])
assert (bench / "main_run.json").exists() and (bench / "branch_run.json").exists() and (bench / "tests.txt").exists()
out.mkdir(parents=True)
status = os.environ.get("STUB_EVAL", "pass")
rows = ["metric\tname\tlegacy\tdefault\tthreshold\tstatus\tnote"]
for m in os.environ["STUB_EXPECTED"].split():
    if m == "1a" and status == "missing":
        continue
    rows.append(f"{m}\tx\t\tok\t\t{status if m == '1a' else 'pass'}\t")
(out / "metrics.tsv").write_text("\n".join(rows) + "\n")
"""
SNAKEMAKE = r"""#!/bin/sh
if [ "$1" = --version ]; then echo 9.0.0; exit 0; fi
echo "$PWD only=${TIMEGRAFT_CACHE_ONLY:-} proxy=${HTTPS_PROXY:-none}" >> "$STUB_LOG"
case "${HTTPS_PROXY:-}" in http://127.0.0.1:*)
  if [ -n "${STUB_REQUEST:-}" ]; then
    python -c "import urllib.request; urllib.request.urlopen('https://api.timetree.org/x', timeout=5)" || true
    sleep 30   # the launcher must stop the run, not wait for it
  fi
  if [ -n "${STUB_TOUCH_CACHE:-}" ]; then echo '{"new": 1}' > resources/api_cache.json; fi
  if [ -n "${STUB_BREAK_CACHE:-}" ]; then echo 'not json' > resources/api_cache.json; fi
  if [ -n "${STUB_KILL_GUARD:-}" ]; then pkill -f "no_network_guard.py $STUB_GUARD_DIR" || true; sleep 30; fi ;;
esac
[ -z "$STUB_FAIL_RUN" ]
"""


def git(cwd, *args):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", *args], cwd=cwd, check=True,
                   capture_output=True)


@pytest.fixture
def setup(tmp_path):
    repo = tmp_path / "repo"
    (repo / "data/iberia").mkdir(parents=True)
    with gzip.open(repo / "data/iberia/records.tsv.gz", "wt") as fh:
        fh.write("id\n1\n")
    (repo / "data/iberia/timetree_cache.json").write_text('{"legacy": 1}')
    (repo / "tests").mkdir()
    (repo / "tests/test_ok.py").write_text("def test_ok():\n    pass\n")
    git(repo, "init", "-q", "-b", "main"); git(repo, "add", "-A"); git(repo, "commit", "-qm", "legacy")
    git(repo, "tag", "legacy")
    b = repo / BM
    (b / "results_108/gate").mkdir(parents=True)
    (b / "results_108/gate/metrics.tsv").write_text(REF)
    (b / "run_experiments.sh").write_text(RUN_EXPERIMENTS)
    (b / "run_downstream.sh").write_text(RUN_DOWNSTREAM)
    (b / "evaluate.py").write_text(EVALUATE)
    for f in ("monitor.py", "merge_caches.py"):
        shutil.copy(REPO_ROOT / BM / f, b / f)
    (repo / "data/gates/gate-1/runs").mkdir(parents=True)
    for f in ("run_metric1.sh", "compare_gate.py", "no_network_guard.py"):
        shutil.copy(HERE / f, repo / "data/gates/gate-1/runs" / f)
    git(repo, "add", "-A"); git(repo, "commit", "-qm", "frozen"); git(repo, "tag", "frozen")
    (repo / "data/gates/gate-1/REPORT.md").write_text("report\n")
    git(repo, "add", "-A"); git(repo, "commit", "-qm", "run"); git(repo, "tag", "run")
    run = tmp_path / "run"
    git(repo, "worktree", "add", "-q", "--detach", str(run), "run")
    otol = tmp_path / "otol"
    for f in ("opentree16.1/labelled_supertree.tre", "opentree16.1/annotations.json", "ott3.7.3/taxonomy.tsv"):
        (otol / f).parent.mkdir(parents=True, exist_ok=True); (otol / f).write_text("x")
    bin_ = tmp_path / "bin"; bin_.mkdir()
    for tool, body in (("snakemake", SNAKEMAKE), ("mafft", "#!/bin/sh\necho v7\n"), ("vsearch", "#!/bin/sh\necho v2\n")):
        (bin_ / tool).write_text(body); (bin_ / tool).chmod(0o755)
    env = dict(os.environ, PATH=f"{bin_}:{Path(sys.executable).parent}:{os.environ['PATH']}", TG_REPO=str(repo),
               TG_LEGACY="legacy", STUB_LOG=str(tmp_path / "snakemake.txt"), STUB_FAIL_RUN="", TG_POLL="0.2",
               STUB_EXPECTED=" ".join(EXPECTED))
    return dict(tmp=tmp_path, repo=repo, run=run, otol=otol, env=env)


def sha256(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest() if Path(path).exists() else "0" * 64


def launch(s, pass_, root, frozen="frozen", cwd=None, seed=None, seed_sha=None, **extra):
    env = dict(s["env"], **extra)
    tail = [str(seed), seed_sha or sha256(seed)] if seed else []
    return subprocess.run(["bash", "data/gates/gate-1/runs/run_metric1.sh", pass_, str(root), frozen, str(s["otol"]),
                           "2"] + tail, cwd=cwd or s["run"], env=env, capture_output=True, text=True)


def test_both_passes_and_the_rule(setup):
    s, root = setup, setup["tmp"] / "m1"
    a = launch(s, "A", root)
    assert a.returncode == 0, a.stdout + a.stderr
    with gzip.open(root / "fresh_cache.json.gz", "rt") as fh:
        fresh = json.load(fh)
    assert fresh == {"cb:Abra": {"id": 1}, "cb:Bufo": {"id": 2}, "col:316691:match:q=Live": {"id": "L"},
                     "col:316691:match:q=None": {}}  # the noise copy is left out
    live = (root / "col_live.tsv").read_text()
    assert "col:316691:match:q=Live\tanswered" in live and "col:316691:match:q=None\tempty" in live
    assert "live ChecklistBank answers: 2, of which empty: 1" in (root / "A_done.txt").read_text()
    assert "noise" not in (root / "merged_caches.txt").read_text()
    assert "offline= cache_only=\n" in (root / "A/calls.txt").read_text() and "empty_cache.json" in (root / "A/calls.txt").read_text()
    assert json.loads((root / "A/branch/resources/api_cache.json").read_text()) == {}
    b = launch(s, "B", root)
    assert b.returncode == 0, b.stdout + b.stderr
    calls = (root / "B/calls.txt").read_text()
    assert "cache_only=1" in calls
    assert "fresh_cache.json.gz offline=offline" in calls and "downstream" in calls
    assert "metric 1: pass" in (root / "metric_1.txt").read_text()
    assert json.loads((root / "B/main/resources/api_cache.json").read_text()) == {"legacy": 1}
    assert json.loads((root / "B/branch/resources/api_cache.json").read_text()) == fresh
    prov = (root / "provenance_B.txt").read_text()
    assert "fresh_cache sha256:" in prov and "main/resources/api_cache.json" in prov
    runs = [line.split() for line in (s["tmp"] / "snakemake.txt").read_text().splitlines()]
    assert [r[0] for r in runs] == [str(root / "A/branch"), str(root / "B/main"), str(root / "B/branch")]
    assert runs[0][1:] == ["only=", f"proxy={os.environ.get('HTTPS_PROXY', 'none')}"]  # pass A: online, as it was
    assert runs[1][1] == "only=" and runs[1][2].startswith("proxy=http://127.0.0.1:")    # legacy: guarded
    assert runs[2][1] == "only=1" and runs[2][2].startswith("proxy=http://127.0.0.1:")   # frozen: cache only too
    assert "no request attempted; cache content unchanged" in (root / "logs_B/full_run_main.txt").read_text()
    assert "1 passed" in (root / "logs_B/tests.txt").read_text() and "passed" in (root / "B/tests.txt").read_text()
    assert "41 of 41" in (root / "metric_1.txt").read_text()
    assert sum(line.startswith("input sha256: ") for line in (root / "A_done.txt").read_text().splitlines()) == 4
    assert launch(s, "B", root).returncode == 2  # pass B is not resumed


@pytest.mark.parametrize("status", ["FAIL", "missing", "not run", "report"])
def test_the_rule_fails(setup, status):
    s, root = setup, setup["tmp"] / "m1"
    assert launch(s, "A", root).returncode == 0
    b = launch(s, "B", root, STUB_EVAL=status)
    assert b.returncode == 1
    assert "metric 1: FAIL (1a" in (root / "metric_1.txt").read_text()


def test_refusals(setup, tmp_path):
    s = setup
    root = tmp_path / "exists"; root.mkdir()
    assert launch(s, "A", root).returncode == 2
    assert launch(s, "B", tmp_path / "nopass").returncode == 2          # no pass A
    assert launch(s, "C", tmp_path / "x").returncode == 2
    assert launch(s, "A", tmp_path / "x", frozen="legacy").returncode == 2  # run commit differs outside gate-1
    (s["run"] / "tests/test_ok.py").write_text("changed\n")
    assert launch(s, "A", tmp_path / "y").returncode == 2                # tracked files modified
    git(s["run"], "checkout", "--", "tests/test_ok.py")
    shutil.rmtree(s["otol"] / "ott3.7.3")
    assert launch(s, "A", tmp_path / "z").returncode == 2                # OTOL incomplete


def test_tampered_fresh_cache(setup):
    s, root = setup, setup["tmp"] / "m1"
    assert launch(s, "A", root).returncode == 0
    with gzip.open(root / "fresh_cache.json.gz", "wt") as fh:
        fh.write("{}")
    assert launch(s, "B", root).returncode == 2


@pytest.mark.parametrize("extra, failed", [({"STUB_FAIL_RUN": "1"}, "full_run_branch"),
                                           ({"STUB_FAIL_EXPERIMENTS": "1"}, "experiments"),
                                           ({"STUB_CONFLICT": "1"}, "merge_caches")])
def test_failed_step_stops_pass_a(setup, extra, failed):
    s, root = setup, setup["tmp"] / "m1"
    a = launch(s, "A", root, **extra)
    assert a.returncode == 1 and f"STOP: {failed} failed" in a.stdout
    assert not (root / "A_done.txt").exists()


def test_failed_full_run_stops_pass_b(setup):
    s, root = setup, setup["tmp"] / "m1"
    assert launch(s, "A", root).returncode == 0
    b = launch(s, "B", root, STUB_FAIL_RUN="1")
    assert b.returncode == 1 and "STOP: full_run_main failed" in b.stdout
    assert not (root / "metric_1.txt").exists()


def test_compare_gate_unreadable(tmp_path):
    good = tmp_path / "ref.tsv"; good.write_text(REF)
    bad = tmp_path / "bad.tsv"; bad.write_text("a\tb\n1\t2\n")
    py = [sys.executable, str(HERE / "compare_gate.py")]
    assert subprocess.run(py + [str(good), str(bad)], capture_output=True).returncode == 2
    assert subprocess.run(py + [str(good), str(tmp_path / "none.tsv")], capture_output=True).returncode == 2
    assert subprocess.run(py + [str(good), str(good)], capture_output=True).returncode == 0


@pytest.mark.parametrize("extra, why", [({"STUB_REQUEST": "1"}, "VOID: the run attempted 1 request"),
                                        ({"STUB_TOUCH_CACHE": "1"}, "VOID: the cache changed"),
                                        ({"STUB_BREAK_CACHE": "1"}, "VOID: could not read the cache after"),
                                        ({"STUB_KILL_GUARD": "1"}, "VOID: the guard stopped")])
def test_offline_full_run_fails_on_a_cache_miss(setup, extra, why):
    s, root = setup, setup["tmp"] / "m1"
    extra = dict(extra, STUB_GUARD_DIR=str(root))
    assert launch(s, "A", root).returncode == 0
    b = launch(s, "B", root, **extra)
    assert b.returncode == 1 and "STOP: full_run_main failed" in b.stdout
    log = (root / "logs_B/full_run_main.txt").read_text()
    assert why in log
    if "STUB_REQUEST" in extra or "STUB_KILL_GUARD" in extra:
        assert "STUB_KILL_GUARD" in extra or "CONNECT api.timetree.org:443" in log
        from datetime import datetime
        started, ended = (datetime.fromisoformat(t) for t in
                          (root / "status_B.tsv").read_text().splitlines()[-1].split("\t")[2:])
        assert (ended - started).total_seconds() < 20  # stopped by the launcher, not by the stub's sleep of 30 s
    assert not (root / "metric_1.txt").exists()


def test_pass_b_is_bound_to_pass_a(setup):
    s, root = setup, setup["tmp"] / "m1"
    assert launch(s, "A", root).returncode == 0
    assert launch(s, "B", root, frozen="run").returncode == 2        # another frozen commit than pass A's
    (s["otol"] / "ott3.7.3/taxonomy.tsv").write_text("changed")
    b = launch(s, "B", root)
    assert b.returncode == 1 and "differ from pass A" in b.stdout


def test_compare_gate_wrong_reference(tmp_path):
    py = [sys.executable, str(HERE / "compare_gate.py")]
    short = tmp_path / "short.tsv"; short.write_text(HEADER + "".join(f"{m}\tx\t\t\t\tpass\t\n" for m in EXPECTED[:-1]))
    failed = tmp_path / "failed.tsv"; failed.write_text(REF + "9z\tx\t\t\t\tFAIL\t\n")
    good = tmp_path / "good.tsv"; good.write_text(REF)
    for ref in (short, failed):
        assert subprocess.run(py + [str(ref), str(good)], capture_output=True).returncode == 2


def test_pass_a_from_the_col_answers_of_a_cache(setup):
    s, root = setup, setup["tmp"] / "m1"
    seed = s["tmp"] / "node_cache.json"
    seed.write_text(json.dumps({"col:dataset:316691": {"key": 316691}, "col:316691:match:q=Abra": {"id": "A1"},
                                "col:classification:2:x": [], "mrca:Abra|Bufo": {"v": 2, "age": 1.0},
                                "taxon:12": ["Animalia"]}))
    a = launch(s, "A", root, seed=seed)
    assert a.returncode == 0, a.stdout + a.stderr
    start = json.loads((root / "A/branch/resources/api_cache.json").read_text())
    assert sorted(start) == ["col:316691:match:q=Abra", "col:classification:2:x", "col:dataset:316691"]
    assert json.loads((root / "empty_cache.json").read_text()) == start  # the builds start from it too
    done = (root / "A_done.txt").read_text()
    assert "start: col seed: 3 of 5 entries taken" in done and "start: col seed source:" in done
    with gzip.open(root / "fresh_cache.json.gz", "rt") as fh:
        assert "col:dataset:316691" in json.load(fh)
    assert "live ChecklistBank answers: 2," in done  # the stub's two, not the seed's three
    assert launch(s, "B", root).returncode == 0


def test_col_seed_refusals(setup, tmp_path):
    s = setup
    assert launch(s, "A", tmp_path / "a", seed=tmp_path / "none.json").returncode == 2
    no_col = tmp_path / "no_col.json"; no_col.write_text(json.dumps({"mrca:x": {"v": 2}}))
    a = launch(s, "A", tmp_path / "b", seed=no_col)
    assert a.returncode == 1 and "holds no col: entries" in a.stderr and "STOP" in a.stdout
    assert launch(s, "B", tmp_path / "c", seed=no_col).returncode == 2
    assert launch(s, "A", tmp_path / "d", seed=no_col, seed_sha="a" * 64).returncode == 2   # wrong checksum
    assert launch(s, "A", tmp_path / "e", seed=no_col, seed_sha="abc").returncode == 2      # not a full checksum
    assert not (tmp_path / "d").exists()  # refused before anything ran
