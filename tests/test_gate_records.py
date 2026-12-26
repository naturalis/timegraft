"""What the release gate records about its inputs, and what it refuses (#257, review of #262).

The two shell scripts run as they are, on 24 made-up genera, with the real ``provenance.py``, ``inject.py``,
``subsample.py``, ``perturb_cache.py`` and ``merge_caches.py``. Only the steps that build trees, screen units or divide
genera are replaced, by ``tests/stubs/gate_steps.py``: a ``python`` on the PATH in front of the real one calls it.
"""

import gzip
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "data/iberia/consistency/benchmark"
STUBS = Path(__file__).resolve().parent / "stubs/gate_steps.py"
GENERA = [f"G{i:03d}" for i in range(24)]
SEP = "\t|\t"


@pytest.fixture(scope="module")
def prov():
    spec = importlib.util.spec_from_file_location("provenance", BENCH / "provenance.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_table(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in [columns, *rows]))


def otol(folder):
    """An Open Tree taxonomy with the genera in two phyla of two classes each, and 80 taxa to merge them into."""
    lines = [("1", "", "Metazoa", "kingdom", "")]
    lines += [(10 + p, 1, f"phylum{p}", "phylum", "") for p in range(2)]
    lines += [(20 + c, 10 + (c >> 1), f"class{c}", "class", "") for c in range(4)]
    lines += [(1000 + i, 20 + i % 4, g, "genus", f"ncbi:{i}") for i, g in enumerate(GENERA)]
    hosts = [(3000 + i, 20 + i % 4, f"Host{i}", "genus", f"ncbi:{900 + i}") for i in range(80)]
    text = "".join(SEP.join([*map(str, r), "", "", ""]) + "\n" for r in lines + hosts)
    for name in ("ott3.7.3", "opentree16.1"):
        (folder / name).mkdir(parents=True)
    (folder / "ott3.7.3/taxonomy.tsv").write_text(f"uid{SEP}parent_uid{SEP}name{SEP}rank{SEP}sourceinfo{SEP}\n{text}")
    (folder / "opentree16.1/labelled_supertree.tre").write_text(
        "(" + ",".join(f"(x)ott{h[0]}" for h in hosts) + ");")
    (folder / "opentree16.1/annotations.json").write_text("{}")


def full_run(bench, cache, divided):
    """The full run of an arm: its units (G005 in two parts if ``divided``) and the cache it left."""
    results(bench / "branch/results/iberia", divided)
    (bench / "branch/resources").mkdir(parents=True)
    shutil.copy(cache, bench / "branch/resources/api_cache.json")


def results(folder, divided):
    units = folder / "units"
    rows = [(f"B{i:03d}{j}", f"{g}~2" if divided and i == 5 and j > 1 else g, "keep")
            for i, g in enumerate(GENERA) for j in range(4)]
    for name in ("representatives", "filtered", "screened", "screened_representatives"):
        write_table(units / f"{name}.tsv", ("unit_id", "genus", "decision"), rows)
    for name in ("unassigned", "screened_unassigned"):
        write_table(units / f"{name}.tsv", ("unit_id",), [("U1",)])
    if divided:
        own = [r[:2] for r in rows if r[1].startswith("G005")]
        write_table(units / "graft_units.tsv", ("graft_unit", "genus", "n_units"), [("G005", "G005", 2),
                                                                                  ("G005~2", "G005", 2)])
        write_table(units / "graft_unit_members.tsv", ("unit_id", "genus", "graft_unit"),
                    [(u, "G005", g) for u, g in own])


def checkout(run):
    """A checkout of the code under test, with a few records, and the full run of legacy next to it."""
    (run / "data/iberia").mkdir(parents=True)
    for name in ("src", "workflow", "config"):
        (run / name).symlink_to(ROOT / name)
    with gzip.open(run / "data/iberia/records.tsv.gz", "wt") as handle:
        handle.write("the records\n")
    results(run.parent / "main/results/iberia", False)
    (run.parent / "main_run.json").write_text("{}")
    (run.parent / "tests.txt").write_text("5 passed")


class Gate:
    """The files around a benchmark, and the scripts run on it."""

    def __init__(self, folder):
        self.folder, self.log = folder, folder / "steps.log"
        otol(folder / "otol")
        self.start, self.cache = folder / "start.json", folder / "locked.json"
        answers = {f"mrca:{i}": {"v": 2, "age": 10.0 + i} for i in range(5)}
        self.start.write_text(json.dumps(answers))
        self.cache.write_text(json.dumps({**answers, "mrca:new": {"v": 2, "age": 3.0}}))
        self.overlay = folder / "arm.yaml"
        self.overlay.write_text("backbone_build: {graft_units: {mode: phylogeny}}\n")
        shim = folder / "bin/python"
        shim.parent.mkdir()
        shim.write_text(f"""#!/bin/sh
case "$1:$2" in */backbone.py:*|*/screen.py:*|*/downstream.py:*|*/graft_inputs.py:divide)
  exec {sys.executable} {STUBS} "$@";; esac
exec {sys.executable} "$@"
""")
        shim.chmod(0o755)
        (folder / "bin/snakemake").write_text(f"#!/bin/sh\nexec {sys.executable} {STUBS} snakemake \"$@\"\n")
        (folder / "bin/snakemake").chmod(0o755)
        for divided in (False, True):
            results(folder / f"full_{divided}", divided)

    def env(self, **more):
        unset = ("TIMEGRAFT_CACHE_ONLY", "ARM_OVERLAY", "A0_GENERA", "BENCH_CACHE", "PINNED", "START_CACHE")
        return {**{k: v for k, v in os.environ.items() if k not in unset}, "STEPS_LOG": str(self.log), "TG_TRIAL": "1",
                "PATH": f"{self.folder / 'bin'}:{os.environ['PATH']}", "BENCH_CACHE": str(self.start), **more}

    def judging(self, **more):
        return self.env(ARM_OVERLAY=str(self.overlay), A0_GENERA=str(self.folder / "a0/exp/default_clean/genera.tsv"),
                        BENCH_CACHE=str(self.cache), START_CACHE=str(self.start), PINNED=str(self.folder / "pinned"),
                        **more)

    def run(self, script, bench, *args, env):
        given = [str(bench), str(ROOT), *([str(self.folder / "otol")] if "experiments" in script else []), "4", *args]
        return subprocess.run(["bash", str(BENCH / script), *given], env=env, capture_output=True, text=True)

    def full(self, bench, cache=None, overlay=True, **more):
        """provenance.py full, in a new checkout."""
        if not (bench / "branch").exists():
            checkout(bench / "branch")
        command = [sys.executable, str(BENCH / "provenance.py"), "full", str(bench / "branch"), "--cache",
                   str(cache or self.cache), "--otol", str(self.folder / "otol"),
                   *(["--overlay", str(self.overlay)] if overlay else [])]
        return subprocess.run(command, env=self.env(STUB_FULL=str(self.folder / "full_True"), **more),
                              capture_output=True, text=True)

    def steps(self):
        """How many steps have been run by now."""
        return len(self.log.read_text().splitlines())


@pytest.fixture(scope="module")
def gate(tmp_path_factory, prov):
    """Arm A0 as a run that collects answers, its cases and the locked cache committed, and an arm with a divided genus
    that is judged."""
    g = Gate(tmp_path_factory.mktemp("gate"))
    full_run(g.folder / "a0", g.start, False)
    done = g.run("run_experiments.sh", g.folder / "a0", "collect", env=g.env())
    assert done.returncode == 0, done.stderr
    assert prov.verify(g.folder / "a0") is None
    pinned = g.folder / "pinned"
    pinned.mkdir()
    (pinned / "cache.sha256").write_text(f"{prov.sha(g.cache)}  locked.json\n")
    prov.dump(pinned / "release_gate.json", prov.cohort(g.folder / "a0/exp"))
    commit(pinned)
    done = g.full(g.folder / "arm")
    assert done.returncode == 0, done.stderr
    for script, args in (("run_experiments.sh", ["judged"]), ("run_downstream.sh", [])):
        done = g.run(script, g.folder / "arm", *args, env=g.judging())
        assert done.returncode == 0, done.stderr
    return g


def commit(folder):
    who = ["-c", "user.name=test", "-c", "user.email=test@example.org", "-c", "commit.gpgsign=false"]
    for command in (["init", "-q"], ["add", "."], ["commit", "-qm", "pins"]):
        subprocess.run(["git", *who, *command], cwd=folder, check=True)


@pytest.fixture
def arm(gate, tmp_path):
    """A copy of the judged arm. What the scripts record holds no folder, except in the commands."""
    shutil.copytree(gate.folder / "arm", tmp_path / "arm", ignore=shutil.ignore_patterns("src", "workflow", "config"))
    return tmp_path / "arm"


def test_a_judged_run_of_the_scripts_fits_together(gate, prov):
    judged = prov.verify(gate.folder / "arm")
    assert judged["trial"] is True and judged["cache"] == prov.sha(gate.cache)
    exp = gate.folder / "arm/exp"
    assert all(prov.read_record(p)["cache_only"] for p in exp.rglob("inputs.json"))
    # the arm that divides genera has the errors and the dropped genera of A0
    assert prov.cohort(exp) == prov.cohort(gate.folder / "a0/exp")
    assert "G005~2" in (exp / "default_clean/genera.tsv").read_text()
    assert "~" not in (exp / "legacy_clean/genera.tsv").read_text()


def test_only_what_changed_is_made_again(gate, prov):
    bench, before = gate.folder / "arm", gate.steps()
    for script, args in (("run_experiments.sh", ["judged"]), ("run_downstream.sh", [])):
        assert gate.run(script, bench, *args, env=gate.judging()).returncode == 0
    assert gate.steps() == before
    (bench / "exp/noise/s1/default/backbone.tre").write_text("(other);")  # changed by hand
    with pytest.raises(prov.Refused, match="noise/s1/default was changed after it was made"):
        prov.verify(bench)
    assert gate.run("run_experiments.sh", bench, "judged", env=gate.judging()).returncode == 0
    assert gate.steps() == before + 1
    prov.verify(bench)


def test_a_run_from_other_answers_or_another_configuration_is_made_again(gate, prov, tmp_path):
    """Results of an earlier run under the same names are no longer used: a new answer, and another overlay."""
    bench = tmp_path / "a0"
    shutil.copytree(gate.folder / "a0", bench)
    answers = json.loads(gate.start.read_text())
    (tmp_path / "more.json").write_text(json.dumps({**answers, "mrca:9": {"v": 2, "age": 1.0}}))
    assert gate.run("run_experiments.sh", bench, env=gate.env()).returncode == 0  # the commands name the folder
    before = gate.steps()
    done = gate.run("run_experiments.sh", bench, env=gate.env(BENCH_CACHE=str(tmp_path / "more.json")))
    assert done.returncode == 0, done.stderr
    log = gate.log.read_text().splitlines()[before:]
    assert sum("backbone.py" in x for x in log) == 60 and not any("screen.py" in x for x in log)
    prov.verify(bench)
    (tmp_path / "off.yaml").write_text("backbone_build: {}\n")
    before = gate.steps()
    genera = str(bench / "exp/default_clean/genera.tsv")
    shutil.copy(genera, tmp_path / "genera.tsv")
    done = gate.run("run_experiments.sh", bench, env=gate.env(
        BENCH_CACHE=str(tmp_path / "more.json"), ARM_OVERLAY=str(tmp_path / "off.yaml"),
        A0_GENERA=str(tmp_path / "genera.tsv")))
    assert done.returncode == 0, done.stderr
    log = gate.log.read_text().splitlines()[before:]
    assert log and not any("legacy.yaml" in x for x in log)  # the default arm only


def test_an_answer_that_is_not_in_the_locked_cache_stops_a_judged_run(gate, tmp_path):
    assert gate.full(tmp_path / "arm").returncode == 0
    done = gate.run("run_experiments.sh", tmp_path / "arm", "judged", env=gate.judging(STUB_ASKS="mrca:unknown"))
    assert done.returncode and "default_clean" in (tmp_path / "arm/exp/failed.txt").read_text()


def test_collecting_and_judging_do_not_share_a_folder(gate, tmp_path):
    bench = tmp_path / "a0"
    assert gate.full(bench).returncode == 0
    shutil.copytree(gate.folder / "a0/exp", bench / "exp")
    done = gate.run("run_experiments.sh", bench, "judged", env=gate.judging())
    assert done.returncode and "holds results that were not made to be judged" in done.stderr
    done = gate.run("run_experiments.sh", gate.folder / "arm", env=gate.env())
    assert done.returncode and "holds a judged run" in done.stderr
    done = gate.run("run_experiments.sh", tmp_path / "new", env=gate.env(ARM_OVERLAY=str(gate.overlay)))
    assert done.returncode and "needs A0_GENERA" in done.stderr


def change_record(path, **new):
    path.write_text(json.dumps({**json.loads(path.read_text()), **new}))


@pytest.mark.parametrize("damage, message", [
    ("network", "could ask the network"), ("noise", "changed after it was made|does not follow from"),
    ("consistent noise", "does not follow from the locked cache"), ("start", "is not the locked cache"),
    ("code", "the code is not that"), ("overlay", "configuration of the arm"), ("cohort", "not the committed ones"),
    ("taxonomy", "inject/s2 was changed after it was made"),
    ("placements", "full run in .* was changed after"), ("another full run", "not the one with which"),
    ("memory", "full run in .* was changed after"), ("legacy full run", "full run of legacy or tests.txt changed"),
    ("tests", "full run of legacy or tests.txt changed"), ("open tree", "other files of Open Tree"),
    ("half", "units_legacy|sub/s1")])
def test_a_judged_run_that_was_changed_is_refused(arm, prov, damage, message):
    exp = arm / "exp"
    if damage == "network":
        change_record(exp / "sub/s3/default/inputs.json", cache_only=False)
    elif damage == "noise":
        (exp / "noise/s2/cache.json").write_text((exp / "union_cache.json").read_text())
    elif damage == "consistent noise":  # another perturbation, with every record made to agree
        old = prov.content(exp / "noise/s2/cache.json")
        cache = prov.load_cache(exp / "noise/s2/cache.json")
        cache["mrca:1"]["age"] *= 2
        (exp / "noise/s2/cache.json").write_text(json.dumps(cache))
        new = {"cache.json": prov.sha(exp / "noise/s2/cache.json")}
        change_record(exp / "noise/s2/inputs.json", outputs=new)
        for a in ("legacy", "default"):
            record = exp / f"noise/s2/{a}/inputs.json"
            inputs = prov.read_record(record)["inputs"]
            assert inputs["cache"] == old
            change_record(record, inputs={**inputs, "cache": prov.content(cache)})
    elif damage == "start":
        opened = prov.read_record(exp / "judged.json")
        prov.dump(exp / "judged.json", {**opened, "cache_content": "0"})
    elif damage in ("code", "overlay"):
        change_record(exp / "judged.json", **{damage: "0"})
    elif damage == "cohort":
        opened = prov.read_record(exp / "judged.json")
        prov.dump(exp / "judged.json", {**opened, "cohort": {**opened["cohort"], "sub/s1": "0"}})
    elif damage in ("placements", "memory", "legacy full run", "tests"):
        path = {"memory": "branch_run.json", "placements": "branch/results/iberia/units_placed.tsv",
                "tests": "tests.txt",
                "legacy full run": "main/results/iberia/units/screened.tsv"}[damage]
        (arm / path).write_text("changed")
    elif damage == "another full run":
        change_record(arm / "branch_inputs.json", note="made again")
    elif damage == "open tree":
        record = prov.read_record(arm / "branch_inputs.json")
        change_record(arm / "branch_inputs.json", inputs={**record["inputs"], "synthesis": "0"})
        change_record(exp / "judged.json", full_run=prov.sha(arm / "branch_inputs.json"))
    elif damage == "taxonomy":
        shutil.copy(exp / "inject/s1/taxonomy.tsv", exp / "inject/s2/taxonomy.tsv")
    elif damage == "half":
        shutil.copytree(exp / "sub/s2/units", exp / "sub/s1/units", dirs_exist_ok=True)
    with pytest.raises(prov.Refused, match=message):
        prov.verify(arm)


@pytest.fixture(scope="module")
def opened(gate, tmp_path_factory):
    """A full run as a judged one needs it."""
    bench = tmp_path_factory.mktemp("opened") / "bench"
    assert gate.full(bench).returncode == 0
    return bench


def test_the_full_run_starts_anew_and_asks_nothing(gate, prov, opened, tmp_path):
    record = prov.read_record(opened / "branch_inputs.json")
    assert record["cache_only"] and record["inputs"]["cache"] == prov.content(gate.cache)
    assert json.loads((opened / "branch_run.json").read_text())["returncode"] == 0
    done = gate.full(opened)
    assert done.returncode and "is there already" in done.stderr
    done = gate.full(tmp_path / "bench", cache=gate.start, STUB_ASKS="mrca:new")  # not in the cache it starts from
    assert done.returncode and not (tmp_path / "bench/branch_inputs.json").exists()


def test_the_cases_come_from_a_run_marked_as_collecting(gate, tmp_path):
    def cohort(exp):
        return subprocess.run([sys.executable, str(BENCH / "provenance.py"), "cohort", str(exp),
                               str(tmp_path / "cases.json")], env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
                              capture_output=True, text=True)

    assert cohort(gate.folder / "a0/exp").returncode == 0 and (tmp_path / "cases.json").exists()
    assert "collect" in cohort(gate.folder / "arm/exp").stderr


@pytest.mark.parametrize("damage, message", [
    ("none", None), ("uncommitted", "is not committed"), ("no cases", "release_gate.json is missing"),
    ("cache", "is not the pinned cache"), ("lost answer", "lost or changed 1 answers"),
    ("start", "is not the starting cache of GATE.md"), ("genera", "from which the committed errors were drawn"),
    ("other start", "did not start from the locked cache"), ("no record", "nothing shows what the full run started"),
    ("network", "could ask the network"), ("other code", "made with other code"),
    ("other overlay", "another configuration"), ("other command", "another configuration"),
    ("other records", "not made from the committed records"), ("end cache", "changed after it was made"),
    ("used folder", "holds results that were not made")])
def test_opening_a_judged_run(gate, opened, prov, tmp_path, monkeypatch, damage, message):
    monkeypatch.setenv("TG_TRIAL", "1")
    pinned, run = tmp_path / "pinned", tmp_path / "bench/branch"
    shutil.copytree(gate.folder / "pinned", pinned)
    shutil.copytree(opened, tmp_path / "bench", symlinks=True)
    record = tmp_path / "bench/branch_inputs.json"
    given = {"exp": tmp_path / "bench/exp", "repo": ROOT, "full_run": run, "cache": gate.cache, "start": gate.start,
             "pinned": pinned, "genera": gate.folder / "a0/exp/default_clean/genera.tsv", "overlay": gate.overlay}
    if damage == "uncommitted":
        given["cache"] = gate.start
        (pinned / "cache.sha256").write_text(prov.sha(gate.start))
    elif damage == "no cases":
        (pinned / "release_gate.json").unlink()
    elif damage == "cache":
        given["cache"] = gate.start
    elif damage == "lost answer":
        given["start"] = tmp_path / "start.json"
        given["start"].write_text(json.dumps({**json.loads(gate.start.read_text()), "mrca:1": {"v": 2, "age": 1}}))
    elif damage == "start":
        monkeypatch.delenv("TG_TRIAL")
    elif damage == "genera":
        given["genera"] = gate.folder / "arm/exp/default_clean/genera.tsv"
    elif damage == "other start":  # it collected the last answer, and so ended with exactly the locked cache
        shutil.rmtree(tmp_path / "bench")
        checkout(run)
        resources = run / "resources"
        resources.mkdir()
        shutil.copy(gate.start, resources / "api_cache.json")
        start = prov.content(gate.start)
        env = gate.env(STUB_FULL=str(gate.folder / "full_True"), STUB_ASKS="mrca:new")
        subprocess.run(["snakemake"], cwd=run, env=env, check=True)
        (tmp_path / "bench/branch_run.json").write_text("{}")
        assert prov.content(resources / "api_cache.json") == prov.content(gate.cache)
        with pytest.raises(prov.Refused, match="nothing shows what the full run started from"):
            prov.judge(SimpleNamespace(**given))
        old = prov.read_record(opened / "branch_inputs.json")
        prov.dump(record, {**old, "inputs": {**old["inputs"], "cache": start}, "outputs": prov.left_by(run)})
    elif damage == "no record":
        record.unlink()
    elif damage == "network":
        change_record(record, cache_only=False)
    elif damage == "other code":
        change_record(record, code="0")
    elif damage == "other overlay":
        given["overlay"] = tmp_path / "other.yaml"
        given["overlay"].write_text("{}")
    elif damage == "other command":
        change_record(record, command=["snakemake", "--config", "x=1", "--configfile", "config/config.yaml", "arm"])
    elif damage == "other records":
        with gzip.open(run / "data/iberia/records.tsv.gz", "wt") as handle:
            handle.write("others\n")
    elif damage == "end cache":
        shutil.copy(gate.start, run / "resources/api_cache.json")
    elif damage == "used folder":
        given["exp"].mkdir()
        (given["exp"] / "default_clean").mkdir()
    if message is None:
        assert prov.judge(SimpleNamespace(**given)) == 0
        assert prov.judge(SimpleNamespace(**given)) == 0  # resumed
        gate_cache = prov.read_record(given["exp"] / "judged.json")
        assert gate_cache["trial"] is True and gate_cache["cache"] == prov.sha(gate.cache)
        return
    with pytest.raises(prov.Refused, match=message):
        prov.judge(SimpleNamespace(**given))


def test_cores_are_no_reason_to_make_a_result_again(prov):
    command = ["python", "x.py", "--threads", "8", "--set", "a=1", "--jobs", "2"]
    assert prov.without_cores(command) == ["python", "x.py", "--set", "a=1"]


def test_no_step_that_makes_a_result_uses_a_script_left_out_of_the_code(prov):
    """A change in the scripts that only read results rebuilds nothing, so no other script may import them."""
    readers = {name.removesuffix(".py") for name in prov.READERS}
    scripts = "".join((BENCH / name).read_text() for name in ("run_experiments.sh", "run_downstream.sh"))
    steps = [p for p in BENCH.glob("*.py") if f"$H/{p.name}" in scripts]
    assert len(steps) == 9 and not {p.name for p in steps} & set(prov.READERS)
    for path in steps:
        used = {n for line in path.read_text().splitlines() for n in line.replace(",", " ").split()
                if line.lstrip().startswith(("import ", "from "))}
        assert not used & readers, path.name


def test_the_pinned_start_is_the_one_in_the_rules(prov):
    assert prov.START in (ROOT / "data/gates/gate-1b/GATE.md").read_text()
