"""The stages of the known-answer tests of Gate 1b (run_known.py), run as programs with a stand-in for the network."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from test_known_151 import UID, data  # noqa: F401
from test_polytomies import TAXA
from timegraft.seqio import read_tsv, write_tsv

REPO = Path(__file__).parents[1]
RUNS = REPO / "data/gates/gate-1b/runs"
SCRIPT = RUNS / "run_known.py"
SETTINGS = ("col.enabled=false", "concordance.enabled=false", "reanchor.mode=off", "ages.node_check.mode=off",
            "crown_ages_from_timetree=false")
# imported by every python started with it on its path: TimeTree answers by genus, and every request is written down
NETWORK = '''
import io, json, os, re, urllib.request
AGES = json.loads(os.environ["FAKE_AGES"])

def urlopen(request, **_):
    url = request.full_url
    with open(os.environ["FAKE_LOG"], "a") as log:
        log.write(url + "\\n")
    ids = {int(i) for i in re.search(r"/mrca/id/([0-9+]+)", url).group(1).split("+")}
    genera = {i // 10 if i > 999 else i for i in ids}
    age = next((a for a, held in AGES if genera <= set(held)), 300.0)
    return io.BytesIO(json.dumps({"found_ids": sorted(ids), "precomputed_age": age}).encode())

urllib.request.urlopen = urlopen
'''


class Bench:
    """A test in a folder of its own."""

    def __init__(self, test, folder, ages):
        self.test, self.folder, self.work = test, folder, folder / "work"
        self.pinned, self.log, self.start = folder / "pinned", folder / "asked.txt", folder / "start.json"
        (folder / "network").mkdir()
        (folder / "network/sitecustomize.py").write_text(NETWORK)
        self.pinned.mkdir()
        self.start.write_text("{}")
        self.env = {**os.environ, "PYTHONPATH": str(folder / "network"), "FAKE_LOG": str(self.log),
                    "FAKE_AGES": json.dumps(ages)}

    def python(self, *args):
        self.log.write_text("")
        done = subprocess.run([sys.executable, *map(str, args)], env=self.env, capture_output=True, text=True)
        done.asked = self.log.read_text().splitlines()
        done.said = done.stdout + done.stderr
        return done

    def run(self, stage, *args):
        return self.python(SCRIPT, self.test, stage, "--work", self.work, *args)

    def prepare(self, *args):
        sets = [x for s in SETTINGS for x in ("--set", f"backbone_build.{s}")]
        done = self.run("prepare", "--a0", self.folder / "A0", "--otol", self.folder / "otol", "--trial", *sets, *args)
        assert not done.returncode, done.said

    def pin(self, cache=None):
        shutil.copy(self.work / "cohort.json", self.pinned / f"known_{self.test}.json")
        held = subprocess.run(["sha256sum", cache or self.work / "locked_cache.json"], capture_output=True, text=True)
        (self.pinned / "cache.sha256").write_text(held.stdout)

    def judge(self, cache=None, start=None):
        return self.run("judge", "--cache", cache or self.work / "locked_cache.json", "--pinned", self.pinned,
                        "--start", start or self.start)

    def verdict(self):
        path = self.work / f"known_{self.test}.json"
        return json.loads(path.read_text()) if path.exists() else None


@pytest.fixture
def bench_199(tmp_path):
    """Two families that are clades of the synthesis, and a polytomy at the root."""
    rows = []
    for line in TAXA.splitlines():
        head, rank = line.split("|")
        uid, parent, name = head.split(" ", 2)
        rows.append((uid, "" if parent == "0" else parent, name, rank))
        if rank == "genus":
            rows.append((uid + "0", uid, f"{name} one", "species"))
    uid = {r[2]: r[0] for r in rows if r[3] == "genus"}
    otol = tmp_path / "otol"
    (otol / "opentree16.1").mkdir(parents=True)
    (otol / "ott3.7.3").mkdir()
    (otol / "ott3.7.3/taxonomy.tsv").write_text(
        "uid\t|\tparent_uid\t|\tname\t|\trank\t|\tsourceinfo\t|\tuniqname\t|\tflags\t|\t\n"
        + "".join("\t|\t".join((*r, f"ncbi:{r[0]}", "", "")) + "\t|\t\n" for r in rows))
    tips = {g: f"(ott{u}0)ott{u}" for g, u in uid.items()}
    (otol / "opentree16.1/labelled_supertree.tre").write_text(
        "(({Aa},{Ab})ott10,({Ba},{Bb},{Bc},{Bd},{Be})ott20,{Ca},{Da})ott3;".format(**tips))
    (otol / "opentree16.1/annotations.json").write_text(
        json.dumps({"nodes": {n: {"supported_by": {"s": "x"}} for n in ("ott10", "ott20")}}))
    genera = [g for g in uid if g != "Be"]
    units = tmp_path / "A0/units"
    records = [dict(record_id=f"r{g}", unit_id=f"u{g}", genus=g, species=f"{g} one") for g in genera]
    write_tsv(units / "filtered.tsv", records, list(records[0]))
    write_tsv(units / "representatives.tsv", records, ["unit_id", "genus"])
    write_tsv(units / "screened.tsv", [], ["unit_id", "genus", "best_other_genus"])
    bench = Bench("199", tmp_path, [(50.0, [101, 102]), (120.0, [201, 202, 203, 204, 205])])
    sets = [x for s in SETTINGS for x in ("--set", f"backbone_build.{s}")]
    done = bench.python(REPO / "data/iberia/consistency/benchmark/backbone.py", "--repo", REPO, "--units", units,
                        "--otol", otol, "--cache", bench.start, "--out", tmp_path / "A0/backbone", *sets)
    assert not done.returncode, done.said
    return bench


def test_nothing_is_scored_before_the_cache_is_locked_and_nothing_online_is_judged(bench_199):
    bench = bench_199
    bench.prepare("--seeds", 1, "--share", 1.0)
    done = bench.run("collect", "--cache", bench.start)
    assert not done.returncode, done.said
    assert done.asked and len(done.asked) == len(set(done.asked))  # each question once
    assert bench.verdict() is None and not list(bench.work.glob("known_*"))
    start, locked = (json.loads(p.read_text()) for p in (bench.start, bench.work / "locked_cache.json"))
    assert start.items() <= locked.items()

    # the cohort and the cache have to be pinned, and to be the ones in use
    done = bench.judge()
    assert done.returncode and "have to be pinned" in done.said and bench.verdict() is None
    bench.pin(bench.start)
    done = bench.judge()
    assert done.returncode and "is not the pinned cache" in done.said and not (bench.work / "judged").exists()

    # a locked cache with another answer than the one it started from
    other = bench.folder / "other.json"
    other.write_text(json.dumps({k: {**v, "age": 1.0} for k, v in locked.items()}))
    bench.pin()
    done = bench.judge(start=other)
    assert done.returncode and "lost or changed" in done.said and bench.verdict() is None

    # what was built online is not judged, also not where it looks finished
    bench.pin()
    for tree in (bench.work / "collect").rglob("backbone.tre"):
        tree.write_text("(wrong);")
    done = bench.judge()
    assert done.returncode == 1 and not done.asked, done.said
    verdict = bench.verdict()
    assert verdict["verdict"].startswith("trial") and "inconclusive" in verdict["verdict"]  # one seed is not ten
    family = verdict["values"]["family"]
    assert all(r["verdict"].startswith("trial") for r in read_tsv(bench.work / "known_199.tsv"))
    assert (family["collapsed"], family["recovered_taxa"], family["share_compatible"]) == (2, 2, 1.0)
    assert family["seeds_better"] == 1 and family["off_mismatches"] == 0

    # a second call uses what is there, except what was changed or was made from something else
    outs = {name: bench.work / "judged/seed_01" / name for name in ("off", "family")}
    made = {name: out.joinpath("seconds.txt").stat().st_mtime_ns for name, out in outs.items()}
    (outs["family"] / "backbone.tre").write_text("(stale);")
    assert bench.judge().returncode == 1 and bench.verdict() == verdict
    assert outs["family"].joinpath("seconds.txt").stat().st_mtime_ns != made["family"]

    # one answer less stops it, and leaves no verdict of an earlier call
    fewer = bench.folder / "fewer.json"
    fewer.write_text(json.dumps({k: v for k, v in locked.items() if k in start}))
    bench.pin(fewer)
    done = bench.judge(fewer)
    assert done.returncode and "failed" in done.said and bench.verdict() is None and not done.asked
    assert any("CacheMiss" in p.read_text() for p in (bench.work / "judged").rglob("run.log"))

    # nor is a cohort that was touched after it was pinned
    with open(bench.work / "cohort/seed_01/collapsed.tsv", "a") as handle:
        handle.write("\n")
    bench.pin()
    done = bench.judge()
    assert done.returncode and "not the files the cohort was made from" in done.said


def test_a_judged_run_takes_the_declared_cohort_only(bench_199):
    bench = bench_199
    folders = ("--a0", bench.folder / "A0", "--otol", bench.folder / "otol")
    for change in (("--seeds", 9), ("--share", 0.3), ("--set", "backbone_build.context=Metazoa")):
        done = bench.run("prepare", *folders, *change)
        assert done.returncode and "need --trial" in done.said and not bench.work.exists()


@pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch not installed")
def test_two_genera_under_one_name(data):  # noqa: F811
    """The pairs of the made-up family: every genus back, the option on only where it is to be."""
    for name in ("node_ages.tsv", "backbone.tre", "metadata.json"):  # only the test of #199 reads them
        (data / "A0/backbone" / name).write_text("")
    clade = {g: f"(ott{u}0,ott{u}1)ott{u}" for g, u in UID.items()}
    (data / "otol/opentree16.1/labelled_supertree.tre").write_text(
        "((({Pa},{Ra},{Va})pr,({Qa},{Sa},{Wa})qs)pqrs,({Ta},{Ua})tu,{Za})ott3;".format(**clade))
    sides = [[UID[g] for g in genera] for genera in (("Pa", "Ra", "Va"), ("Qa", "Sa", "Wa"))]
    ages = [(40.0, sides[0]), (60.0, sides[1]), (90.0, sum(sides, []))]
    bench = Bench("151", data, ages)
    bench.prepare("--seeds", 1)
    done = bench.run("collect", "--cache", bench.start)
    assert not done.returncode, done.said
    assert bench.verdict() is None and len(done.asked) == len(set(done.asked))
    bench.pin()
    done = bench.judge()
    assert done.returncode == 1 and not done.asked, done.said
    row, = read_tsv(bench.work / "known_151_seeds.tsv")
    assert (row["pairs"], row["controls"], row["units"], row["recovered"]) == ("3", "1", "18", "18")
    assert (row["units_by_species"], row["recovered_by_neighbour"]) == ("12", "6")
    assert float(row["error_on"]) < 0.01 < 0.4 < float(row["error_off"])
    assert row["missing"] == row["not_in_backbone"] == row["controls_divided"] == row["clades_divided"] == "0"
    assert bench.verdict()["verdict"].startswith("trial") and "inconclusive" in bench.verdict()["verdict"]
    seed = bench.work / "judged/seed_01"
    settings = {a: json.loads((seed / a / "provenance.json").read_text())["made_from"]["set"] for a in ("off", "on")}
    assert "backbone_build.graft_units.mode=phylogeny" in settings["on"]
    assert "backbone_build.graft_units.mode=off" in settings["off"]


def test_the_judged_run_starts_from_the_cache_of_gate_1(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(RUNS))
    import run_known

    start, locked = tmp_path / "start.json", tmp_path / "locked.json"
    start.write_text('{"a": 1}')
    locked.write_text('{"a": 1, "b": 2}')
    with pytest.raises(SystemExit, match=r"not the starting cache of GATE\.md"):
        run_known.check_start(start, locked, trial=False)
    monkeypatch.setattr(run_known, "START", run_known.sha(start))
    run_known.check_start(start, locked, trial=False)
    monkeypatch.undo()
    assert run_known.START in (REPO / "data/gates/gate-1b/GATE.md").read_text()
