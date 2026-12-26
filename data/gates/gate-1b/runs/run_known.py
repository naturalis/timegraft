"""Run a known-answer test of Gate 1b (rule 5 of GATE.md) in three separate stages.

    python run_known.py {151,199} prepare --a0 A0 --otol OTOL --work WORK
    python run_known.py {151,199} collect --work WORK --cache CACHE
    python run_known.py {151,199} judge   --work WORK --cache LOCKED_CACHE --start GATE_1_CACHE [--jobs 4]

``prepare`` draws the cases and writes them to ``WORK/cohort``, with ``WORK/cohort.json``: the draws, and the checksum
of every input and of every file made from it. A0 is the output folder of arm A0 (``units/`` and ``backbone/``).
``collect`` lets TimeTree and ChecklistBank answer what the cache lacks. It builds the backbones one after another on
one growing cache, so that nothing is asked twice, and writes ``WORK/locked_cache.json``. It scores nothing, and what
it builds is never judged.
``judge`` builds everything again from the locked cache alone (``TIMEGRAFT_CACHE_ONLY``: a missing answer stops it) and
scores it. It refuses to start unless ``pinned/known_<test>.json`` (a copy of ``cohort.json``) and
``pinned/cache.sha256`` are committed and fit the files, and the code is that of the cohort. A backbone of an earlier
call is only used again if it was made from exactly the same inputs. ``--start`` is the cache the Gate 1 tree sets
started from (``START``): the locked cache has to hold all its answers, unchanged.

``prepare --trial`` allows other numbers of seeds and other settings, for tests of these scripts. The verdict of a trial
says so and never counts as a pass.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
BENCH = REPO / "data/iberia/consistency/benchmark"
sys.path[:0] = [str(HERE), str(REPO / "src"), str(BENCH)]

import collapse  # noqa: E402
import known_151  # noqa: E402
import score_known_199  # noqa: E402
from merge_caches import load, merge  # noqa: E402

SEEDS = {"151": known_151.SEEDS, "199": score_known_199.SEEDS}
SHARE = 0.2
START = "a5a045c2b061fc58ec26464706c56fa3a3acd3726ca5dd8d7f0132c43c35b556"  # the starting cache that GATE.md declares
OUTPUTS = ("backbone.tre", "node_ages.tsv", "genera.tsv", "metadata.json")  # what is scored
# what has to be the same when the cases are drawn and when they are judged
CODE = ("src", "workflow", "config", "data/gates/gate-1b/runs", *(
    f"data/iberia/consistency/benchmark/{name}.py" for name in ("backbone", "graft_inputs", "merge_caches")))
# the look-up of names and re-anchoring are off in all backbones of the test of #151, the true one included
NAMES_OFF = {"col.enabled": "false", "concordance.enabled": "false", "reanchor.mode": "off"}


def sha(path: Path) -> str:
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(REPO), *args], check=True, capture_output=True, text=True).stdout.strip()


def code() -> dict[str, str]:
    """The commit, and the git object of everything in ``CODE``; ``changed`` lists what is not committed."""
    out = {name: git("rev-parse", f"HEAD:{name}") for name in CODE}
    return {**out, "commit": git("rev-parse", "HEAD"),
            "changed": git("status", "--porcelain", "--", *CODE)}


def inputs(a0: Path, otol: Path) -> dict[str, Path]:
    synth, annotations, taxonomy, _ = known_151.otol_files(otol)
    return {"records": a0 / "units/filtered.tsv", "representatives": a0 / "units/representatives.tsv",
            "screened": a0 / "units/screened.tsv", "genera": a0 / "backbone/genera.tsv",
            "node_ages": a0 / "backbone/node_ages.tsv", "backbone": a0 / "backbone/backbone.tre",
            "metadata": a0 / "backbone/metadata.json", "synthesis": synth, "annotations": annotations,
            "taxonomy": taxonomy}


def dump(path: Path, content) -> None:
    path.write_text(json.dumps(content, indent=1, sort_keys=True) + "\n")


def prepare(args) -> int:
    trial = args.trial
    seeds, share = args.seeds or SEEDS[args.test], args.share or SHARE
    if not trial and (seeds != SEEDS[args.test] or share != SHARE or args.set):
        raise SystemExit("other seeds, shares or settings than those of GATE.md need --trial")
    state = code()
    if state["changed"] and not trial:
        raise SystemExit(f"uncommitted changes:\n{state['changed']}")
    a0, otol, work = args.a0.resolve(), args.otol.resolve(), args.work.resolve()
    if (work / "cohort").exists():
        raise SystemExit(f"{work}/cohort exists; a new cohort needs a new folder")
    found = inputs(a0, otol)
    if args.test == "151":
        draws = known_151.make(a0, otol, work / "cohort", seeds)
    else:
        draws = collapse.make(a0 / "backbone", found["synthesis"], work / "cohort", seeds, share)
    files = {str(p.relative_to(work)): sha(p) for p in sorted((work / "cohort").rglob("*")) if p.is_file()}
    dump(work / "paths.json", {"a0": str(a0), "otol": str(otol)})
    dump(work / "cohort.json", {"test": args.test, "trial": trial, "seeds": seeds, "share": share, "set": args.set,
                                "code": state, "inputs": {k: sha(p) for k, p in found.items()}, "files": files,
                                "draws": draws})
    print(f"cohort {sha(work / 'cohort.json')}: commit {work}/cohort.json as "
          f"{HERE.parent.name}/pinned/known_{args.test}.json before anything is judged")
    return 0


class Cohort:
    """The cases drawn by ``prepare``; refuses files that are no longer what they were."""

    def __init__(self, test: str, work: Path):
        self.work = work.resolve()
        self.path = self.work / "cohort.json"
        self.content = json.loads(self.path.read_text())
        if self.content["test"] != test:
            raise SystemExit(f"{self.path} is a cohort of the test of #{self.content['test']}")
        paths = json.loads((self.work / "paths.json").read_text())
        self.test, self.a0, self.otol = test, Path(paths["a0"]), Path(paths["otol"])
        self.inputs = inputs(self.a0, self.otol)
        self.trial, self.seeds = self.content["trial"], range(1, self.content["seeds"] + 1)
        wrong = [k for k, p in self.inputs.items() if sha(p) != self.content["inputs"][k]]
        on_disk = {str(p.relative_to(self.work)) for p in (self.work / "cohort").rglob("*") if p.is_file()}
        wrong += sorted(on_disk ^ set(self.content["files"]))
        wrong += [f for f, s in self.content["files"].items() if f in on_disk and sha(self.work / f) != s]
        if wrong:
            raise SystemExit(f"not the files the cohort was made from: {', '.join(wrong[:5])}")

    def folder(self, seed: int) -> Path:
        return self.work / "cohort" / f"seed_{seed:02d}"

    def arms(self, out: Path) -> list[tuple[Path, dict]]:
        """The folder and the options of every backbone; for #151 the genera have to be divided in ``out`` first."""
        units, plan = self.a0 / "units", []

        def add(name, polytomies="off", graft_units="off", units=units, **files):
            settings = {"graft_units.mode": graft_units, "polytomies.taxonomy": polytomies,
                        **(NAMES_OFF if self.test == "151" else {})}
            sets = [f"backbone_build.{k}={v}" for k, v in settings.items()] + self.content["set"]
            plan.append((out / name, {"units": units, "set": sets, **files}))

        if self.test == "151":
            add("true")
        else:
            for mode in score_known_199.ARMS:
                add(f"true/{mode}", polytomies=mode)
        for seed in self.seeds:
            here, case = f"seed_{seed:02d}", self.folder(seed)
            if self.test == "151":
                split = out / here / "split"
                add(f"{here}/off", units=case / "merged", taxonomy=case / "taxonomy.tsv")
                add(f"{here}/on", graft_units="phylogeny", units=split, taxonomy=case / "taxonomy.tsv",
                    graft_units_table=split / "graft_units.tsv")
            else:
                for mode in score_known_199.ARMS:
                    add(f"{here}/{mode}", polytomies=mode, synth=case / "labelled_supertree.tre")
        return plan

    def divide(self, out: Path, threads: int) -> None:
        for seed in self.seeds if self.test == "151" else ():
            folder = out / f"seed_{seed:02d}/split"
            shutil.rmtree(folder, ignore_errors=True)
            known_151.split(self.folder(seed), folder, self.otol, threads)


def build(cohort: Cohort, out: Path, options: dict, cache: Path, cache_only: bool) -> None:
    command = [sys.executable, str(BENCH / "backbone.py"), "--repo", str(REPO), "--otol", str(cohort.otol), "--cache",
               str(cache), "--out", str(out), "--units", str(options["units"])]
    for name, flag in (("taxonomy", "--taxonomy"), ("synth", "--synth"), ("graft_units_table", "--graft-units")):
        command += [flag, str(options[name])] if name in options else []
    for item in options["set"]:
        command += ["--set", item]
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    env.pop("TIMEGRAFT_CACHE_ONLY", None)
    if cache_only:
        command.append("--offline")
        env["TIMEGRAFT_CACHE_ONLY"] = "1"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "run.log", "w") as log:
        failed = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    if failed or not (out / "seconds.txt").exists():
        raise SystemExit(f"failed: {out} (see run.log)")


def collect(args) -> int:
    cohort, out = Cohort(args.test, args.work), args.work.resolve() / "collect"
    out.mkdir(exist_ok=True)
    cache, start = out / "cache.json", load(args.cache)
    # an interrupted collection goes on from the answers it has
    cache.write_text(json.dumps(merge([args.cache, cache] if cache.exists() else [args.cache])))
    cohort.divide(out, args.jobs)
    for folder, options in cohort.arms(out):
        shutil.rmtree(folder, ignore_errors=True)
        print(folder.relative_to(out), flush=True)
        build(cohort, folder, options, cache, cache_only=False)
    merged = merge([args.cache, cache])  # stops if an answer was replaced
    target = cohort.work / "locked_cache.json"
    target.write_text(json.dumps(merged, sort_keys=True, separators=(",", ":")))
    dump(cohort.work / "collected.json", {"from": sha(args.cache), "to": sha(target), "code": code(),
                                          "cohort": sha(cohort.path), "added": len(merged) - len(start)})
    print(f"{len(merged) - len(start)} answers added; {target}: sha256 {sha(target)}\nNothing was scored. Commit the "
          f"checksum of the final cache as {HERE.parent.name}/pinned/cache.sha256")
    return 0


def check_pinned(cohort: Cohort, cache: Path, pinned: Path) -> str:
    """Refuse to judge anything but the committed cohort, cache and code; returns the checksum of the cache."""
    ours, locked = pinned / f"known_{cohort.test}.json", pinned / "cache.sha256"
    for path in (ours, locked):
        if not path.exists():
            raise SystemExit(f"{path} is missing: the cohort and the cache have to be pinned before anything is judged")
        if not cohort.trial:
            name = os.path.relpath(path.resolve(), REPO)
            known = subprocess.run(["git", "-C", str(REPO), "show", f"HEAD:{name}"], capture_output=True)
            if known.returncode or known.stdout != path.read_bytes():
                raise SystemExit(f"{name} is not committed")
    if ours.read_bytes() != cohort.path.read_bytes():
        raise SystemExit(f"{cohort.path} is not the pinned cohort {ours}")
    held = sha(cache)
    if locked.read_text().split()[:1] != [held]:
        raise SystemExit(f"{cache} is not the pinned cache: its sha256 is {held}")
    if not cohort.trial:
        now, then = code(), cohort.content["code"]
        if now["changed"]:
            raise SystemExit(f"uncommitted changes:\n{now['changed']}")
        if any(now[k] != then[k] for k in CODE):
            raise SystemExit(f"{', '.join(k for k in CODE if now[k] != then[k])} changed since the cohort was drawn")
        if cohort.content["seeds"] != SEEDS[cohort.test] or cohort.content["share"] != SHARE or cohort.content["set"]:
            raise SystemExit("the cohort is not the one that GATE.md declares")
    return held


def check_start(start: Path, cache: Path, trial: bool) -> None:
    """Refuse a locked cache that did not grow from the starting cache of GATE.md, or that changed an answer of it."""
    if not trial and sha(start) != START:
        raise SystemExit(f"{start} is not the starting cache of GATE.md: its sha256 is {sha(start)}")
    old, new = load(start), load(cache)
    wrong = [k for k, v in old.items() if k not in new or new[k] != v]
    if wrong:
        raise SystemExit(f"{cache} lost or changed {len(wrong)} answers of {start}, e.g. {wrong[0][:80]}")


def judged_build(cohort: Cohort, folder: Path, options: dict, cache: Path, held: str) -> None:
    files = {k: p for k, p in options.items() if k not in ("set", "units")}
    files |= {f"units/{n}": options["units"] / n for n in ("filtered.tsv", "representatives.tsv", "screened.tsv")}
    state = code()
    stamp = {"cohort": sha(cohort.path), "cache": held, "code": {k: state[k] for k in (*CODE, "changed")},
             "set": options["set"], "files": {k: sha(p) for k, p in files.items()}}
    made = folder / "provenance.json"
    if made.exists() and not state["changed"]:
        old = json.loads(made.read_text())
        found = {n: sha(folder / n) for n in OUTPUTS if (folder / n).exists()}
        if old["made_from"] == stamp and old["outputs"] == found:
            return
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    copy, answers = folder / "cache.json", load(cache)
    copy.write_text(json.dumps(answers))
    build(cohort, folder, options, copy, cache_only=True)
    if json.loads(copy.read_text()) != answers:
        raise SystemExit(f"{folder} changed its copy of the locked cache")
    copy.unlink()
    dump(made, {"made_from": stamp, "commit": state["commit"],
                "outputs": {n: sha(folder / n) for n in OUTPUTS}})  # last: a folder without it is not finished


def judge(args) -> int:
    work = args.work.resolve()
    verdict = work / f"known_{args.test}.json"
    for old in (verdict, *work.glob(f"known_{args.test}*.tsv")):
        old.unlink(missing_ok=True)
    cohort, out = Cohort(args.test, work), work / "judged"
    held = check_pinned(cohort, args.cache, args.pinned)
    check_start(args.start, args.cache, cohort.trial)
    cohort.divide(out, args.jobs)
    with ThreadPoolExecutor(args.jobs) as pool:
        for done in [pool.submit(judged_build, cohort, *arm, args.cache.resolve(), held) for arm in cohort.arms(out)]:
            done.result()
    if args.test == "151":
        result = known_151.score(work / "cohort", out, work, cohort.seeds)
    else:
        result = score_known_199.score_all(cohort.a0 / "backbone", work / "cohort", out, work, cohort.seeds,
                                           cohort.inputs["taxonomy"], cohort.trial)
    if cohort.trial:
        result["verdict"] = f"trial, not judged: {result['verdict']}"
    dump(verdict, {**result, "cohort": sha(cohort.path), "cache": held, "code": code()})
    print(verdict.read_text())
    return 0 if result["verdict"] == "pass" else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("test", choices=sorted(SEEDS))
    sub = ap.add_subparsers(dest="stage", required=True)
    step = sub.add_parser("prepare")
    step.add_argument("--a0", type=Path, required=True)
    step.add_argument("--otol", type=Path, required=True)
    step.add_argument("--trial", action="store_true")
    step.add_argument("--seeds", type=int)
    step.add_argument("--share", type=float)
    step.add_argument("--set", action="append", default=[])
    for name in ("collect", "judge"):
        step = sub.add_parser(name)
        step.add_argument("--cache", type=Path, required=True)
        step.add_argument("--jobs", type=int, default=4)
    step.add_argument("--start", type=Path, required=True)
    step.add_argument("--pinned", type=Path, default=HERE.parent / "pinned")
    for step in sub.choices.values():
        step.add_argument("--work", type=Path, required=True)
    args = ap.parse_args()
    return {"prepare": prepare, "collect": collect, "judge": judge}[args.stage](args)


if __name__ == "__main__":
    sys.exit(main())
