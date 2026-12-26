"""What every result of the release gate was made from, and whether it still is (#257).

    python provenance.py make RECORD --repo REPO [--units DIR | --raw-units DIR] [--otol DIR] [--backbone DIR]
                              [--input NAME=FILE ...]
                              [--cache FILE [--copy-cache]] [--output FILE ...] [--fresh] [--log FILE] -- COMMAND ...
    python provenance.py union CACHE CACHE OUT
    python provenance.py full RUN --cache FILE --otol DIR [--overlay FILE] [--cores N]
    python provenance.py judge EXP --repo REPO --full-run DIR --cache FILE --start FILE --pinned DIR --genera FILE
                               [--overlay FILE]
    python provenance.py cohort EXP OUT

``make`` runs COMMAND and then writes RECORD: the checksum of every input, the command, the code, whether only the
cache could answer (``TIMEGRAFT_CACHE_ONLY``), and the checksum of every output (relative to the folder of RECORD). If
RECORD is there and all of that is the same, the command is not run again. ``--fresh`` empties the folder first.
``--units`` (``--raw-units``: without an earlier screening), ``--otol`` and ``--backbone`` stand for the files in those
folders that a build can read. ``--cache`` is the cache a build starts from, compared by content; ``--copy-cache``
gives the build its own copy, ``cache.json``.

:func:`verify` is what ``evaluate.py`` calls. It knows what each result of ``run_experiments.sh`` and
``run_downstream.sh`` has to be made from, and refuses a benchmark in which any was made from something else.

``full`` makes the full run of an arm that is judged, in RUN (``BENCH/branch``, a new checkout): with ``snakemake``
under ``monitor.py``, on the records of the checkout, from a copy of the cache and without network access. It writes
``BENCH/branch_run.json``, as ``monitor.py`` does, and ``BENCH/branch_inputs.json``: what the run started from and the
checksums of all it left. An interrupted run cannot be resumed, as its time and memory would not be those of the run.

``judge`` opens the folder of a judged run (``run_experiments.sh ... judged``): everything in it is made from one
locked cache, whose checksum is committed in the folder ``--pinned`` and which holds every answer of the starting cache
of Gate 1b. The full run has to be one of ``full`` from that cache. The folder has to be new, or opened before with the
same cache, code, full runs and cases. ``cohort`` writes the cases
of the gate (which genera get an injected error or are dropped) to be committed there as ``release_gate.json``.
"""

import argparse
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORD = "inputs.json"
COLLECTING = "collecting.json"  # marks the exp/ of a run that collects answers for Gate 1b
UNITS = ("representatives.tsv", "filtered.tsv", "screened.tsv", "graft_units.tsv", "graft_unit_members.tsv",
         "screened_representatives.tsv", "screened_unassigned.tsv", "unassigned.tsv")
OTOL = {"taxonomy": "ott3.7.3/taxonomy.tsv", "synthesis": "opentree16.1/labelled_supertree.tre",
        "annotations": "opentree16.1/annotations.json"}
BACKBONE = ("backbone.tre", "crown_ages.tsv")
BUILT = ("backbone.tre", "node_ages.tsv", "genera.tsv", "crown_ages.tsv", "concordance.tsv", "metadata.json",
         "cache.json", "seconds.txt")
CARRIED = ("provenance.tsv", "grafted.tre", "timegraft.tre", "units/representatives.tsv", "seconds.txt")
SCREENED = ("screened.tsv", "screened_representatives.tsv", "screened_unassigned.tsv", "seconds.txt")
ABLATIONS = {"identifiers_from_ott": ["backbone_build.col.join=ott"],
             "no_reanchoring": ["backbone_build.reanchor.mode=report"],
             "mrca_anchoring": ["backbone_build.anchoring.rule=mrca", "backbone_build.anchoring.prefer_sampled=false"],
             "precedence_ages": ["backbone_build.ages.method=precedence"],
             "global_crowns": ["backbone_build.crown_query.basis=global"]}
# scripts of this folder that only read results: a change in them is no reason to build everything again
READERS = ("evaluate.py", "evaluate_injection.py", "evaluate_lineage_alone.py", "benchlib.py", "graft_pairs.py",
           "compare_backbones.py", "monitor.py")
CORES = ("--threads", "--jobs", "--cores")
SEEDS, DOWN_SEEDS = (1, 2, 3, 4, 5), (1, 2)
INJECTIONS = {"inject": "merge", "inject_name": "name", "inject_own": "own"}
NO_REQUERY = "backbone_build.ages.requery.mode=off"
# the cache the Gate 1 tree sets started from, as data/gates/gate-1b/GATE.md declares it
START = "a5a045c2b061fc58ec26464706c56fa3a3acd3726ca5dd8d7f0132c43c35b556"
TRIAL = "TG_TRIAL"  # for the tests only: another starting cache and uncommitted code, in a run that never counts


def sha(path):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def load_cache(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as handle:
        return json.load(handle)


def content(cache):
    """The checksum of a cache's answers, whatever their order in the file."""
    cache = cache if isinstance(cache, dict) else load_cache(cache)
    return hashlib.sha256(json.dumps(cache, sort_keys=True).encode()).hexdigest()


def code_of(repo):
    """The checksum of the code and settings a result depends on: the pipeline in ``repo``, and this folder's."""
    files = [p for name in ("src", "workflow", "config") for p in sorted(Path(repo, name).rglob("*"))
             if p.suffix in (".py", ".smk", ".yaml") or p.name == "Snakefile"]
    files += [p for p in sorted(HERE.iterdir()) if p.suffix in (".py", ".sh", ".yaml") and p.name not in READERS]
    digest = hashlib.sha256()
    for path in files:
        digest.update(f"{path.name}\0{sha(path)}\n".encode())
    return digest.hexdigest()


def unit_files(folder):
    return {f"units/{name}": Path(folder) / name for name in UNITS if (Path(folder) / name).exists()}


def raw_units(folder):
    """What screening and the division of genera read: the units without the tables of an earlier screening."""
    return {k: p for k, p in unit_files(folder).items() if not p.name.startswith("screened")}


def read_record(path):
    return json.loads(Path(path).read_text())


def dump(path, value):
    partial = Path(f"{path}.tmp")
    partial.write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")
    partial.replace(path)


def without_cores(command):
    """The command without what only says how many cores it may use."""
    return [x for i, x in enumerate(command)
            if x not in CORES and (i == 0 or command[i - 1] not in CORES)]


def outputs_of(folder, names):
    return {n: sha(Path(folder) / n) if (Path(folder) / n).exists() else None for n in names}


def make(args):
    record, folder = Path(args.record), Path(args.record).parent
    inputs = {**(unit_files(args.units) if args.units else {}),
              **(raw_units(args.raw_units) if args.raw_units else {}),
              **({k: Path(args.otol) / p for k, p in OTOL.items()} if args.otol else {}),
              **({f"backbone/{n}": Path(args.backbone) / n for n in BACKBONE} if args.backbone else {}),
              **dict(item.split("=", 1) for item in args.input)}
    stamp = {"inputs": {k: sha(p) for k, p in inputs.items()}, "command": without_cores(args.command),
             "code": code_of(args.repo), "cache_only": os.environ.get("TIMEGRAFT_CACHE_ONLY", "") not in ("", "0")}
    if args.cache:
        stamp["inputs"]["cache"] = content(args.cache)
    if record.exists():
        old = read_record(record)
        if {k: old.get(k) for k in stamp} == stamp and old["outputs"] == outputs_of(folder, args.output):
            return 0
        record.unlink()
    if args.fresh:
        shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True, exist_ok=True)
    if args.copy_cache:
        shutil.copyfile(args.cache, folder / "cache.json")
    with open(args.log, "w") if args.log else tempfile.TemporaryFile("w+") as log:
        code = subprocess.run(args.command, stdout=log if args.log else None,
                              stderr=subprocess.STDOUT if args.log else None).returncode
    missing = [n for n in args.output if not (folder / n).exists()]
    if code or missing:
        print(f"failed ({code}): {' '.join(args.command)}{f'; not written: {missing}' if missing else ''}",
              file=sys.stderr)
        if args.fresh:
            shutil.rmtree(folder, ignore_errors=True)
        return code or 1
    dump(record, {**stamp, "outputs": outputs_of(folder, args.output)})
    return 0


# The full run of an arm -------------------------------------------------------------------------------------------
def tree(folder):
    """The checksum of all files in a folder, with their names; None if it is not there."""
    folder = Path(folder)
    if not folder.is_dir():
        return None
    digest = hashlib.sha256()
    for path in sorted(p for p in folder.rglob("*") if p.is_file()):
        digest.update(f"{path.relative_to(folder)}\0{sha(path)}\n".encode())
    return digest.hexdigest()


def left_by(run):
    """What the evaluation can read of a full run: its results, the times of its rules, and its time and memory."""
    run = Path(run)
    monitored = run.parent / f"{run.name}_run.json"
    return {"results": tree(run / "results/iberia"), "rules": tree(run / ".snakemake/metadata"),
            "monitor": sha(monitored) if monitored.exists() else None}


def snakemake(cores, overlay):
    return ["snakemake", "--cores", str(cores), "--configfile", "config/config.yaml", "config/iberia.yaml",
            *([str(Path(overlay).resolve())] if overlay else [])]


def records_of(run):
    """The checksum of the committed Iberian records of a checkout, unpacked."""
    with gzip.open(Path(run) / "data/iberia/records.tsv.gz") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def full(args):
    run = Path(args.run).resolve()
    record, monitored = (run.parent / f"{run.name}_{name}.json" for name in ("inputs", "run"))
    there = [p for p in (run / "results/iberia", run / ".snakemake/metadata", record, monitored) if p.exists()]
    if there:
        raise Refused(f"{there[0]} is there already: a run that is judged starts in a new checkout and a new folder")
    resources = run / "resources"
    (resources / "iberia").mkdir(parents=True, exist_ok=True)
    if not (resources / "otol").exists():
        (resources / "otol").symlink_to(Path(args.otol).resolve())
    with gzip.open(run / "data/iberia/records.tsv.gz") as src, open(resources / "iberia/records.tsv", "wb") as dst:
        shutil.copyfileobj(src, dst)
    (resources / "api_cache.json").write_text(json.dumps(load_cache(args.cache)))

    def inputs():
        return {"cache": content(resources / "api_cache.json"), "records": sha(resources / "iberia/records.tsv"),
                **{k: sha(resources / "otol" / p) for k, p in OTOL.items()},
                **({"overlay": sha(args.overlay)} if args.overlay else {})}

    before, code, command = inputs(), code_of(run), snakemake(args.cores, args.overlay)
    done = subprocess.run([sys.executable, str(HERE / "monitor.py"), str(monitored), *command], cwd=run,
                          env={**os.environ, "TIMEGRAFT_CACHE_ONLY": "1"}).returncode
    if done:
        print(f"the full run failed ({done}): {' '.join(command)}", file=sys.stderr)
        return done
    if inputs() != before or code_of(run) != code:
        raise Refused(f"the cache, another input or the code of {run} changed during the run")
    outputs = left_by(run)
    if None in outputs.values():
        raise Refused(f"the full run in {run} left no {', '.join(k for k, v in outputs.items() if v is None)}")
    dump(record, {"inputs": before, "command": without_cores(command), "code": code, "cache_only": True,
                  "outputs": outputs})
    return 0


def check_full(run, locked, code, overlay):
    """Refuse a full run that was not made by :func:`full` from the locked cache, or was changed since. Returns its
    record. ``overlay`` is the checksum of the configuration of the arm, or None."""
    run = Path(run).resolve()
    path = run.parent / f"{run.name}_inputs.json"
    if not path.exists():
        raise Refused(f"{path} is missing: nothing shows what the full run started from. Make it with "
                      f"provenance.py full")
    record = read_record(path)
    if record["inputs"]["cache"] != locked:
        raise Refused(f"the full run in {run} did not start from the locked cache")
    if record["cache_only"] is not True:
        raise Refused(f"the full run in {run} could ask the network; one that is judged may not")
    if record["code"] != code:
        raise Refused(f"the full run in {run} was made with other code")
    # the last item is the overlay, whose name says nothing and whose checksum is compared
    files = record["command"][len(without_cores(snakemake(1, None))):]
    if record["inputs"].get("overlay") != overlay or len(files) != (overlay is not None) \
            or record["command"][:len(record["command"]) - len(files)] != without_cores(snakemake(1, None)):
        raise Refused(f"the full run in {run} was made with another configuration than that of the arm")
    if record["inputs"]["records"] != records_of(run):
        raise Refused(f"the full run in {run} was not made from the committed records")
    if record["outputs"] != left_by(run) or content(run / "resources/api_cache.json") != locked:
        raise Refused(f"the full run in {run} was changed after it was made")
    return record


def reference(bench):
    """The full run of legacy and the result of the test suite, as they are when a judged run is opened."""
    tests = Path(bench) / "tests.txt"
    return {**left_by(Path(bench) / "main"), "tests": sha(tests) if tests.exists() else None}


# What each result has to be made from ----------------------------------------------------------------------------
class Refused(SystemExit):
    pass


def expected(bench):
    """Per record of a benchmark: (inputs by name, the ``--set`` options, outputs). An input is a file, a cache as
    ``("content", file)``, or the name of another record and its input, which has to be the same."""
    exp, full = Path(bench) / "exp", Path(bench) / "branch/results/iberia/units"
    divides = (full / "graft_units.tsv").exists()
    whole = exp / "whole_units" if divides else full
    clean = "default_clean/" + RECORD
    otol = {k: (clean, k) for k in OTOL}
    # the overlay of the default arm, if it has one, is the same in all its runs
    arm = {"overlay": (clean, "overlay")} if "overlay" in read_record(exp / clean)["inputs"] else {}
    old = {"overlay": HERE / "legacy.yaml"}
    start = ("content", exp / "start_cache.json")
    out = {}

    def add(name, inputs, sets=(), outputs=BUILT):
        out[f"{name}/{RECORD}"] = (inputs, list(sets), outputs)

    if divides:
        add("whole_units", unit_files(full), outputs=UNITS[:3])
    add("legacy_units", {**raw_units(whole), **old}, outputs=SCREENED)
    add("default_units_again", {**raw_units(full), **arm}, outputs=SCREENED)

    legacy = exp / "legacy_units"

    def files_of(folder):  # legacy has its own screening of the whole genera
        return unit_files(folder) | ({k: p for k, p in unit_files(whole).items() if k in (
            "units/representatives.tsv", "units/filtered.tsv")} if folder == legacy else {})

    def backbone(name, folder, cache=start, sets=(), **other):
        add(name, {**files_of(folder), **otol, "cache": cache, **(old if "legacy" in name else arm), **other}, sets)

    after = ("content", exp / "default_clean/cache.json")
    backbone("legacy_clean", legacy)
    backbone("default_clean", full)
    backbone("default_norequery", full, after, [NO_REQUERY])
    backbone("repro/again", full, after)
    backbone("repro/offline", full, after)
    for name, sets in ABLATIONS.items():
        if (exp / "ablate" / name).exists():
            backbone(f"ablate/{name}", full, sets=sets)
    out["union.json"] = ({"legacy": exp / "legacy_clean/cache.json", "default": exp / "default_clean/cache.json"}, [],
                         ("union_cache.json",))
    for s in SEEDS:
        for kind in INJECTIONS:
            here = exp / kind / f"s{s}"
            out[f"{kind}/s{s}/{RECORD}"] = ({**otol, "genera": (f"inject/s1/{RECORD}", "genera")}, [],
                                           ("manifest.tsv", "taxonomy.tsv"))
            if divides:
                out[f"{kind}/s{s}/units/divide.json"] = (
                    {**raw_units(whole), **otol, "taxonomy": here / "taxonomy.tsv", **arm}, [], UNITS[:2] + UNITS[3:5])
                out[f"{kind}/s{s}/units/screen.json"] = ({**raw_units(here / "units"), **arm}, [], SCREENED)
            backbone(f"{kind}/s{s}/legacy", legacy, taxonomy=here / "taxonomy.tsv")
            backbone(f"{kind}/s{s}/default", here / "units" if divides else full, taxonomy=here / "taxonomy.tsv")
        noise = ("content", exp / f"noise/s{s}/cache.json")
        out[f"noise/s{s}/{RECORD}"] = ({"cache": ("content", exp / "union_cache.json")}, [], ("cache.json",))
        backbone(f"noise/s{s}/legacy", legacy, noise)
        backbone(f"noise/s{s}/default", full, noise, [NO_REQUERY])
        half = exp / f"sub/s{s}"
        add(f"sub/s{s}/units", unit_files(full), outputs=(*UNITS[:5 if divides else 3], "genera.txt"))
        if divides:
            add(f"sub/s{s}/units_legacy", unit_files(half / "units"), outputs=UNITS[:3])
        backbone(f"sub/s{s}/legacy", half / ("units_legacy" if divides else "units"))
        backbone(f"sub/s{s}/default", half / "units")
    if (exp / "downstream").exists():
        def carried(name, source, folder, **other):
            files = {f"backbone/{n}": exp / source / n for n in BACKBONE}
            add(f"downstream/{name}", {**files_of(folder), **files, **(old if "legacy" in name else arm), **other},
                outputs=CARRIED)

        for a, folder in (("legacy", legacy), ("default", full)):
            carried(f"clean/{a}", f"{a}_clean", folder)
            for s in DOWN_SEEDS:
                injected = exp / f"inject/s{s}/units" if divides and a == "default" else folder
                carried(f"inject/s{s}/{a}", f"inject/s{s}/{a}", injected)
                carried(f"noise/s{s}/{a}", f"noise/s{s}/{a}", folder)
                carried(f"sub/s{s}/{a}", f"sub/s{s}/{a}", folder, genera=exp / f"sub/s{s}/units/genera.txt")
    return out


def drawn(genera, seed, share=0.5):
    """The genera, by their biological names, that ``subsample.py`` keeps."""
    genera = sorted(genera)
    return set(random.Random(int(seed)).sample(genera, round(share * len(genera))))


def seed_and_mode(command):
    """What a command of ``inject.py`` was asked for."""
    args = command[next(i for i, x in enumerate(command) if x.endswith("inject.py")) + 1:]
    return int(args[3]), args[7] if len(args) > 7 else "merge"


def verify(bench):
    """Refuse a benchmark with a result that is not what :func:`expected` says, or was not made with one code.
    Returns the content of ``exp/judged.json``, or None for a run that collects answers."""
    exp = Path(bench) / "exp"
    if not (exp / "default_clean" / RECORD).exists():
        raise Refused(f"{exp}/default_clean has no {RECORD}: run run_experiments.sh again, which records what every "
                      f"build was made from")
    want = expected(bench)
    absent = [name for name in want if not (exp / name).exists()]
    if absent:
        raise Refused(f"{len(absent)} results do not say what they were made from, e.g. {exp / absent[0]}")
    records = {name: read_record(exp / name) for name in want}
    judged = read_record(exp / "judged.json") if (exp / "judged.json").exists() else None
    code = records[f"default_clean/{RECORD}"]["code"]

    @lru_cache(None)
    def value(item):
        if isinstance(item, Path):
            return sha(item)
        where, what = item
        return content(what) if where == "content" else records[where]["inputs"][what]

    for name, (inputs, sets, outputs) in want.items():
        record, folder = records[name], (exp / name).parent
        now = {k: value(v) for k, v in inputs.items()}
        wrong = sorted(k for k in now.keys() | record["inputs"].keys() if now.get(k) != record["inputs"].get(k))
        if wrong:
            raise Refused(f"{folder} was not made from the {', '.join(wrong[:3])} it is compared with")
        if [record["command"][i + 1] for i, x in enumerate(record["command"]) if x == "--set"] != sets:
            raise Refused(f"{folder} was made with other settings than {sets or 'those of its arm'}")
        if record["code"] != code:
            raise Refused(f"{folder} was made with other code than default_clean")
        if record["outputs"] != outputs_of(folder, outputs):
            raise Refused(f"{folder} was changed after it was made")
        if judged and not record["cache_only"]:
            raise Refused(f"{folder} could ask the network; a judged run may not")
    for kind, mode in INJECTIONS.items():
        for s in SEEDS:
            if seed_and_mode(records[f"{kind}/s{s}/{RECORD}"]["command"]) != (s, mode):
                raise Refused(f"{exp / kind}/s{s} has the injected errors of another seed or kind")
    if judged:
        check_judged(exp, judged, records)
    return judged


def check_judged(exp, judged, records):
    """The run was judged from the locked cache, on the committed cases."""
    locked = judged["cache_content"]
    for name in ("start_cache.json", "legacy_clean/cache.json", "default_clean/cache.json", "union_cache.json"):
        if content(exp / name) != locked:
            raise Refused(f"{exp / name} is not the locked cache")
    if records[f"default_clean/{RECORD}"]["code"] != judged["code"]:
        raise Refused("the code is not that with which the judged run was opened")
    if records[f"default_clean/{RECORD}"]["inputs"].get("overlay") != judged["overlay"]:
        raise Refused("the configuration of the arm is not that with which the judged run was opened")
    record = check_full(exp.parent / "branch", locked, judged["code"], judged["overlay"])
    if sha(exp.parent / "branch_inputs.json") != judged["full_run"]:
        raise Refused("the full run is not the one with which the judged run was opened")
    if any(record["inputs"][k] != records[f"default_clean/{RECORD}"]["inputs"][k] for k in OTOL):
        raise Refused("the full run and the experiments were made with other files of Open Tree")
    if reference(exp.parent) != judged["reference"]:
        raise Refused("the full run of legacy or tests.txt changed after the judged run was opened")
    if cohort(exp) != judged["cohort"]:
        raise Refused("the genera with an injected error, or those dropped, are not the committed ones")
    with tempfile.TemporaryDirectory() as tmp:
        for s in SEEDS:  # the perturbed caches are the only others, and follow from the locked one
            subprocess.run([sys.executable, str(HERE / "perturb_cache.py"), str(exp / "union_cache.json"), str(s),
                            f"{tmp}/cache.json"], check=True, stdout=subprocess.DEVNULL)
            if content(f"{tmp}/cache.json") != content(exp / f"noise/s{s}/cache.json"):
                raise Refused(f"{exp}/noise/s{s}/cache.json does not follow from the locked cache")


def cohort(exp):
    """The cases of the gate: what the errors were drawn from, and the errors and dropped genera of every seed."""
    from timegraft.graftunits import genus_name

    def kept(s):
        names = (exp / f"sub/s{s}/units/genera.txt").read_text().split()
        return hashlib.sha256("\n".join(sorted({genus_name(g) for g in names})).encode()).hexdigest()

    return {"genera": read_record(exp / f"inject/s1/{RECORD}")["inputs"]["genera"],
            **{f"{kind}/s{s}/{name}": sha(exp / kind / f"s{s}" / name)
               for kind in INJECTIONS for s in SEEDS for name in ("manifest.tsv", "taxonomy.tsv")},
            **{f"sub/s{s}": kept(s) for s in SEEDS}}


# A judged run ----------------------------------------------------------------------------------------------------
def git(folder, *args):
    return subprocess.run(["git", "-C", str(folder), *args], capture_output=True, check=False)


def committed(path):
    """The content of a file that has to be committed as it is."""
    path = Path(path).resolve()
    if not path.exists():
        raise Refused(f"{path} is missing: it has to be committed before anything is judged")
    known = git(path.parent, "show", f"HEAD:./{path.name}")
    if known.returncode or known.stdout != path.read_bytes():
        raise Refused(f"{path} is not committed")
    return path.read_text()


def check_lineage(start, cache):
    """Refuse a locked cache that did not grow from the starting cache of GATE.md, or that changed an answer of it."""
    if not os.environ.get(TRIAL) and sha(start) != START:
        raise Refused(f"{start} is not the starting cache of GATE.md: its sha256 is {sha(start)}")
    old, new = load_cache(start), load_cache(cache)
    wrong = [k for k, v in old.items() if k not in new or new[k] != v]
    if wrong:
        raise Refused(f"{cache} lost or changed {len(wrong)} answers of {start}, e.g. {wrong[0][:80]}")


def judge(args):
    exp, pinned = Path(args.exp), Path(args.pinned)
    trial = bool(os.environ.get(TRIAL))
    if committed(pinned / "cache.sha256").split()[:1] != [sha(args.cache)]:
        raise Refused(f"{args.cache} is not the pinned cache: its sha256 is {sha(args.cache)}")
    cases = json.loads(committed(pinned / "release_gate.json"))
    if sha(args.genera) != cases["genera"]:
        raise Refused(f"{args.genera} is not the table of arm A0 from which the committed errors were drawn")
    check_lineage(args.start, args.cache)
    changed = b"".join(git(folder, "status", "--porcelain", "--", *names).stdout
                       for folder, names in ((args.repo, ("src", "workflow", "config")), (HERE, (".",))))
    if changed and not trial:
        raise Refused(f"uncommitted changes:\n{changed.decode()}")
    if Path(args.full_run).resolve() != (exp.parent / "branch").resolve():
        raise Refused(f"the full run that is evaluated is {exp.parent / 'branch'}, not {args.full_run}")
    overlay, code = sha(args.overlay) if args.overlay else None, code_of(args.repo)
    check_full(args.full_run, content(args.cache), code, overlay)
    stamp = {"trial": trial, "cache": sha(args.cache), "cache_content": content(args.cache), "start": sha(args.start),
             "full_run": sha(exp.parent / "branch_inputs.json"), "reference": reference(exp.parent),
             "code": code, "commit": git(args.repo, "rev-parse", "HEAD").stdout.decode().strip(),
             "overlay": overlay, "cohort": cases}
    opened = exp / "judged.json"
    if opened.exists():
        if {**read_record(opened), "commit": ""} != {**stamp, "commit": ""}:
            raise Refused(f"{exp} was opened for another cache, code, configuration, full run or cohort; "
                          f"use a new folder")
    elif exp.exists() and any(exp.iterdir()):
        raise Refused(f"{exp} holds results that were not made to be judged; use a new folder")
    exp.mkdir(parents=True, exist_ok=True)
    dump(opened, stamp)
    return 0


def main():
    argv, command = sys.argv[1:], []
    if "--" in argv:
        argv, command = argv[:argv.index("--")], argv[argv.index("--") + 1:]
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="step", required=True)
    step = sub.add_parser("make")
    step.add_argument("record")
    for name in ("repo", "units", "raw-units", "otol", "backbone", "cache", "log"):
        step.add_argument(f"--{name}", required=name == "repo")
    step.add_argument("--input", action="append", default=[])
    step.add_argument("--output", action="append", default=[])
    step.add_argument("--copy-cache", action="store_true")
    step.add_argument("--fresh", action="store_true")
    step = sub.add_parser("union")
    for name in ("a", "b", "out"):
        step.add_argument(name)
    step = sub.add_parser("judge")
    step.add_argument("exp")
    for name in ("repo", "full-run", "cache", "start", "pinned", "genera"):
        step.add_argument(f"--{name}", required=True)
    step.add_argument("--overlay")
    step = sub.add_parser("full")
    step.add_argument("run")
    step.add_argument("--cache", required=True)
    step.add_argument("--otol", required=True)
    step.add_argument("--overlay")
    step.add_argument("--cores", type=int, default=2)
    step = sub.add_parser("cohort")
    step.add_argument("exp", type=Path)
    step.add_argument("out")
    args = ap.parse_args(argv)
    if args.step == "make":
        args.command = command
        return make(args)
    if args.step == "union":
        Path(args.out).write_text(json.dumps({**load_cache(args.a), **load_cache(args.b)}))
        return 0
    if args.step == "full":
        return full(args)
    if args.step == "cohort":
        if not (args.exp / COLLECTING).exists():
            raise Refused(f"{args.exp} is not of a run with run_experiments.sh ... collect")
        dump(args.out, cohort(args.exp))
        return 0
    return judge(args)


if __name__ == "__main__":
    sys.exit(main())
