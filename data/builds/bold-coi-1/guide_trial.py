"""Every command of the guide to the preview, on the finished build and made-up samples (#265).

    python data/builds/bold-coi-1/guide_trial.py BUILD --otol FOLDER --records records.tsv --work FOLDER

From the root of a checkout. The commands are not copied here: they are the ``bash`` blocks of
``docs/technical/preview-guide.md`` itself, all but the first (logging in), with the open places filled in. They run in
WORK, a new folder, as a user would run them. BUILD is only read.

The samples are made up, from the seed: random BINs of the build, never those of the case study, whose barcodes are cut
to 313 bases and get no, few or many changes, and sequences that are of nothing. So all outcomes are meaningless, and are
no result about the tree. ``case/`` has five positions with three replicates, one of them sequenced twice.

Next to the guide it runs what the guide says in passing (five replicates first, a table of BINs, species names, that
earlier results are not overwritten) and checks

- that the runs with and without the affected genera give every ASV they share the same place, and have the samples that
  the tests of the criteria say they have;
- that the contrasts that ``timegraft.robustness`` tests are those of the two runs, computed again from their values;
- that the build is as it was: names, sizes and times of all its files.

It times a subtree of 300 BINs with 100 replicates (#163). Writes ``times.tsv`` (seconds, and the memory of the largest
process), ``checks.tsv`` and a log per step in WORK. Exit status 0 if every command ran and every check passed.
"""

import argparse
import csv
import gzip
import math
import os
import random
import re
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
GUIDE = REPO / "docs/technical/preview-guide.md"
POSITIONS = {-500: "upstream", 0: "farm", 100: "below", 500: "downstream", 2000: "downstream"}
LENGTH, SEED = 313, 265
MEASURES = {"mpd": 1, "faith_pd": 1, "unifrac_unweighted": 2, "unifrac_weighted": 2}
csv.field_size_limit(sys.maxsize)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write(path, columns, rows):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in [columns, *rows]))


def make_samples(build, work, rng, size):
    """The case, the taxa for a subtree and a table of BINs. ``size`` BINs of genus subtrees, and half as many placed."""
    placed = {r["unit_id"] for r in read(build / "units_placed.tsv") if r["status"] in ("placed", "genus_stem")}
    grafted = defaultdict(list)
    for r in read(build / "units/screened_representatives.tsv"):
        if r["unit_id"] not in placed:
            grafted[r["genus"]].append(r["unit_id"])
    in_tree = {r["genus"] for r in read(build / "provenance.tsv") if r["status"] in ("subtree", "single_unit")}
    genera = sorted(in_tree & grafted.keys())
    rng.shuffle(genera)
    chosen, used = [], []
    for genus in genera:                       # at most eight of a genus, so that there are many genera
        if len(chosen) >= size:
            break
        used.append(genus)
        chosen += rng.sample(sorted(grafted[genus]), min(8, len(grafted[genus])))
    others = rng.sample(sorted(placed), min(size // 2, len(placed)))
    wanted = {*chosen, *others}
    barcode, species = {}, {}
    for r in read(build / "units/filtered.tsv"):
        if r["unit_id"] in wanted:
            if r["unit_id"] not in barcode and len(r["sequence"]) >= LENGTH and not set(r["sequence"]) - set("ACGT"):
                barcode[r["unit_id"]] = r["sequence"][-LENGTH:]
            if r.get("species") and r["unit_id"] in chosen:
                species[r["unit_id"]] = r["species"]
    asvs = []
    for unit in [*chosen, *others]:
        if unit in barcode:
            text = list(barcode[unit])
            for at in rng.sample(range(LENGTH), rng.choice((0, 0, 1, 2, 25, 35))):
                text[at] = rng.choice(sorted(set("ACGT") - {text[at]}))
            asvs.append("".join(text))
    asvs = list(dict.fromkeys(asvs)) + ["".join(rng.choices("ACGT", k=LENGTH)) for _ in range(size // 20)]
    case = work / "mydata"
    case.mkdir()
    names = [f"asv_{i:05d}" for i in range(1, len(asvs) + 1)]
    (case / "asvs.fasta").write_text("".join(f">{n}\n{s}\n" for n, s in zip(names, asvs)))
    samples = [(f"s_{p}_{r}", site, p, r) for p, site in POSITIONS.items() for r in (1, 2, 3)]
    samples.append(("s_100_1_again", "below", 100, 1))
    write(case / "samples.tsv", ("sample", "site", "position", "replicate", "date", "marker", "primers", "batch"),
          [(*s, "2027-01-18", "COI", "made up", "pcr_1") for s in samples])
    reads = [(s[0], n, int(rng.lognormvariate(3, 1.5)) + 1) for s in samples for n in names if rng.random() < 0.3]
    write(case / "asv_table.tsv", ("sample", "asv_id", "reads"), reads)
    (work / "taxa.txt").write_text("\n".join([*rng.sample(chosen, min(300, len(chosen))), "Nosuchgenus"]) + "\n")
    (work / "names.txt").write_text("\n".join([*used[:5], *sorted(set(species.values()))[:20]]) + "\n")
    write(work / "bins.tsv", ("sample", "unit_id", "abundance"),
          [(s[0], u, 1) for s in samples[:3] for u in rng.sample(chosen, min(50, len(chosen)))])
    return {"asvs": len(asvs), "genera": len(used), "libraries": len(samples), "rows": len(reads)}


def blocks(build, otol):
    """The commands of the guide, filled in."""
    found = re.findall(r"^```bash\n(.*?)^```", GUIDE.read_text(), flags=re.S | re.M)
    if not found or "ssh" not in found[0]:
        raise SystemExit(f"{GUIDE}: the first block is not the one about logging in")
    fill = {"<Open Tree files of the build>": str(otol)}
    out = []
    for text in found[1:]:
        for place, value in fill.items():
            text = text.replace(place, f"'{value}'")
        if left := re.findall(r"<[^>\n]+>", text):
            raise SystemExit(f"{GUIDE}: not filled in: {left}")
        out.append(text)
    return out


def state(build):
    return {p: (s.st_size, s.st_mtime_ns) for p in build.rglob("*") if p.is_file() for s in [p.stat()]}


class Trial:
    def __init__(self, work, env):
        self.work, self.env, self.times, self.checks = work, env, [], []

    def run(self, name, text, expect=0):
        """A step in bash that stops at its first error, with the time of every command in its log."""
        print(f"{time.strftime('%H:%M:%S')} {name}", flush=True)
        start = time.monotonic()
        with open(self.work / f"{name}.log", "w") as log:
            process = subprocess.Popen(["bash", "-euo", "pipefail", "-xc", text], cwd=self.work, stdout=log,
                                       stderr=subprocess.STDOUT, env=self.env | {"PS4": r"+ \D{%H:%M:%S} "})
            _, status, used = os.wait4(process.pid, 0)
            code = process.returncode = os.waitstatus_to_exitcode(status)
        self.times.append((name, code, round(time.monotonic() - start, 1), round(used.ru_maxrss / 1024)))
        write(self.work / "times.tsv", ("step", "exit", "seconds", "largest_process_mb"), self.times)
        self.check(f"{name}: exit status", code == expect, code)
        return code == expect

    def check(self, what, passed, detail=""):
        self.checks.append((what, "pass" if passed else "FAIL", detail))
        write(self.work / "checks.tsv", ("check", "result", "detail"), self.checks)
        if not passed:
            print(f"  FAIL {what}: {detail}", flush=True)


def contrasts(folder, eligible, position):
    """Per measure and replicate, below the farm against upstream, from the values that ``sample_pd`` wrote."""
    values = defaultdict(dict)
    for r in read(folder / "replicates.tsv.gz"):
        if r["metric"] in MEASURES:
            key = frozenset(filter(None, (r["sample"], r.get("sample_b"))))
            values[r["metric"], int(r["replicate"])][key] = float(r["value"] or "nan")
    out = {}
    for (m, replicate), found in values.items():
        up, down = ([s for s in sorted(eligible[m]) if wanted(position[s])] for wanted in (lambda p: p < 0, lambda p: p > 0))
        if MEASURES[m] == 1:
            a, b = (statistics.median(found[frozenset([s])] for s in side) for side in (down, up))
        else:
            a = statistics.fmean(found[frozenset([s, t])] for s in up for t in down)
            b = statistics.fmean(found[frozenset([s, t])] for side in (up, down) for i, s in enumerate(side)
                                 for t in side[i + 1:])
        out[m, replicate] = a - b
    return out


def compare(trial):
    """The two runs of the last step of the guide, with each other and with the tests."""
    results = trial.work / "results"
    placed = {t: {r["asv_id"]: {k: v for k, v in r.items() if k != "asv_id"} for r in read(
        results / f"mydata_{t}/placements.tsv")} for t in ("all", "without")}
    first = {r["asv_id"]: {k: v for k, v in r.items() if k != "asv_id"} for r in read(results / "mydata/placements.tsv")}
    differ = [a for t in placed for a, row in placed[t].items() if row != first.get(a)]
    trial.check("every ASV has the same place in all runs", not differ and placed["all"] and placed["without"],
                f"{len(placed['all'])} and {len(placed['without'])} ASVs, {len(differ)} differ {differ[:3]}")
    tested = list(read(results / "robustness/samples.tsv"))
    for t, when in (("all", "before"), ("without", "after")):
        want = {r["sample"] for r in tested if r[f"faith_pd_{when}"] == "True"}
        got = {r["sample"] for r in read(results / f"mydata_{t}/sample_tips.tsv")}
        trial.check(f"mydata_{t} has the samples that the tests have", got == want, f"{len(got)} of {len(tested)}")
    position = {r["sample"]: float(r["position"]) for r in tested}
    eligible = {m: [r["sample"] for r in tested if r[f"{m}_before"] == r[f"{m}_after"] == "True"] for m in MEASURES}
    mine = {t: contrasts(results / f"mydata_{t}", eligible, position) for t in placed}
    said = list(read(results / "robustness/contrasts.tsv"))
    worst = 0.0
    for r in said:
        for t, column in (("all", "all_taxa"), ("without", "without_affected")):
            a, b = float(r[column] or "nan"), mine[t].get((r["measure"], int(r["replicate"])), math.nan)
            off = abs(a - b) / max(abs(a), abs(b), 1e-3)          # the tables have six decimals
            worst = max(worst, off) if math.isfinite(off) else math.inf
    trial.check("the contrasts are those of the two runs", len(said) == 400 and worst < 0.01,
                f"{len(said)} contrasts, largest relative difference {worst:.2g}")
    share = defaultdict(float)
    for r in read(results / "mydata/where.tsv"):
        share[r["where"]] += float(r["units"])
    trial.check("the samples have ASVs of every kind", all(share[k] for k in (
        "grafted_unit", "placed_unit", "placed_asv", "not_in_tree")), dict(share))
    affected = [r for r in read(results / "genera_check/genera.tsv")
                if r["not_one_clade"] == "True" or r["on_polytomy"] == "True" and r["would_group"]]
    trial.check("some genera are affected, so that the tests were needed", bool(affected), len(affected))


def main():
    parser = argparse.ArgumentParser(description="Run the guide to the preview on made-up samples (#265).")
    parser.add_argument("build", type=Path)
    parser.add_argument("--otol", type=Path, required=True)
    parser.add_argument("--records", type=Path, required=True, help="the record table that the build read")
    parser.add_argument("--work", type=Path, required=True, help="a new folder, outside the build")
    parser.add_argument("--size", type=int, default=800, help="BINs of genus subtrees to draw ASVs from")
    args = parser.parse_args()
    build, otol, records, work = (p.expanduser().resolve() for p in (args.build, args.otol, args.records, args.work))
    if build == work or build in work.parents:
        parser.error("--work must be outside the build")
    commands = blocks(build, otol)
    for tool in ("vsearch", "Rscript"):
        if subprocess.run(["bash", "-c", f"command -v {tool}"], capture_output=True).returncode:
            raise SystemExit(f"{tool} is not on the path")
    if subprocess.run(["Rscript", "-e", "library(ape)"], capture_output=True).returncode:
        raise SystemExit("R has no package ape")
    work.mkdir(parents=True)
    (work / "examples").symlink_to(REPO / "examples")
    trial = Trial(work, os.environ | {"PYTHONPATH": str(REPO / "src"), "BUILD": str(build),
                                      "MANIFEST": str(build / "manifest.json"), "RECORDS": str(records)})
    before = state(build)
    print(make_samples(build, work, random.Random(SEED), args.size), flush=True)
    given = '"$BUILD" --manifest "$MANIFEST"'
    trial.run("small_first", f"python -m timegraft.sample_pd {given} --asvs mydata/asvs.fasta "
                             "--asv-table mydata/asv_table.tsv --out results/small --threads 4 --trees --modes "
                             "--replicates 1-5")
    trial.run("table_of_bins", f"python -m timegraft.sample_pd {given} --table bins.tsv --out results/bins "
                               "--replicates 1-5")
    trial.run("species", f"python -m timegraft.subtree {given} --taxa names.txt --records \"$RECORDS\" "
                         "--out results/names --allow-missing --replicates 1-5")
    fine = all([trial.run(f"guide_{n}", text) for n, text in enumerate(commands, 1)])
    trial.run("not_overwritten", f"python -m timegraft.subtree {given} --taxa taxa.txt --out results/mytree "
                                 "--allow-missing", expect=1)
    if fine:
        trees = (work / "results/mytree/replicates.tre").read_text().splitlines()
        found = {r["status"] for r in read(work / "results/mytree/taxa.tsv")}
        trial.check("the subtree has 100 replicates", len(trees) == 100, f"{len(trees)}, statuses {sorted(found)}")
        compare(trial)
    after = state(build)
    trial.check("the build is as it was", before == after, f"{len(before)} files")
    failed = [c for c in trial.checks if c[1] != "pass"]
    print(f"{len(trial.checks) - len(failed)} of {len(trial.checks)} checks passed: {work / 'checks.tsv'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
