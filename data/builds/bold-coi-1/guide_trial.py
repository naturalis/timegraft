"""Every command of the guide to the preview, on the finished build and made-up samples (#265).

    python data/builds/bold-coi-1/guide_trial.py BUILD --otol FOLDER --records records.tsv --work FOLDER
    python data/builds/bold-coi-1/guide_trial.py --check WORK

From the root of a checkout. The commands are not copied here: they are the ``bash`` blocks of
``docs/technical/preview-guide.md`` itself, all but the first two (logging in, and installing R). They run in WORK,
a new folder, as a user would run them, with the variables that the first block sets. BUILD is only read.

The samples are made up, from the seed: random BINs of the build, never those of the case study, whose barcodes are cut
to 313 bases and get no, few or many changes, and sequences that are of nothing. So all outcomes are meaningless, and
are no result about the tree. ``case/`` has five positions with three replicates, one of them sequenced twice.

Next to the guide it runs what the guide says in passing (five replicates first, a table of BINs, species names, that
earlier results are not overwritten) and checks

- that all three runs give every sequence of the FASTA file one row and the same place, and that those with and without
  the affected genera have the samples that the tests of the criteria say they have;
- that the contrasts that ``timegraft.robustness`` tests, one per measure and replicate, are those of the two runs,
  computed again from their values;
- that a subtree has the BINs asked for, no more and no fewer, in the main tree and every replicate, and that genera and
  species are found;
- that the build is as it was: names, sizes and times of all its files, which is no checksum of their content.

It times a subtree of 300 BINs with 100 replicates (#163). Writes ``times.tsv`` (seconds, and the memory of the largest
process), ``checks.tsv`` and a log per step in WORK. ``--check`` repeats the checks of the results on a WORK that is
there, runs none of the commands, and writes ``checks_again.tsv``. Exit status 0 if every command ran and
every check passed.
"""

import argparse
import csv
import gzip
import hashlib
import math
import os
import random
import re
import statistics
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import dendropy

REPO = Path(__file__).resolve().parents[3]
GUIDE = REPO / "docs/technical/preview-guide.md"
POSITIONS = {-500: "upstream", 0: "farm", 100: "below", 500: "downstream", 2000: "downstream"}
LENGTH, SEED = 313, 265
REPLICATES = range(1, 101)
UNKNOWN = "Nosuchgenus"
MEASURES = {"mpd": 1, "faith_pd": 1, "unifrac_unweighted": 2, "unifrac_weighted": 2}
csv.field_size_limit(sys.maxsize)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write(path, columns, rows):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in [columns, *rows]))


def make_samples(build, work, rng, size):
    """The case, the taxa for a subtree and a table of BINs, from ``size`` BINs of genus subtrees and half as
    many placed ones."""
    set_aside = {r["unit_id"]: r["status"] for r in read(build / "units_placed.tsv")}
    placed = {u for u, status in set_aside.items() if status in ("placed", "genus_stem")}
    grafted = defaultdict(list)
    for r in read(build / "units/screened_representatives.tsv"):
        if r["unit_id"] not in set_aside:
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
    (work / "taxa.txt").write_text("\n".join([*rng.sample(chosen, min(300, len(chosen))), UNKNOWN]) + "\n")
    (work / "names.txt").write_text("\n".join([*used[:5], *sorted(set(species.values()))[:20]]) + "\n")
    write(work / "bins.tsv", ("sample", "unit_id", "abundance"),
          [(s[0], u, 1) for s in samples[:3] for u in rng.sample(chosen, min(50, len(chosen)))])
    return {"asvs": len(asvs), "genera": len(used), "libraries": len(samples), "rows": len(reads)}


def blocks():
    """The commands of the guide."""
    found = re.findall(r"^```bash\n(.*?)^```", GUIDE.read_text(), flags=re.S | re.M)
    if len(found) < 3 or "ssh" not in found[0] or "conda create" not in found[1]:
        raise SystemExit(f"{GUIDE}: the first two blocks are not those about logging in and installing R")
    if left := re.findall(r"<[^>\n]+>", "".join(found[2:])):
        raise SystemExit(f"{GUIDE}: not filled in: {left}")
    return found[2:]


def state(build):
    return {p: (s.st_size, s.st_mtime_ns) for p in build.rglob("*") if p.is_file() for s in [p.stat()]}


def digests(folder):
    return {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.rglob("*") if p.is_file()}


class Trial:
    def __init__(self, work, env=None, report="checks.tsv"):
        self.work, self.env, self.report, self.times, self.checks = work, env, report, [], []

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
        write(self.work / self.report, ("check", "result", "detail"), self.checks)
        if not passed:
            print(f"  FAIL {what}: {detail}", flush=True)


def contrasts(folder, eligible, position):
    """Per measure and replicate, below the farm against upstream, from the values that ``sample_pd`` wrote."""
    values = defaultdict(dict)
    for r in read(folder / "replicates.tsv.gz"):
        if r["metric"] in MEASURES:
            key = frozenset(filter(None, (r["sample"], r.get("sample_b"))))
            if key in values[r["metric"], int(r["replicate"])]:
                raise ValueError(f"{folder}: {r['metric']} of {sorted(key)} twice in replicate {r['replicate']}")
            values[r["metric"], int(r["replicate"])][key] = float(r["value"] or "nan")
    out = {}
    for (m, replicate), found in values.items():
        up = [s for s in sorted(eligible[m]) if position[s] < 0]
        down = [s for s in sorted(eligible[m]) if position[s] > 0]
        if MEASURES[m] == 1:
            a, b = (statistics.median(found[frozenset([s])] for s in side) for side in (down, up))
        else:
            a = statistics.fmean(found[frozenset([s, t])] for s in up for t in down)
            b = statistics.fmean(found[frozenset([s, t])] for side in (up, down) for i, s in enumerate(side)
                                 for t in side[i + 1:])
        out[m, replicate] = a - b
    return out


def check_places(trial):
    """One row per sequence in each of the three runs, and the same rows."""
    wanted = Counter(line[1:].split()[0] for line in (trial.work / "mydata/asvs.fasta").read_text().splitlines()
                     if line.startswith(">"))
    runs = {name: list(read(trial.work / "results" / name / "placements.tsv"))
            for name in ("mydata", "mydata_all", "mydata_without")}
    for name, rows in runs.items():
        found = Counter(r["asv_id"] for r in rows)
        trial.check(f"{name} has one place for every sequence", found == wanted and set(wanted.values()) == {1},
                    f"{len(rows)} rows for {len(wanted)} sequences")
    first, *others = ({r["asv_id"]: r for r in rows} for rows in runs.values())
    differ = {a for other in others for a in first.keys() | other.keys() if first.get(a) != other.get(a)}
    trial.check("the three runs give every sequence the same place", not differ, f"{len(differ)} differ")


def check_contrasts(trial):
    """The two runs of the last step of the guide against the tests."""
    results = trial.work / "results"
    tested = list(read(results / "robustness/samples.tsv"))
    for t, when in (("all", "before"), ("without", "after")):
        want = {r["sample"] for r in tested if r[f"faith_pd_{when}"] == "True"}
        got = {r["sample"] for r in read(results / f"mydata_{t}/sample_tips.tsv")}
        trial.check(f"mydata_{t} has the samples that the tests have", got == want, f"{len(got)} of {len(tested)}")
    position = {r["sample"]: float(r["position"]) for r in tested}
    eligible = {m: [r["sample"] for r in tested if r[f"{m}_before"] == r[f"{m}_after"] == "True"] for m in MEASURES}
    mine = {t: contrasts(results / f"mydata_{t}", eligible, position) for t in ("all", "without")}
    rows = list(read(results / "robustness/contrasts.tsv"))
    said = {(r["measure"], int(r["replicate"])): r for r in rows}
    wanted = {(m, r) for m in MEASURES for r in REPLICATES}
    trial.check("one contrast for every measure and replicate, in the tests and in both runs",
                len(rows) == len(said) and said.keys() == mine["all"].keys() == mine["without"].keys() == wanted,
                f"{len(rows)} rows, {len(said)}, {len(mine['all'])} and {len(mine['without'])} of {len(wanted)}")
    worst = 0.0
    for key, r in said.items():
        for t, column in (("all", "all_taxa"), ("without", "without_affected")):
            a, b = float(r[column] or "nan"), mine[t].get(key, math.nan)
            off = abs(a - b) / max(abs(a), abs(b), 1e-3)          # the tables have six decimals
            worst = max(worst, off) if math.isfinite(off) else math.inf
    trial.check("the contrasts are those of the two runs", bool(said) and worst < 0.01,
                f"largest relative difference {worst:.2g}")


def check_kinds(trial):
    share = defaultdict(float)
    for r in read(trial.work / "results/mydata/where.tsv"):
        share[r["where"]] += float(r["units"])
    trial.check("the samples have ASVs of every kind", all(share[k] for k in (
        "grafted_unit", "placed_unit", "placed_asv", "not_in_tree")),
        ", ".join(f"{k} {v:g}" for k, v in share.items()))
    affected = [r for r in read(trial.work / "results/genera_check/genera.tsv")
                if r["not_one_clade"] == "True" or r["on_polytomy"] == "True" and r["would_group"]]
    trial.check("some genera are affected, so that the tests were needed", bool(affected), len(affected))


def tips(newick):
    tree = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True)
    return sorted(leaf.taxon.label for leaf in tree.leaf_node_iter())


def check_subtree(trial):
    """The BINs asked for, and only those, in the main tree and in every replicate."""
    asked = (trial.work / "taxa.txt").read_text().split()
    units = sorted(set(asked) - {UNKNOWN})
    folder = trial.work / "results/mytree"
    rows = sorted((r["name"], r["matched_as"], r["unit_id"], r["status"]) for r in read(folder / "taxa.tsv"))
    wanted = sorted([*((u, "unit", u, "in_tree") for u in units), (UNKNOWN, "", "", "unknown_name")])
    trial.check("every BIN asked for is found, and the made-up name is not", rows == wanted,
                f"{sum(r[3] == 'in_tree' for r in rows)} of {len(units)} BINs in the tree")
    point, replicates = ((folder / f"{name}.tre").read_text().splitlines() for name in ("point", "replicates"))
    right = [tips(line) == units for line in [*point, *replicates]]
    trial.check("the subtree has those tips in the main tree and 100 replicates",
                len(point) == 1 and len(replicates) == len(REPLICATES) and all(right),
                f"{len(units)} tips, {sum(right)} of {len(right)} trees")


def check_names(trial):
    """The genera and species asked for with ``--records``: each found as what it is, with a BIN in the tree."""
    asked = (trial.work / "names.txt").read_text().splitlines()
    found = {(r["name"], r["matched_as"]) for r in read(trial.work / "results/names/taxa.tsv")
             if r["status"] == "in_tree"}
    wanted = {(name, "species" if " " in name else "genus") for name in asked}
    kinds = Counter(kind for _, kind in wanted & found)
    trial.check("the genera and species asked for are found", wanted <= found and len(kinds) == 2,
                f"{kinds['genus']} genera and {kinds['species']} species of {len(wanted)} names")


def check_results(trial):
    for check in (check_subtree, check_names, check_places, check_contrasts, check_kinds):
        try:
            check(trial)
        except (OSError, KeyError, ValueError, dendropy.utility.error.DataParseError) as err:
            trial.check(check.__name__, False, repr(err))


def conclude(trial):
    failed = [c for c in trial.checks if c[1] != "pass"]
    print(f"{len(trial.checks) - len(failed)} of {len(trial.checks)} checks passed: {trial.work / trial.report}")
    return 1 if failed else 0


def main():
    parser = argparse.ArgumentParser(description="Run the guide to the preview on made-up samples (#265).")
    parser.add_argument("build", type=Path, nargs="?")
    parser.add_argument("--otol", type=Path)
    parser.add_argument("--records", type=Path, help="the record table that the build read")
    parser.add_argument("--work", type=Path, help="a new folder, outside the build")
    parser.add_argument("--check", type=Path, metavar="WORK", help="only repeat the checks of the results in WORK")
    parser.add_argument("--size", type=int, default=800, help="BINs of genus subtrees to draw ASVs from")
    args = parser.parse_args()
    if args.check:
        if args.build or args.otol or args.records or args.work:
            parser.error("--check goes alone")
        trial = Trial(args.check.expanduser().resolve(strict=True), report="checks_again.tsv")
        check_results(trial)
        # of an earlier run there are no checksums from before the call that had to be refused: only the times
        done = (trial.work / "guide_4.log").stat().st_mtime
        late = [p.name for p in (trial.work / "results/mytree").iterdir() if p.stat().st_mtime > done]
        trial.check("no file of the subtree is newer than the step before the refused call", not late, late)
        return conclude(trial)
    if not (args.build and args.otol and args.records and args.work):
        parser.error("give BUILD, --otol, --records and --work, or --check")
    build, otol, records, work = (p.expanduser().resolve() for p in (args.build, args.otol, args.records, args.work))
    if build == work or build in work.parents:
        parser.error("--work must be outside the build")
    commands = blocks()
    for tool in ("vsearch", "Rscript"):
        if subprocess.run(["bash", "-c", f"command -v {tool}"], capture_output=True).returncode:
            raise SystemExit(f"{tool} is not on the path")
    if subprocess.run(["Rscript", "-e", "library(ape)"], capture_output=True).returncode:
        raise SystemExit("R has no package ape")
    work.mkdir(parents=True)
    (work / "examples").symlink_to(REPO / "examples")
    trial = Trial(work, os.environ | {"PYTHONPATH": str(REPO / "src"), "BUILD": str(build),
                                      "MANIFEST": str(build / "manifest.json"), "RECORDS": str(records),
                                      "OTOL": str(otol)})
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
    for n, text in enumerate(commands, 1):
        trial.run(f"guide_{n}", text)
    earlier = digests(work / "results/mytree")
    trial.run("not_overwritten", f"python -m timegraft.subtree {given} --taxa taxa.txt --out results/mytree "
                                 "--allow-missing", expect=1)
    trial.check("the refused call changed nothing", bool(earlier) and digests(work / "results/mytree") == earlier,
                f"{len(earlier)} files")
    check_results(trial)
    after = state(build)
    trial.check("the build is as it was", before == after, f"{len(before)} files")
    return conclude(trial)


if __name__ == "__main__":
    sys.exit(main())
