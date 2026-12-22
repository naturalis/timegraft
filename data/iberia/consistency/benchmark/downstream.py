"""Run the genus stage, grafting and placement on a backbone outside Snakemake (#81).

    python downstream.py --repo REPO --backbone DIR --units DIR --out DIR [--base FILE|none]
                         [--overlay FILE ...] [--set key.path=value ...] [--genera FILE]
                         [--memo DIR] [--jobs N] [--threads N]

Runs the unchanged workflow scripts ``shard_genera.py``, ``build_shard.py`` (one per shard, ``--jobs`` at a
time), ``graft.py`` and ``place_units.py``, as the rules of ``workflow/rules/genus.smk``, ``graft.smk`` and
``placement.smk`` do, with the settings of ``config/config.yaml`` and ``config/iberia.yaml`` of the repository
(``--base`` names another file of the repository instead, or ``none``), the overlays on top (e.g. ``legacy.yaml``)
and then the ``--set`` values. The scripts get what their rules give them, threads and outputs included;
``tests/test_downstream_harness.py`` checks that the harness gives the workflow's outputs on the toy data (#224).

``--backbone`` is a folder as ``backbone.py`` leaves it (``backbone.tre`` and ``crown_ages.tsv``; without
``crown_ages.tsv`` the genera get no TimeTree crowns, as with a backbone given in the configuration). ``--units``
holds the units of a run: ``screened_representatives.tsv``, ``screened_unassigned.tsv``, ``filtered.tsv`` and
``representatives.tsv`` (``results/<run>/units`` of a full run, or ``exp/legacy_units``). ``--genera`` (one genus
per line, as ``subsample.py`` writes ``genera.txt``) keeps only those genera: their units, their records, and the
unassigned units whose genera are all among them.

``--memo`` keeps the result of every ``build_genus()`` call in DIR, keyed on everything it reads: the genus, its
ingroup and outgroup sequences, its stem age, the marker and rooting settings, its own entries of the crown
tables, its rate, the species named in its ingroup units (#79), the genetic codes of its ingroup and outgroup units
(#148; codon_align reads every aligned sequence's frame), every other argument, and
the source of ``src/timegraft``. A later call with
the same inputs takes the result from DIR instead of computing it again. ``build_genus()`` is deterministic (``evaluate.py`` checks that the harness
reproduces the full runs), so this changes nothing but the time; it saves most of the genus stage where an
experiment leaves most genera's inputs as they were, as an injected misplacement does. The function is wrapped
from the outside; the workflow script is not changed. ``place_units.py`` is not cached: its time goes into
attaching the units to the tree, which differs from run to run.

OUT gets ``provenance.tsv``, ``grafted.tre``, ``timegraft.tre``, ``units_placed.tsv``, ``subtrees/``, ``genera/``,
``units/representatives.tsv`` (the units of the run, for ``evaluate.py``), ``logs/``, ``steps.tsv`` (seconds per
step and the cache hits) and, last, ``seconds.txt``. The run is made in ``OUT.partial`` and moved to OUT when it
has finished, so OUT exists only for a complete run.
"""

import argparse
import csv
import hashlib
import inspect
import json
import os
import pickle
import runpy
import shutil
import sys
import time
import types
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from backbone import NS, settings_for

csv.field_size_limit(sys.maxsize)


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, columns):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def subset_units(units, genera, out):
    """The units of ``units`` restricted to ``genera`` (None: all), written to ``out``; returns the paths.

    Units are kept by the genus of the unit (representatives) or of all their records (unassigned units, whose
    ``genera`` lists them as genus:count); records are then kept by the unit they belong to, not by their own
    genus, since a unit can hold a few records of another genus (``representatives()``, genus_share)."""
    out.mkdir(parents=True, exist_ok=True)
    names = ("screened_representatives.tsv", "screened_unassigned.tsv", "representatives.tsv", "filtered.tsv")
    if genera is None:
        for name in names:
            os.symlink((units / name).resolve(), out / name)
        return {name: str(out / name) for name in names}

    def unassigned_kept(r):
        found = {g.split(":")[0] for g in (r.get("genera") or "").split(";") if g}
        return bool(found) and found <= genera

    kept_units = set()
    for name in names:
        with open(units / name, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows, columns = list(reader), reader.fieldnames
        if name == "screened_unassigned.tsv":
            rows = [r for r in rows if unassigned_kept(r)]
        elif name == "filtered.tsv":
            rows = [r for r in rows if r["unit_id"] in kept_units]
        else:
            rows = [r for r in rows if r.get("genus") in genera]
        if name != "filtered.tsv":
            kept_units |= {r["unit_id"] for r in rows}
        write(out / name, rows, columns)
    return {name: str(out / name) for name in names}


def code_version(repo):
    digest = hashlib.sha256()
    for path in sorted(Path(repo, "src/timegraft").glob("*.py")):
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def install_memo(repo, memo):
    """Wrap timegraft.build.build_genus so that its results are kept in ``memo`` (see the module docstring)."""
    import timegraft.build as build

    # a pool process runs several shards and so installs the memo more than once: wrap the function itself, never
    # a memo installed before, so that one call is one lookup and the signature is build_genus's
    original = getattr(build.build_genus, "_memo_original", build.build_genus)
    version = code_version(repo)
    Path(memo).mkdir(parents=True, exist_ok=True)
    stats = {"hits": 0, "misses": 0}

    signature = inspect.signature(original)
    own_entries = ("known_crowns", "timetree_crowns", "crown_basis")  # tables of all genera: the genus's entry only
    # per unit, only the units that build_genus reads them for: species for the ingroup (the crown's species
    # count), genetic codes for every sequence aligned, the outgroup included (codon_align reads each one's frame)
    per_unit = {"unit_species": ("ingroup",), "unit_codes": ("ingroup", "outgroup")}

    def memoised(*args, **kwargs):
        bound = signature.bind(*args, **kwargs)
        bound.apply_defaults()
        values = dict(bound.arguments)
        genus = values["genus"]
        parts = {}
        for name, value in values.items():
            if name in own_entries:
                parts[name] = repr((value or {}).get(genus))
            elif name in per_unit:
                units = [u for side in per_unit[name] for u, _ in values[side] or ()]
                parts[name] = None if value is None else {
                    u: sorted(value.get(u, ())) if name == "unit_species" else value.get(u) for u in units}
            elif name == "stem_age":
                parts[name] = repr(float(value))
            elif name == "rate":
                parts[name] = repr(value)
            else:
                parts[name] = value
        key = json.dumps([version, parts], sort_keys=True, default=repr)
        path = Path(memo) / f"{hashlib.sha256(key.encode()).hexdigest()}.pickle"
        if path.exists():
            stats["hits"] += 1
            with open(path, "rb") as handle:
                return pickle.load(handle)
        stats["misses"] += 1
        result = original(*bound.args, **bound.kwargs)
        partial = path.with_suffix(f".{os.getpid()}.tmp")
        with open(partial, "wb") as handle:
            pickle.dump(result, handle)
        os.replace(partial, path)
        return result

    memoised._memo_original = original
    build.build_genus = memoised
    return stats


def run_shard(job):
    """One build_shard.py, in a process of its own (so its logging goes to its own log file)."""
    repo, sm, memo = job
    sys.path.insert(0, f"{repo}/src")
    stats = install_memo(repo, memo) if memo else {"hits": 0, "misses": 0}
    start = time.time()
    runpy.run_path(f"{repo}/workflow/scripts/build_shard.py", init_globals={"snakemake": sm}, run_name="__main__")
    return time.time() - start, stats


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--repo", required=True)
    ap.add_argument("--backbone", required=True)
    ap.add_argument("--units", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--base", default="config/iberia.yaml",
                    help="configuration of the repository merged over config/config.yaml, or none")
    ap.add_argument("--overlay", action="append", default=[])
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--genera")
    ap.add_argument("--memo")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    repo = str(Path(args.repo).resolve())
    final = Path(args.out)
    if (final / "seconds.txt").exists():
        return 0
    out = final.with_name(final.name + ".partial")
    shutil.rmtree(out, ignore_errors=True)
    for sub in ("genera", "subtrees", "logs", "units"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    if args.memo:
        Path(args.memo).mkdir(parents=True, exist_ok=True)
    cfg = settings_for(repo, args.overlay, args.set, base=args.base)
    marker = cfg["markers"][cfg["marker"]]
    if marker.get("dating", {}).get("method", "mpl") != "mpl":
        sys.exit("downstream.py runs the default dating (mpl) only; lsd2 and chronos need their tools")
    rooting = dict(cfg.get("rooting") or {})
    shards = list(range(int(cfg["n_shards"])))
    genera = set(Path(args.genera).read_text().split()) if args.genera else None
    units = subset_units(Path(args.units), genera, out / "units")
    backbone = Path(args.backbone)
    src = f"{repo}/src"
    steps = []

    def script(name, sm):
        start = time.time()
        runpy.run_path(f"{repo}/workflow/scripts/{name}.py", init_globals={"snakemake": sm}, run_name="__main__")
        steps.append({"step": name, "seconds": f"{time.time() - start:.1f}"})

    sys.path.insert(0, src)
    try:  # as the Snakefile's PLACEMENT_RATE (#222); a repository from before #222 has only the crown rate
        from timegraft.placement import placement_rate
    except ImportError:
        def placement_rate(marker_cfg):
            return marker_cfg["crown_age"].get("rate")

    start = time.time()
    script("shard_genera", types.SimpleNamespace(
        input=NS(reps=units["screened_representatives.tsv"], records=units["filtered.tsv"],
                 backbone=str(backbone / "backbone.tre")),
        output=NS(shards=[str(out / f"genera/shard_{i}.tsv") for i in shards], singles=str(out / "genera/singles.tsv"),
                  missing=str(out / "genera/missing_from_backbone.tsv"), taxonomy=str(out / "genera/taxonomy.tsv")),
        params=NS(src=src, n_shards=len(shards), rooting=rooting), log=[str(out / "logs/shard_genera.log")]))

    crown_table = f"{repo}/{cfg['crown_ages']}" if cfg.get("crown_ages") else []
    rate_table = marker["crown_age"].get("rate_table") or []
    timetree_crowns = str(backbone / "crown_ages.tsv") if (backbone / "crown_ages.tsv").exists() else []
    # as rule build_shard: threads for ML genus trees (tree: ml or auto), one otherwise
    shard_threads = (marker.get("ml") or {}).get("threads", 1) if marker.get("tree") in ("ml", "auto") else 1
    jobs = [(repo, types.SimpleNamespace(
        input=NS(shard=str(out / f"genera/shard_{i}.tsv"), crown_ages=crown_table,
                 timetree_crowns=timetree_crowns, taxonomy=str(out / "genera/taxonomy.tsv"),
                 rate_table=f"{repo}/{rate_table}" if rate_table else [], lsd2=[]),
        output=NS(main=str(out / f"subtrees/shard_{i}.tsv"), set_aside=str(out / f"subtrees/set_aside_{i}.tsv"),
                  roots=str(out / f"subtrees/roots_{i}.tsv"), topologies=str(out / f"subtrees/topologies_{i}.tsv")),
        params=NS(src=src, marker_cfg=marker, rooting=rooting), threads=shard_threads,
        log=[str(out / f"logs/build_shard_{i}.log")]),
        args.memo) for i in shards]
    begin = time.time()
    hits = misses = 0
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for seconds, stats in pool.map(run_shard, jobs):
            hits, misses = hits + stats["hits"], misses + stats["misses"]
    steps.append({"step": "build_shard", "seconds": f"{time.time() - begin:.1f}",
                  "memo_hits": hits, "memo_misses": misses})

    subtrees = [str(out / f"subtrees/shard_{i}.tsv") for i in shards]
    script("graft", types.SimpleNamespace(
        input=NS(backbone=str(backbone / "backbone.tre"), subtrees=subtrees, singles=str(out / "genera/singles.tsv")),
        output=NS(tree=str(out / "grafted.tre"), provenance=str(out / "provenance.tsv")),
        params=NS(src=src, prune_empty=cfg["prune_empty"]), log=[str(out / "logs/graft.log")]))
    script("place_units", types.SimpleNamespace(
        input=NS(tree=str(out / "grafted.tre"), unassigned=units["screened_unassigned.tsv"],
                 records=units["filtered.tsv"], reps=units["screened_representatives.tsv"],
                 set_aside=[str(out / f"subtrees/set_aside_{i}.tsv") for i in shards]),
        output=NS(tree=str(out / "timegraft.tre"), placements=str(out / "units_placed.tsv")),
        params=NS(src=src, enabled=cfg.get("place_unassigned_units", True), settings=marker["placement"],
                  rate=placement_rate(marker)),
        threads=args.threads, log=[str(out / "logs/place_units.log")]))
    write(out / "steps.tsv", steps, ["step", "seconds", "memo_hits", "memo_misses"])
    (out / "seconds.txt").write_text(f"{time.time() - start:.1f}\n")
    shutil.rmtree(final, ignore_errors=True)
    os.replace(out, final)
    return 0


if __name__ == "__main__":
    sys.exit(main())
