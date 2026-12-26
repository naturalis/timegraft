"""Stands in for backbone.py, screen.py, downstream.py, ``graft_inputs.py divide`` and snakemake in test_gate_records.py.

Writes files with the names of the real outputs, and appends its command to ``STEPS_LOG``. A backbone lists the genera
of its units. With ``STUB_ASKS`` it asks one more question than those in the cache: under ``TIMEGRAFT_CACHE_ONLY`` that
fails, as in ``timegraft.timetree``. The full run (snakemake) copies its results from the folder ``STUB_FULL``.
"""

import argparse
import csv
import json
import os
import shutil
import sys
from pathlib import Path


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, columns, found):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in [columns, *found]))


step = Path(sys.argv[1]).name
ap = argparse.ArgumentParser()
for name in ("units", "out", "cache", "backbone", "genera"):
    ap.add_argument(f"--{name}", type=Path)
args, _ = ap.parse_known_args(sys.argv[2:])
with open(os.environ["STEPS_LOG"], "a") as log:
    log.write(" ".join(sys.argv[1:]) + "\n")
asked = os.environ.get("STUB_ASKS")
if step == "snakemake":
    path = Path("resources/api_cache.json")
    cache = json.loads(path.read_text())
    if asked and asked not in cache:
        if os.environ.get("TIMEGRAFT_CACHE_ONLY"):
            sys.exit(f"CacheMiss: {asked}")
        path.write_text(json.dumps({**cache, asked: {"v": 2, "age": 3.0}}))
    shutil.copytree(os.environ["STUB_FULL"], "results/iberia")
    Path(".snakemake/metadata").mkdir(parents=True)
    Path(".snakemake/metadata/rule").write_text("{}")
    sys.exit()
args.out.mkdir(parents=True, exist_ok=True)
units = rows(args.units / "representatives.tsv")
if step == "backbone.py":
    cache = json.loads(args.cache.read_text())
    if asked and asked not in cache:
        if os.environ.get("TIMEGRAFT_CACHE_ONLY"):
            sys.exit(f"CacheMiss: {asked}")
        args.cache.write_text(json.dumps({**cache, asked: {"v": 2, "age": 1.0}}))
    genera = sorted({r["genus"] for r in units})
    write(args.out / "genera.tsv", ("genus", "ott_id", "ott_candidates_in_context", "status", "records_class",
                                    "records_phylum"),
          [(g, 1000 + int(g[1:4]), 1, "in_synthesis", "", "") for g in genera])
    (args.out / "backbone.tre").write_text(f"({','.join(genera)});\n")
    for name in ("node_ages.tsv", "crown_ages.tsv", "concordance.tsv", "metadata.json"):
        (args.out / name).write_text(name)
elif step == "screen.py":
    for name in ("screened.tsv", "screened_representatives.tsv"):
        write(args.out / name, ("unit_id", "genus", "decision"), [(r["unit_id"], r["genus"], "keep") for r in units])
    shutil.copy(args.units / "unassigned.tsv", args.out / "screened_unassigned.tsv")
elif step == "downstream.py":
    keep = set(args.genera.read_text().split()) if args.genera else {r["genus"] for r in units}
    (args.out / "units").mkdir(exist_ok=True)
    write(args.out / "units/representatives.tsv", ("unit_id", "genus"),
          [(r["unit_id"], r["genus"]) for r in units if r["genus"] in keep])
    for name in ("provenance.tsv", "grafted.tre", "timegraft.tre"):
        (args.out / name).write_text((args.backbone / "backbone.tre").read_text())
else:  # graft_inputs.py divide
    named = [(r["unit_id"], "G005~2" if r["unit_id"] in ("B0052", "B0053") else r["genus"], "keep") for r in units]
    for name in ("representatives.tsv", "filtered.tsv"):
        write(args.out / name, ("unit_id", "genus", "decision"), named)
    write(args.out / "graft_units.tsv", ("graft_unit", "genus", "n_units"),
          [("G005", "G005", 2), ("G005~2", "G005", 2)])
    write(args.out / "graft_unit_members.tsv", ("unit_id", "genus", "graft_unit"),
          [(u, "G005", g) for u, g, _ in named if g.startswith("G005")])
    shutil.copy(args.units / "unassigned.tsv", args.out / "unassigned.tsv")
(args.out / "seconds.txt").write_text("1.0\n")
