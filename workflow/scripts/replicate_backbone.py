"""The backbone of every replicate, its draws, and the seed of each replicate (#142, #143)."""

import csv
import logging
import sys
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.backbone import read_backbone
from timegraft.replicates import (DRAW_COLUMNS, SEED_COLUMNS, Settings, derive_seed, label, newick,
                                  rate_factor, replicate_backbone, stem_floors, write_rows)

settings = Settings.from_config(snakemake.params.settings)
point = read_backbone(snakemake.input.backbone)
nodes = None
if snakemake.input.get("nodes"):  # the backbone was built: its calibrations and interpolated positions (#143)
    with open(snakemake.input.nodes, newline="") as handle:
        nodes = {row["node"]: row for row in csv.DictReader(handle, delimiter="\t")}
floors = None
if snakemake.input.get("provenance"):  # stem floors from the crowns' lower bounds (#146)
    with open(snakemake.input.provenance, newline="") as handle:
        floors = stem_floors(csv.DictReader(handle, delimiter="\t"), snakemake.params.cap_fraction)
draws, seeds = [], []
for r in settings.replicates():
    tree, rows = replicate_backbone(settings, r, point, nodes, snakemake.params.options, floors)
    rows = rows + rate_factor(settings, r)[1]  # the rate factor every genus shares (genus_rate, #144)
    Path(snakemake.params.outdir, f"{label(r, settings.n)}.tre").write_text(newick(tree))
    draws.extend(rows)
    seeds.append({"replicate": r, "seed": derive_seed(settings.seed, r)})
write_rows(snakemake.output.draws, draws, DRAW_COLUMNS)
write_rows(snakemake.output.seeds, seeds, SEED_COLUMNS)
logging.info("%d replicate backbones, %d draws; sources on: %s", settings.n, len(draws),
             ", ".join(s for s, on in settings.sources.items() if on) or "none")
