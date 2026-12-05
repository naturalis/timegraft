"""The backbone of every replicate, its draws, and the seed of each replicate (#142)."""

import logging
import sys
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.backbone import read_backbone
from timegraft.replicates import (DRAW_COLUMNS, SEED_COLUMNS, Settings, derive_seed, label, newick,
                                  replicate_backbone, write_rows)

settings = Settings.from_config(snakemake.params.settings)
point = read_backbone(snakemake.input.backbone)
draws, seeds = [], []
for r in settings.replicates():
    tree, rows = replicate_backbone(settings, r, point)
    Path(snakemake.params.outdir, f"{label(r, settings.n)}.tre").write_text(newick(tree))
    draws.extend(rows)
    seeds.append({"replicate": r, "seed": derive_seed(settings.seed, r)})
write_rows(snakemake.output.draws, draws, DRAW_COLUMNS)
write_rows(snakemake.output.seeds, seeds, SEED_COLUMNS)
logging.info("%d replicate backbones, %d draws; sources on: %s", settings.n, len(draws),
             ", ".join(s for s, on in settings.sources.items() if on) or "none")
