"""The genus subtrees of one shard in every replicate, and their draws (#142)."""

import logging
import sys

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.replicates import DRAW_COLUMNS, GENUS_COLUMNS, Settings, replicate_genus, write_rows
from timegraft.seqio import read_tsv

settings = Settings.from_config(snakemake.params.settings)
point = read_tsv(snakemake.input.shard)
genus_rows, draws = [], []
for r in settings.replicates():
    for row in point:
        out, rows = replicate_genus(settings, r, row["genus"], row["newick"], float(row["crown_age"]))
        genus_rows.append(out)
        draws.extend(rows)
write_rows(snakemake.output.genus, genus_rows, GENUS_COLUMNS)
write_rows(snakemake.output.draws, draws, DRAW_COLUMNS)
logging.info("%d genera x %d replicates, %d draws", len(point), settings.n, len(draws))
