"""The genus subtrees of one shard in every replicate, and their draws (#142).

Rows are written as they are produced, so memory does not grow with replicates times genera.
"""

import logging
import sys

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.replicates import DRAW_COLUMNS, GENUS_COLUMNS, RowWriter, Settings, replicate_genus
from timegraft.seqio import read_tsv

settings = Settings.from_config(snakemake.params.settings)
point = read_tsv(snakemake.input.shard)
n_draws = 0
with RowWriter(snakemake.output.genus, GENUS_COLUMNS) as genus_out, \
        RowWriter(snakemake.output.draws, DRAW_COLUMNS) as draws_out:
    for r in settings.replicates():
        for row in point:
            out, rows = replicate_genus(settings, r, row["genus"], row["newick"], float(row["crown_age"]))
            genus_out.write(out)
            for draw in rows:
                draws_out.write(draw)
            n_draws += len(rows)
logging.info("%d genera x %d replicates, %d draws", len(point), settings.n, n_draws)
