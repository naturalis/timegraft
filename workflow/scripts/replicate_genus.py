"""The genus subtrees of one shard in every replicate, and their draws (#142, #144).

Rows are written as they are produced, so memory does not grow with replicates times genera.
"""

import logging
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.backbone import read_backbone
from timegraft.calibrate import read_crown_table
from timegraft.graftunits import known_crowns
from timegraft.replicates import (DRAW_COLUMNS, GENUS_COLUMNS, GenusContext, RowWriter, Settings, rate_factor,
                                  replicate_genus)
from timegraft.seqio import read_tsv

settings = Settings.from_config(snakemake.params.settings)
point = read_tsv(snakemake.input.shard)
genera = {row["genus"] for row in point}
roots = defaultdict(list)
for row in read_tsv(snakemake.input.roots):
    roots[row["genus"]].append(row)
topologies = defaultdict(list)
for row in read_tsv(snakemake.input.topologies):
    topologies[row["genus"]].append(row)
known = read_crown_table(snakemake.input.crown_ages) if snakemake.input.crown_ages else {}
backbones = {int(Path(p).stem): p for p in snakemake.input.backbones}
if known:
    known = known_crowns(known, [t.taxon.label for t in read_backbone(min(backbones.values())).leaf_node_iter()])
context = GenusContext(dict(snakemake.params.crown_cfg), known)
n_draws = 0
with RowWriter(snakemake.output.genus, GENUS_COLUMNS) as genus_out, \
        RowWriter(snakemake.output.draws, DRAW_COLUMNS) as draws_out:
    for r in settings.replicates():
        stems = {tip.taxon.label: float(tip.edge.length) for tip in read_backbone(backbones[r]).leaf_node_iter()
                 if tip.taxon.label in genera}
        factor, _ = rate_factor(settings, r)  # recorded by the backbone step
        for row in point:
            out, rows = replicate_genus(settings, r, row["genus"], row["newick"], float(row["crown_age"]),
                                        point=row, stem=stems.get(row["genus"]), factor=factor,
                                        roots=roots.get(row["genus"], []), context=context,
                                        topologies=topologies.get(row["genus"], []))
            genus_out.write(out)
            for draw in rows:
                draws_out.write(draw)
            n_draws += len(rows)
logging.info("%d genera x %d replicates, %d draws", len(point), settings.n, n_draws)
