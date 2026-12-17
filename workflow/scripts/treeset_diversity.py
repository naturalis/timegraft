"""Diversity of the samples on every replicate tree of the set, with intervals and rank stability (#146).

Each replicate is assembled from its parts, the point run's placements are replayed on it, and the metrics of
``diversity.py`` are computed. Writes one long table per metric (a replicate column, for the tools of #133),
the intervals per sample and pair of samples, the rank stability of PD, and the placement draws.
"""

import logging
import math
import sys
from collections import defaultdict
from contextlib import ExitStack
from tempfile import TemporaryDirectory
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

import dendropy

from timegraft import treeset
from timegraft.backbone import read_backbone
from timegraft.replicates import (DRAW_COLUMNS, RowWriter, Settings, assemble_parts, partition_genus_tables,
                                  rate_factor, read_parts)
from timegraft.seqio import read_tsv, write_tsv

settings = Settings.from_config(snakemake.params.settings)
cfg = snakemake.params.placement
samples = defaultdict(dict)
for row in read_tsv(snakemake.input.samples):
    samples[row["sample"]][row["unit_id"]] = samples[row["sample"]].get(row["unit_id"], 0) + float(row.get("abundance") or 1)
placements = read_tsv(snakemake.input.units_placed) if snakemake.params.place_units else []
for path in snakemake.input.asv_placements:
    placements += read_tsv(path)
genus_units = treeset.genus_units_of(read_tsv(snakemake.input.reps))
backbones = {int(Path(p).stem): p for p in snakemake.input.backbones}

# the point values, from the tree the point diversity step used
point_tree = dendropy.Tree.get(path=snakemake.input.point_tree, schema="newick", preserve_underscores=True,
                               rooting="force-rooted")
point_alpha, point_beta, _ = treeset.metrics(point_tree, samples)
point = {m: {(r["sample"],): r[m] for r in point_alpha} for m in treeset.ALPHA_METRICS}
point.update({m: {(r["sample_a"], r["sample_b"]): r[m] for r in point_beta} for m in treeset.BETA_METRICS})

values = {m: defaultdict(list) for m in treeset.METRIC_COLUMNS}
pd_by_sample = defaultdict(dict)
outcomes = defaultdict(int)
singles = {row["genus"]: row["unit_id"] for row in read_tsv(snakemake.input.singles)}
point_stems = {tip.taxon.label: float(tip.edge.length)
               for tip in read_backbone(snakemake.input.point_backbone).leaf_node_iter()}
with ExitStack() as stack:
    # the genus tables read once and split by replicate, not scanned whole for every replicate
    parts = partition_genus_tables(snakemake.input.genus, stack.enter_context(TemporaryDirectory()),
                                   settings.replicates())
    writers = {m: stack.enter_context(RowWriter(getattr(snakemake.output, m), cols))
               for m, cols in treeset.METRIC_COLUMNS.items()}
    draws_out = stack.enter_context(RowWriter(snakemake.output.draws, DRAW_COLUMNS))
    for r in settings.replicates():
        tree = assemble_parts(read_backbone(backbones[r]), read_parts(parts[r]), singles,
                              prune_empty=snakemake.params.prune_empty, cap_fraction=snakemake.params.cap_fraction,
                              point_stems=point_stems)
        factor, _ = rate_factor(settings, r)
        rows, counts = treeset.place_replicate(
            tree, placements, genus_units, settings, r, rate=snakemake.params.rate, factor=factor,
            height=cfg.get("height", "rate"), terminal_fraction=cfg.get("terminal_fraction", 0.5),
            stem_fraction=cfg.get("stem_fraction", 0.5))
        for k, v in counts.items():
            outcomes[k] += v
        for row in rows:
            draws_out.write(row)
        alpha_rows, beta_rows, missing = treeset.metrics(tree, samples)
        for row in alpha_rows:
            pd_by_sample[row["sample"]][r] = row["faith_pd"]
            for m in treeset.ALPHA_METRICS:
                values[m][(row["sample"],)].append(row[m])
                writers[m].write({"replicate": r, "sample": row["sample"], "value": row[m]})
        for row in beta_rows:
            for m in treeset.BETA_METRICS:
                values[m][(row["sample_a"], row["sample_b"])].append(row[m])
                writers[m].write({"replicate": r, "sample_a": row["sample_a"], "sample_b": row["sample_b"],
                                  "value": row[m]})
        logging.info("replicate %d: %d tips, %d unit occurrences not in the tree", r, len(tree.leaf_nodes()),
                     sum(len(u) for u in missing.values()))
intervals = []
for m in treeset.METRIC_COLUMNS:
    intervals += treeset.summarise(m, values[m], {k: v for k, v in point[m].items() if not math.isnan(v)})
write_tsv(snakemake.output.intervals, intervals, treeset.INTERVAL_COLUMNS)
write_tsv(snakemake.output.ranks, treeset.rank_stability(pd_by_sample), treeset.RANK_COLUMNS)
logging.info("%d replicates, %d samples; placements replayed: %s", settings.n, len(samples), dict(outcomes))
