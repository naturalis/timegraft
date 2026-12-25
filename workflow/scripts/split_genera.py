"""Split genera that a published phylogeny shows not to be one clade into graft units (#151)."""

import logging
import sys
from collections import Counter

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft import graftunits
from timegraft.otol_static import SynthTree, Taxonomy, synthesis_support
from timegraft.placement import vsearch_hits
from timegraft.seqio import RECORD_COLUMNS, read_records, write_tsv
from timegraft.units import longest

records = read_records(snakemake.input.records)
species = graftunits.species_of_units(records)
taxonomy = Taxonomy(snakemake.input.taxonomy, set(species), context=snakemake.params.context)
synth = SynthTree(snakemake.input.synth)
cfg = snakemake.params.placement
by_unit = {}
for record in records:
    by_unit.setdefault(record["unit_id"], []).append(record)


def nearest(queries, refs):
    """The best hit of each BIN among the others of its genus, by the search that places units (#151)."""
    def sequences(units):
        return [(u, longest(by_unit[u])["sequence"]) for u in units]

    hits = vsearch_hits(sequences(queries), sequences(refs), min_identity=cfg["place_identity"],
                        query_cov=cfg.get("query_cov", 0.9), maxaccepts=cfg.get("maxaccepts", 20),
                        threads=snakemake.threads)
    return {q: min(found, key=lambda h: (-h[1], h[0])) for q, found in hits.items()}


units, members = graftunits.split(
    species, synth, taxonomy, lambda labels: synthesis_support(snakemake.input.annotations, labels), nearest)
write_tsv(snakemake.output.units, units, graftunits.UNIT_COLUMNS)
write_tsv(snakemake.output.members, members, graftunits.MEMBER_COLUMNS)
write_tsv(snakemake.output.records, graftunits.rename(records, members),
          list(records[0]) if records else RECORD_COLUMNS)
logging.info("%d of %d genera split, into %d graft units; %d units in them, by %s", len({u["genus"] for u in units}),
             len(species), len(units), len(members), dict(Counter(m["assigned_by"] for m in members)))
