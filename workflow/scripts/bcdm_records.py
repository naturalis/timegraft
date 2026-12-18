"""Filter a BOLD data package (BCDM TSV) into a record table."""

import logging
import sys

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from pathlib import Path

from timegraft.bcdm import convert
from timegraft.seqio import write_tsv

taxa = {rank: set(names if isinstance(names, list) else [names]) for rank, names in snakemake.params.taxa.items()}
counts = convert(snakemake.input[0], snakemake.output.records, marker=snakemake.params.marker, taxa=taxa,
                 countries=set(snakemake.params.countries) or None)
logging.info("%s", counts)
# what the run read, with the marker it filtered on (#210)
write_tsv(snakemake.output.source, [{"file": Path(snakemake.input[0]).name, "marker": snakemake.params.marker,
                                      **counts}], ["file", "marker", *counts])
