"""Read a UNITE release into a record table, and record which release it was (#113)."""

import logging
import sys

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.unite import convert, write_source

taxa = {rank: set(names if isinstance(names, list) else [names]) for rank, names in snakemake.params.taxa.items()}
counts = convert(snakemake.input[0], snakemake.output.records, taxa=taxa,
                 max_per_unit=snakemake.params.max_per_unit)
write_source(snakemake.output.source, snakemake.input[0], snakemake.params.release, counts)
logging.info("%s", counts)
