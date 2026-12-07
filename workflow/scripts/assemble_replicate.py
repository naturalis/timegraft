"""A whole replicate tree, grafted from its parts (#142)."""

import logging
import sys
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.replicates import assemble, newick

r = int(Path(snakemake.input.backbone).stem)
tree = assemble(snakemake.input.backbone, snakemake.input.genus, snakemake.input.singles, r,
                prune_empty=snakemake.params.prune_empty)
Path(snakemake.output[0]).write_text(newick(tree))
logging.info("replicate %d: %d tips", r, len(tree.leaf_nodes()))
