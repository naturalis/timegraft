"""timegraft: dated barcode trees for phylogenetic diversity.

A dated backbone (genera at the tips) supplies topology and ages. Barcode
reference units (BINs for COI, UNITE species hypotheses for ITS) are built
into one dated subtree per genus, which is then grafted onto the backbone.
"""

__version__ = "0.1.0"

import sys

# DendroPy reads a Newick with one or more calls per level, and a tree with many placed units is thousands of levels
# deep (2,931 in the first BOLD build, #152): Python's default of 1,000 calls stops at such a tree.
sys.setrecursionlimit(max(sys.getrecursionlimit(), 100_000))
