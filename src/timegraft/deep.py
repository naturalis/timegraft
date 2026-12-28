"""Reading trees that are thousands of levels deep.

DendroPy reads a Newick with one call per level, and Python stops at 1,000 calls. The tree of the first BOLD build is
2,931 levels deep (#152), because units are placed next to units that were placed before them.
"""

from __future__ import annotations

import sys
from contextlib import contextmanager
from typing import Iterator

LEVELS = 10_000   # over three times that depth; a call needs so little stack that this is far from exhausting it


@contextmanager
def deep_trees() -> Iterator[None]:
    """Allow ``LEVELS`` nested calls, and put the limit back after. For the entry points of the tools that read whole
    trees, as a decorator; importing timegraft changes nothing for other code. A deeper tree still ends in a
    ``RecursionError``."""
    before = sys.getrecursionlimit()
    sys.setrecursionlimit(max(before, LEVELS))
    try:
        yield
    finally:
        sys.setrecursionlimit(before)
