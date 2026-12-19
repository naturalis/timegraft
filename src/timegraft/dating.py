"""Dating a rooted genus subtree: the crown age and the ages of the nodes below it.

The crown age C of a genus lies between bounds: not younger than the age
from the barcodes (mean root-to-tip distance over a substitution rate), which
saturation makes a minimum, and not older than a fraction of the stem age S or
a TimeTree estimate for the genus, with a minimum and maximum from the user's
table where given. A point age in that table is used as it is. The age within
the bounds is the minimum itself, the midpoint of the range on a log scale, or
the TimeTree age where TimeTree gives one below the stem and the midpoint
otherwise (issue #42).
Bounds replace the earlier rule that accepted or rejected a TimeTree age at a
threshold (issue #36), and both bounds are recorded so that diversity can be
computed at either end.

Below the crown, node ages come from mean path length (MPL, Britton et al.
2002) or LSD2, both of which assume a clock within the genus. Penalised
likelihood (``chronos`` in ape) is available but is not the default: on the
Iberian genera it changed within-genus branch lengths little, and it cannot
estimate the crown age itself (docs/science/results/2026-11-dating.md).
"""

from __future__ import annotations

import math

import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import dendropy


@dataclass
class CrownAge:
    age: float
    # table | rate | fraction | midpoint | timetree; rate and fraction are followed by the
    # bound that was applied, if any: _capped (stem age), _timetree_max,
    # _table_max, _table_min, _barcode_max; midpoint_barcode_max (#79)
    source: str
    timetree: float | None = None  # the TimeTree estimate for the genus, if any
    barcode: float | None = None  # the age from the barcodes before any bound
    lower: float | None = None  # the youngest crown age the sources allow (None: no lower bound)
    upper: float | None = None  # the oldest
    upper_source: str = ""  # stem | timetree | table | barcodes (#79)
    # TimeTree crown against the barcodes (#54): plausible | implausible | "" (not tested), the ratio of the
    # TimeTree crown to the age from the barcodes, and the largest ratio rate and saturation can explain
    plausibility: str = ""
    timetree_ratio: float | None = None
    ratio_allowed: float | None = None
    # the saturation factor of the test or the barcode cap was at its cap (#136): the genus is at or near the plateau
    saturation_capped: bool = False
    # the bound the midpoint is taken against: the upper bound before the barcode cap of #79 (tree sets draw
    # between ``lower`` and it, then clip at ``upper``, as the point age is; #144)
    centre: float | None = None


def mean_root_to_tip(tree: dendropy.Tree) -> float:
    leaves = tree.leaf_nodes()
    if not leaves:
        return 0.0
    total = 0.0
    for leaf in leaves:
        node, path = leaf, 0.0
        while node.parent_node is not None:
            path += node.edge.length or 0.0
            node = node.parent_node
        total += path
    return total / len(leaves)


def _table_entry(value) -> dict[str, float | None]:
    """A table entry as {age, min, max}; a bare number is a point age."""
    if isinstance(value, Mapping):
        return {k: (None if value.get(k) in (None, "") else float(value[k])) for k in ("age", "min", "max")}
    return {"age": float(value), "min": None, "max": None}


def saturation_factor(distance: float, plateau: float, cap: float = 0.9) -> float:
    """How much larger the true distance can be than ``distance`` if distances saturate at ``plateau``.

    With saturation as d = plateau * (1 - exp(-D / plateau)), the true
    distance is D = -plateau * ln(1 - d / plateau); the factor is D / d. It
    is near 1 for small distances, where saturation cannot hide age, and
    grows without bound as the distance nears the plateau.

    The factor is kept finite (#136): from ``cap`` times the plateau on, it
    stays at its value there, -ln(1 - cap) / cap (2.56 for 0.9). A genus at
    or beyond the plateau shows that the plateau, fitted to the Iberian
    genera, is not its own; it is treated as if it were at ``cap`` of its own
    plateau. Without the cap the factor was infinite from the plateau on,
    which switched off the "too old" half of the plausibility test and the
    barcode cap (#79) for exactly the oldest, most divergent genera.

    0.9 is a convention, not an estimate: on the Iberian reference run caps
    from 0.8 to 0.99 change no crown age. #83 is to derive it from a
    per-class plateau and its uncertainty, or record why 0.9 stays.
    """
    if not 0 < cap < 1:
        raise ValueError(f"the saturation cap is a fraction of the plateau between 0 and 1, not {cap!r}")
    if distance <= 0:
        return 1.0
    distance = min(distance, cap * plateau)
    return -plateau * math.log(1 - distance / plateau) / distance


def saturation_capped(distance: float, plateau: float, cap: float = 0.9) -> bool:
    """Whether :func:`saturation_factor` is at its cap for this distance (#136)."""
    return distance >= cap * plateau


PLAUSIBILITY_KEYS = ("saturation", "saturation_cap", "rate_factor", "young_factor")


def plausibility_for(plausibility: Mapping | None, taxa: Mapping[str, str] | None) -> tuple[dict, str]:
    """The plausibility settings of one genus, with the per-taxon values of ``by_taxon`` applied (#83).

    ``by_taxon`` maps a rank to {name: {setting: value}}, e.g. ``{"class": {"Insecta": {"saturation": 0.133}}}``;
    only the settings in ``PLAUSIBILITY_KEYS`` can differ per taxon. The most specific rank of ``taxa`` that has
    an entry wins (genus, family, order, class, phylum). Returns the settings without ``by_taxon`` and where they
    came from: ``rank:name``, or ``default``.
    """
    from .rates import RANKS

    base = {k: v for k, v in (plausibility or {}).items() if k != "by_taxon"}
    by_taxon = (plausibility or {}).get("by_taxon") or {}
    unknown = set(by_taxon) - set(RANKS)
    if unknown:
        raise ValueError(f"plausibility.by_taxon has unknown ranks {sorted(unknown)}; use {list(RANKS)}")
    for rank in RANKS:
        name = ((taxa or {}).get(rank) or "").strip()
        values = (by_taxon.get(rank) or {}).get(name) if name else None
        if values:
            bad = set(values) - set(PLAUSIBILITY_KEYS)
            if bad:
                raise ValueError(f"plausibility.by_taxon.{rank}.{name}: only {list(PLAUSIBILITY_KEYS)} can differ "
                                 f"per taxon, not {sorted(bad)}")
            return {**base, **values}, f"{rank}:{name}"
    return base, "default"


def taxa_from_source(source: str | None) -> dict[str, str]:
    """``class:Insecta`` -> ``{"class": "Insecta"}``; the inverse of the source :func:`plausibility_for` returns."""
    rank, _, name = (source or "").partition(":")
    return {rank: name} if name else {}


def timetree_plausibility(timetree_age: float, barcode_age: float, distance: float, rate_factor: float = 10.0,
                          plateau: float = 0.15, young_factor: float = 3.0,
                          cap: float = 0.9) -> tuple[str, float, float]:
    """Can the barcodes be this young if the crown is as old as TimeTree says? (#54)

    The age from the barcodes (mean root-to-tip distance over the rate) is a
    minimum, too young for two reasons: the genus may evolve more slowly than
    the rate (up to ``rate_factor`` times; COI rates differ by about an
    order of magnitude between sponges or anthozoans and insects), and
    distances saturate (``saturation_factor``, finite from ``cap`` of the
    plateau on; #136). A TimeTree crown older than
    both together allow is ``implausible``. The other way round, the barcode
    age can only be too old if the genus evolves faster than the rate; a
    TimeTree crown more than ``young_factor`` times younger than the barcode
    age is ``implausible_young``: TimeTree knew too few of the species
    queried, which then do not span the crown. Returns the verdict
    (``plausible`` otherwise), the ratio and the largest ratio allowed.
    """
    ratio = timetree_age / barcode_age if barcode_age > 0 else math.inf
    allowed = rate_factor * saturation_factor(distance, plateau, cap)
    if ratio > allowed:
        return "implausible", ratio, allowed
    if young_factor and ratio < 1 / young_factor:
        return "implausible_young", ratio, allowed
    return "plausible", ratio, allowed


def crown_age(
    genus: str,
    stem_age: float,
    tree: dendropy.Tree,
    known: Mapping[str, object],
    method: str = "rate",
    rate: float | None = None,
    fraction: float | None = None,
    cap_fraction: float = 0.9,
    suggested: Mapping[str, float] | None = None,
    timetree_bound: str = "max",
    estimate: str = "minimum",
    plausibility: Mapping | None = None,
    n_units: int | None = None,
    n_species: int | None = None,
    distance: float | None = None,
) -> CrownAge:
    """Choose the crown age for one genus, and the range the sources allow.

    ``distance`` is the mean root-to-tip distance of ``tree``, for a caller that has it but not the tree (tree
    sets, #144); ``tree`` is then not used.

    ``known`` is the user's table: per genus a point age, or a mapping with
    ``age``, ``min`` and ``max``. A point age is used as it is (below the stem
    age). Otherwise the crown age lies between two bounds.

    The upper bound is the smallest of ``cap_fraction`` of the stem age, the
    TimeTree estimate in ``suggested`` (``timetree_bound`` "max"; "none"
    ignores it) and ``max`` of the table, which replaces TimeTree. The TimeTree
    estimate is the MRCA of the species TimeTree knows under the genus name:
    about right for a natural group, far too old for a genus that is not one,
    so it can only lower an age, never raise it.

    The lower bound (method ``rate``) is the age from the barcodes: the mean
    root-to-tip distance over ``rate``, in substitutions per site per million
    years per lineage. Distances saturate, also within genera, so with a rate
    from young calibrations this is a minimum, not an estimate. ``min`` of the
    table raises it. Method ``fraction`` has no lower bound of its own.

    ``estimate`` picks the age within the bounds:

    - ``minimum``: the age from the barcodes (or ``fraction`` of the stem
      age), moved to the nearest bound it violates;
    - ``midpoint`` (method ``rate``): the geometric mean of the two bounds,
      which is the age with the smallest worst-case relative error;
    - ``timetree_midpoint``: the TimeTree age where it is the upper bound
      (below ``cap_fraction`` of the stem age, and no table bounds), even if
      the barcode minimum is older; otherwise ``midpoint`` (method ``rate``)
      or ``minimum`` (method ``fraction``, which has no lower bound).
      TimeTree aggregates published timetrees and is the best estimate there
      is where it covers a genus; the midpoint is the best rate-free estimate
      where it does not.

    Where bounds conflict, the upper bound wins.

    ``plausibility`` (method ``rate`` only; ``enabled``, ``rate_factor``,
    ``saturation``) tests a TimeTree crown against the barcodes
    (:func:`timetree_plausibility`). An implausible one is still an upper
    bound, but with ``timetree_midpoint`` no longer the estimate: the age is
    the midpoint between the barcode age and it (``midpoint_timetree_demoted``).
    One far younger than the barcode age is not used at all (the bounds are
    as without TimeTree; ``plausibility`` ``implausible_young``).
    The holistic analysis found such crowns where the genus is not a natural
    group, or where the global genus is far older than the species sampled.

    The same allowance also bounds the crown where nothing but the stem does
    (``plausibility.barcode_cap``, method ``rate``; #79): the upper bound is
    then the smaller of ``cap_fraction`` of the stem age and the barcode age
    times ``rate_factor`` and the saturation factor (``upper_source``
    ``barcodes``). The saturation factor is finite (``saturation_cap``,
    0.9 of the plateau; #136), so both checks also apply to genera at or
    beyond the plateau; ``saturation_capped`` records where it was at its cap. The midpoint is still that of the barcode age and the stem
    bound, moved down to the barcode bound only where it lies above it
    (``midpoint_barcode_max``): the barcode bound is a worst case, and
    midpoints centred on it came out too young against TimeTree. The crown dated is that of the sampled units, so a genus
    whose full crown is old but whose units are close is young here; a stem
    age is a bound on the full genus, often a loose one (a polytomy, an
    interpolated node). Where the units lump species (``n_species`` above
    ``n_units``), COI evolves too slowly to tell the species apart, the rate
    may be slower than ``rate_factor`` allows, and the cap is not applied.
    Where a TimeTree crown bounds the crown, or the table gives the genus any
    bound (a minimum included), it is not applied either: those are evidence
    about the node itself.
    """
    if timetree_bound not in ("max", "none"):
        raise ValueError(f"unknown timetree_bound {timetree_bound!r}; use 'max' or 'none'")
    if estimate not in ("minimum", "midpoint", "timetree_midpoint"):
        raise ValueError(f"unknown crown age estimate {estimate!r}; use 'minimum', 'midpoint' or 'timetree_midpoint'")
    cap = cap_fraction * stem_age
    tt = (suggested or {}).get(genus)
    entry = _table_entry(known[genus]) if genus in known else {"age": None, "min": None, "max": None}
    if entry["age"] is not None:
        age, source = (entry["age"], "table") if entry["age"] < stem_age else (cap, "table_capped")
        return CrownAge(age, source, tt, lower=age, upper=age, upper_source="table")

    if method == "rate":
        if not rate:
            raise ValueError("crown age method 'rate' needs a rate")
        own = (mean_root_to_tip(tree) if distance is None else distance) / rate
    elif method == "fraction":
        if fraction is None:
            raise ValueError("crown age method 'fraction' needs a fraction")
        if estimate == "midpoint":
            raise ValueError("crown age estimate 'midpoint' needs a lower bound, so method 'rate'")
        own = fraction * stem_age
    else:
        raise ValueError(f"unknown crown age method {method!r}")

    test = {}
    plausibility = dict(plausibility or {})
    plateau = float(plausibility.get("saturation", 0.15))
    sat_cap = float(plausibility.get("saturation_cap", 0.9))
    if distance is None:
        distance = mean_root_to_tip(tree)
    if method == "rate" and tt is not None and plausibility.get("enabled", True) and plausibility:
        verdict, ratio, allowed = timetree_plausibility(tt, own, distance,
                                                        float(plausibility.get("rate_factor", 10.0)),
                                                        plateau,
                                                        float(plausibility.get("young_factor", 3.0)),
                                                        sat_cap)
        test = dict(plausibility=verdict, timetree_ratio=ratio, ratio_allowed=allowed,
                    saturation_capped=saturation_capped(distance, plateau, sat_cap))
    # a TimeTree crown far younger than the barcodes is no bound at all: its species did not span the crown
    tt_bound = None if test.get("plausibility") == "implausible_young" else tt

    upper, upper_source = cap, "stem"
    table_min = None
    tabled = entry["min"] is not None or entry["max"] is not None
    if tabled:
        if entry["max"] is not None and entry["max"] < upper:
            upper, upper_source = entry["max"], "table"
        table_min = entry["min"]
    elif tt_bound is not None and timetree_bound == "max" and tt_bound < upper:
        upper, upper_source = tt_bound, "timetree"
    # where only the stem bounds the crown, the barcodes bound it too, unless the units lump species (#79); the
    # midpoint is still taken against the stem bound (``centre``), and only moved down to the barcode bound where
    # it lies above it: centred on the barcode bound, midpoints came out too young against TimeTree
    centre = upper
    lumped = n_species is not None and n_units is not None and n_species > n_units
    # not where the table gives the genus any bound, a minimum included: the table's ages are evidence about
    # the crown itself, and a barcode bound below a table minimum would override it
    if (upper_source == "stem" and not tabled and method == "rate" and plausibility
            and plausibility.get("enabled", True)
            and plausibility.get("barcode_cap", False) and not lumped and own > 0):
        allowed = float(plausibility.get("rate_factor", 10.0)) * saturation_factor(distance, plateau, sat_cap)
        test["saturation_capped"] = test.get("saturation_capped", False) or saturation_capped(distance, plateau, sat_cap)
        if own * allowed < upper:
            upper, upper_source = own * allowed, "barcodes"
    suffix = {"stem": "capped", "timetree": "timetree_max", "table": "table_max", "barcodes": "barcode_max"}[upper_source]

    lower = own if method == "rate" else None
    if table_min is not None:
        lower = table_min if lower is None else max(lower, table_min)
    if lower is not None:
        lower = min(lower, upper)
    bounds = dict(lower=lower, upper=upper, upper_source=upper_source, centre=centre)

    if estimate == "timetree_midpoint":
        if upper_source == "timetree":
            if test.get("plausibility") == "implausible":
                return CrownAge((lower * upper) ** 0.5, "midpoint_timetree_demoted", tt, own, **bounds, **test)
            return CrownAge(upper, "timetree", tt, own, **bounds, **test)
        estimate = "midpoint" if method == "rate" else "minimum"
    if own > upper:
        return CrownAge(upper, f"{method}_{suffix}", tt, own, **bounds, **test)
    if table_min is not None and own < table_min:
        if table_min >= upper:
            return CrownAge(upper, f"{method}_{suffix}", tt, own, **bounds, **test)
        if estimate == "minimum":
            return CrownAge(table_min, f"{method}_table_min", tt, own, **bounds, **test)
    if estimate == "midpoint":
        age = (lower * centre) ** 0.5
        if age > upper:  # the midpoint against the stem is older than the barcodes allow (#79)
            return CrownAge(upper, "midpoint_barcode_max", tt, own, **bounds, **test)
        return CrownAge(age, "midpoint", tt, own, **bounds, **test)
    return CrownAge(own, method, tt, own, **bounds, **test)


def mpl_ultrametric(tree: dendropy.Tree, root_age: float) -> dendropy.Tree:
    """Make ``tree`` ultrametric with its root at ``root_age``, in place."""
    count: dict[dendropy.Node, int] = {}
    total: dict[dendropy.Node, float] = {}
    height: dict[dendropy.Node, int] = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            count[node], total[node], height[node] = 1, 0.0, 0
            continue
        count[node], total[node], height[node] = 0, 0.0, 0
        for child in node.child_node_iter():
            count[node] += count[child]
            total[node] += total[child] + count[child] * (child.edge.length or 0.0)
            height[node] = max(height[node], height[child] + 1)

    root = tree.seed_node
    mpl_root = total[root] / count[root]
    age: dict[dendropy.Node, float] = {root: root_age}
    for node in tree.preorder_node_iter():
        if node is root:
            continue
        parent_age = age[node.parent_node]
        if node.is_leaf():
            age[node] = 0.0
        else:
            if mpl_root > 0:
                guess = root_age * (total[node] / count[node]) / mpl_root
            else:
                guess = root_age * height[node] / height[root]
            # keep ages strictly decreasing towards the tips
            age[node] = min(guess, parent_age * (1.0 - 1e-6))
        node.edge.length = parent_age - age[node]
    root.edge.length = None
    return tree


def lsd2_ultrametric(
    tree: dendropy.Tree, root_age: float, seq_length: int = 650, executable: str = "lsd2"
) -> dendropy.Tree:
    """Date ``tree`` with LSD2 (To et al. 2016): tips at 0, the root fixed at ``root_age``.

    LSD2 fits a strict-clock least-squares model with variances that
    down-weight long branches. Trees with fewer than three tips are dated
    with mean path length, which gives the same answer there.
    """
    leaves = tree.leaf_nodes()
    if len(leaves) < 3:
        return mpl_ultrametric(tree, root_age)
    exe = shutil.which(executable) or (executable if Path(executable).exists() else None)
    if exe is None:
        raise RuntimeError(f"{executable} not found; build it with the build_lsd2 rule or use dating method 'mpl'")
    names = {leaf.taxon.label: f"t{i}" for i, leaf in enumerate(leaves)}
    back = {v: k for k, v in names.items()}
    work = tree.clone(depth=2)
    for leaf in work.leaf_node_iter():
        leaf.taxon.label = names[leaf.taxon.label]
    for edge in work.postorder_edge_iter():
        if edge.length is not None and edge.length < 0:
            edge.length = 0.0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "in.nwk").write_text(work.as_string(schema="newick", suppress_rooting=True).strip() + "\n")
        (tmp / "dates.txt").write_text(f"{len(names)}\n" + "".join(f"{n} 0\n" for n in names.values()))
        subprocess.run(
            [exe, "-i", "in.nwk", "-d", "dates.txt", "-a", str(-root_age), "-s", str(seq_length), "-o", "out"],
            cwd=tmp, check=True, capture_output=True, text=True,
        )
        nexus = (tmp / "out.date.nexus").read_text()
    line = next(l for l in nexus.splitlines() if l.strip().startswith("tree "))
    newick = re.sub(r"\[&[^\]]*\]", "", line.split("=", 1)[1]).strip()
    dated = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted", preserve_underscores=True)
    for leaf in dated.leaf_node_iter():
        leaf.taxon.label = back[leaf.taxon.label]
    dated.seed_node.edge.length = None
    return dated


_CHRONOS_R = """
suppressMessages(library(ape))
a <- commandArgs(TRUE)
t <- read.tree(a[1])
floor <- as.numeric(a[5])
t$edge.length[is.na(t$edge.length) | t$edge.length < floor] <- floor
if (!is.binary(t)) { t <- multi2di(t, random = FALSE); t$edge.length[t$edge.length < floor] <- floor }
set.seed(1)
ch <- suppressWarnings(chronos(t, lambda = as.numeric(a[4]), model = a[3], quiet = TRUE,
                               calibration = makeChronosCalib(t, node = "root", age.min = 1, age.max = 1)))
write.tree(ch, a[2])
"""


def chronos_ultrametric(
    tree: dendropy.Tree,
    root_age: float,
    model: str = "correlated",
    lam: float = 1.0,
    floor: float = 1e-5,
    executable: str = "Rscript",
) -> dendropy.Tree:
    """Date ``tree`` by penalised likelihood with ``chronos`` (ape; Paradis 2013), the root fixed at ``root_age``.

    An option, not the default. With all tips at the present, penalised
    likelihood has no information on the root age (only on the ages of the
    nodes below it), so the root is fixed here as for the other methods.
    Branches shorter than ``floor`` (zero or negative BioNJ lengths) are set to
    it, as ``chronos`` cannot handle them. Trees with fewer than four tips are
    dated with mean path length.
    """
    leaves = tree.leaf_nodes()
    if len(leaves) < 4:
        return mpl_ultrametric(tree, root_age)
    if model not in ("correlated", "relaxed", "discrete", "clock"):
        raise ValueError(f"unknown chronos model {model!r}")
    exe = shutil.which(executable)
    if exe is None:
        raise RuntimeError(f"{executable} not found; install R with the ape package or use dating method 'mpl'")
    names = {leaf.taxon.label: f"t{i}" for i, leaf in enumerate(leaves)}
    back = {v: k for k, v in names.items()}
    work = tree.clone(depth=2)
    for leaf in work.leaf_node_iter():
        leaf.taxon.label = names[leaf.taxon.label]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "in.nwk").write_text(work.as_string(schema="newick", suppress_rooting=True).strip() + "\n")
        (tmp / "chronos.R").write_text(_CHRONOS_R)
        result = subprocess.run(
            [exe, "chronos.R", "in.nwk", "out.nwk", model, str(lam), str(floor)],
            cwd=tmp, capture_output=True, text=True,
        )
        if result.returncode != 0 or not (tmp / "out.nwk").exists():
            raise RuntimeError(f"chronos failed: {result.stderr.strip()[-500:]}")
        newick = (tmp / "out.nwk").read_text()
    dated = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted", preserve_underscores=True)
    for leaf in dated.leaf_node_iter():
        leaf.taxon.label = back[leaf.taxon.label]
    # chronos returns ages relative to a root at 1, and tips within rounding of the present
    height = max(leaf.distance_from_root() for leaf in dated.leaf_node_iter())
    for edge in dated.postorder_edge_iter():
        if edge.length is not None:
            edge.length *= root_age / height
    dated.seed_node.edge.length = None
    for leaf in dated.leaf_node_iter():  # close the rounding gap so that the tree is exactly ultrametric
        leaf.edge.length += root_age - leaf.distance_from_root()
    return dated


def is_ultrametric(tree: dendropy.Tree, tolerance: float = 1e-6) -> bool:
    depths = []
    for leaf in tree.leaf_node_iter():
        node, path = leaf, 0.0
        while node.parent_node is not None:
            path += node.edge.length or 0.0
            node = node.parent_node
        depths.append(path)
    return max(depths) - min(depths) <= tolerance * max(1.0, max(depths))


def root_age(tree: dendropy.Tree) -> float:
    leaf = next(tree.leaf_node_iter())
    node, path = leaf, 0.0
    while node.parent_node is not None:
        path += node.edge.length or 0.0
        node = node.parent_node
    return path
