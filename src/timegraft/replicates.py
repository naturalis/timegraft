"""Tree sets: a replicate dimension on top of the point tree (#142, epic #129).

A run with ``replicates.n`` > 0 writes, beside the point tree, ``n`` replicate trees. Each replicate is one draw
from the uncertainty that timegraft otherwise collapses to a single value. The sources of uncertainty (TimeTree's
times, interpolated backbone ages, crown ages within their bounds, genus roots and topologies, ...) are added by
#143 and #144; this module is the machinery they plug into:

- **seeds** derived from the run seed per replicate and per scope (the backbone, or one genus), so that one genus
  can be redrawn without changing any other, and a replicate does not depend on the order genera are processed;
- **sources**, registered by name, each switched on or off in the configuration, so that #146 can switch on one
  source at a time; a source that is off returns the central value and records nothing;
- **draws**, recorded per replicate, scope and source (``replicates/draws/``), with the seed they came from;
- **storage by parts**: a backbone per replicate (``replicates/backbone/<r>.tre``) and the genus subtrees of all
  replicates per shard (``replicates/genus/shard_<i>.tsv.gz``), because whole trees for a million tips times 100
  replicates are too large to store and ship;
- **assembly** of a whole replicate tree, or of the subtree for a list of taxa, from those parts (``assemble``).

The point tree stays the default output, built from the central value of every draw. With ``replicates.n: 0``
nothing here runs, and every output is as before.

Expensive inputs are computed once, for the point tree, and reused by every replicate: alignments, distance
matrices and genus trees (in the point shard tables), VSEARCH hits and TimeTree answers (in the backbone tables).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import math
import random
import sys
from dataclasses import dataclass, field
from pathlib import Path
from statistics import NormalDist
from typing import TYPE_CHECKING, Callable, Iterable

if TYPE_CHECKING:  # imported where used, so that the Snakefile can read the settings without DendroPy
    import dendropy

# Sources of uncertainty that can be sampled, by name, with what they draw. Filled by #143 (backbone) and #144
# (genus); a name in the configuration that is not here is refused, so that a typo cannot switch nothing on.
SOURCES: dict[str, str] = {}

DRAW_COLUMNS = ("replicate", "scope", "source", "quantity", "central", "value", "seed")
GENUS_COLUMNS = ("replicate", "genus", "seed", "crown_age", "newick")
SEED_COLUMNS = ("replicate", "seed")


def register_source(name: str, description: str) -> None:
    """Make a source of uncertainty known, so that the configuration may switch it on."""
    if name in SOURCES and SOURCES[name] != description:
        raise ValueError(f"source {name!r} is already registered")
    SOURCES[name] = description


def derive_seed(*parts) -> int:
    """A 63-bit seed from the run seed and any number of labels, stable across runs, platforms and orders.

    ``derive_seed(run_seed, r)`` is the seed of replicate ``r``; ``derive_seed(run_seed, r, "genus", "Alpha")``
    that of genus Alpha in it. Python's ``hash`` is salted per process and so cannot be used.
    """
    text = "\x1f".join(str(p) for p in parts).encode()
    return int.from_bytes(hashlib.sha256(text).digest()[:8], "big") >> 1


def label(r: int, n: int) -> str:
    """The file name part of replicate ``r``: zero-padded to the width of ``n``, at least 3 digits."""
    return f"{r:0{max(3, len(str(n)))}d}"


CROWN_DISTRIBUTIONS = ("log_uniform", "exponential")


@dataclass
class Settings:
    """The ``replicates`` block of the configuration."""

    n: int = 0
    seed: int = 1
    sources: dict[str, bool] = field(default_factory=dict)
    # backbone_interpolation: sd of the log age around the pure-birth position; the median error factor 1.30 of
    # pure-birth interpolation on held-out TimeTree ages (#16) is ln(1.30) / 0.6745 = 0.39. Held-out coverage
    # barely depends on it once the draws are cut symmetrically (#145: 94.2% at 0.39, 94.6% at 0.5)
    interpolation_sigma: float = 0.39
    # backbone_timetree: the calibration sigmas of the fit times this, as the spread of a calibration's draw; the
    # fit's weights are relative, so the point tree does not depend on it (#145)
    sigma_scale: float = 1.0
    # backbone_timetree: the draw of a calibration whose sigma comes from TimeTree's interval is this much wider,
    # and that of an age from enclosing taxa this much wider than its own evidence, in place of the fit's 2;
    # chosen so that 95% intervals hold 95% of held-out TimeTree ages on the reference run (#145)
    interval_sigma_factor: float = 1.75
    higher_taxa_sigma_factor: float = 1.0
    # genus_crowns: sd of the log crown age around a TimeTree crown, which comes without an interval: the median
    # spread of the draws of the 49 backbone calibrations younger than 30 Myr, as calibrated on held-out ages (#145)
    timetree_crown_sigma: float = 0.4
    # genus_rate: the shared rate is the configured one times a factor drawn log-uniformly between 1 / range and
    # range; 1.9 around 0.0115 gives 0.0061 to 0.0219 per lineage per Myr, spanning the published arthropod COI
    # rates (0.006 in cave beetles to 0.0177 in tenebrionids, Papadopoulou et al. 2010; 0.007 in snapping
    # shrimp across the Isthmus of Panama) and the 95% interval Marshall et al. (2012) put on 0.0115 (#145)
    rate_range: float = 1.9
    # genus_crowns: how a midpoint crown is drawn between the barcode age and its upper bound: log-uniformly, or
    # from an exponential offset at the barcode age (the hard-minimum calibration prior of BEAST; Ho and Phillips
    # 2009), its mean set so that its median is the point crown. Where TimeTree's genus crowns fall in that range
    # fits the exponential far better (#145: AIC 24.7 lower, within each genus's selection window)
    crown_distribution: str = "exponential"
    # backbone draws: no genus stem younger than its crown's lower bound over crown_age.cap_fraction, so that a
    # drawn backbone leaves room for the crown the barcodes allow. On the reference run it ends the squeezing of
    # 77 genera per replicate and changes PD intervals by under 0.5% (#146)
    stem_floor: bool = True

    @classmethod
    def from_config(cls, block: dict | None) -> "Settings":
        block = dict(block or {})
        n = _whole(block.get("n", 0), "replicates.n")
        seed = _whole(block.get("seed", 1), "replicates.seed")
        if n < 0:
            raise ValueError(f"replicates.n must be at least 0, not {n}")
        sources = dict(block.get("sources") or {})
        unknown = sorted(set(sources) - set(SOURCES))
        if unknown:
            known = ", ".join(sorted(SOURCES)) or "none yet"
            raise ValueError(f"unknown replicates.sources: {', '.join(unknown)} (known: {known})")
        numbers = {}
        for key, minimum in (("interpolation_sigma", 0.0), ("timetree_crown_sigma", 0.0), ("rate_range", 1.0),
                             ("sigma_scale", 0.0), ("interval_sigma_factor", 0.0),
                             ("higher_taxa_sigma_factor", 0.0)):
            value = block.get(key, getattr(cls, key))
            try:
                numbers[key] = float(value)
            except (TypeError, ValueError):
                raise ValueError(f"replicates.{key} must be a number, not {value!r}")
            if not (math.isfinite(numbers[key]) and numbers[key] >= minimum):
                raise ValueError(f"replicates.{key} must be a finite number of at least {minimum:g}, not {numbers[key]}")
        distribution = str(block.get("crown_distribution", cls.crown_distribution))
        if distribution not in CROWN_DISTRIBUTIONS:
            raise ValueError(f"replicates.crown_distribution must be one of {', '.join(CROWN_DISTRIBUTIONS)}, "
                             f"not {distribution!r}")
        return cls(n=n, seed=seed, sources={k: _switch(v, f"replicates.sources.{k}") for k, v in sources.items()},
                   crown_distribution=distribution,
                   stem_floor=_switch(block.get("stem_floor", cls.stem_floor), "replicates.stem_floor"), **numbers)

    @property
    def enabled(self) -> bool:
        return self.n > 0

    def on(self, source: str) -> bool:
        if source not in SOURCES:
            raise KeyError(f"unknown source {source!r}")
        return bool(self.sources.get(source, False))

    def replicates(self) -> range:
        return range(1, self.n + 1)


def _whole(value, name: str) -> int:
    """A whole number; text such as "2" is accepted, as Snakemake's --config passes values as text."""
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a whole number, not {value!r}")
    if isinstance(value, str) and value.strip().lstrip("-").isdigit():
        return int(value)
    if isinstance(value, int):
        return value
    raise ValueError(f"{name} must be a whole number, not {value!r}")


def _switch(value, name: str) -> bool:
    """true or false; the text "true" and "false" are accepted, as for _whole."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str) and value.strip().lower() in ("true", "false"):
        return value.strip().lower() == "true"
    raise ValueError(f"{name} must be true or false, not {value!r}")


class Draws:
    """Draws of one scope (the backbone, or one genus) in one replicate, recorded as they are made."""

    def __init__(self, settings: Settings, replicate: int, scope: str):
        self.settings, self.replicate, self.scope = settings, replicate, scope
        self.seed = derive_seed(settings.seed, replicate, scope)
        self.rows: list[dict] = []

    def rng(self, source: str, quantity: str) -> random.Random:
        """The random numbers for one quantity of ``source`` in this scope, seeded from the scope's seed.

        A stream per quantity, so that a draw does not depend on which other draws were made before it, or in
        what order: switching a source on, or a polytomy resolution adding nodes, changes no other value drawn.
        """
        return random.Random(derive_seed(self.seed, source, quantity))

    def draw(self, source: str, quantity: str, central: float, sample: Callable[[random.Random], float]) -> float:
        """``central`` if ``source`` is off, else ``sample(rng)``, recorded with the seed of this scope."""
        if not self.settings.on(source):
            return central
        value = sample(self.rng(source, quantity))
        self.rows.append({"replicate": self.replicate, "scope": self.scope, "source": source, "quantity": quantity,
                          "central": central, "value": value, "seed": self.seed})
        return value


register_source("genus_crowns",
                "per genus: the crown age between its bounds, log-uniformly between the barcode age and the bound "
                "the midpoint is taken against and then clipped as the point age is (#79), or log-normally around "
                "a TimeTree crown, cut symmetrically at the stem cap (#144)")
register_source("genus_roots",
                "per genus with other plausible roots (#34): one of them or the chosen root, each equally likely (#144)")
register_source("genus_rate",
                "per replicate: one factor on the substitution rate of every genus, log-uniform between "
                "1 / replicates.rate_range and replicates.rate_range (#144)")

register_source("genus_topologies",
                "per genus with an ML tree and bootstrap trees (#149): one bootstrap tree, each equally likely, "
                "rooted by the rule of the ML tree and dated at its own crown; in place of genus_roots for that "
                "genus in that replicate")

GENUS_SOURCES = ("genus_crowns", "genus_roots", "genus_rate", "genus_topologies")
register_source("placement_stems",
                "per unit placed on its genus's stem after grafting: where along the stem, uniformly from crown "
                "to stem, in place of halfway (#146; see treeset.place_replicate)")
ROOT_COLUMNS = ("genus", "root", "label", "distance", "crown_age", "newick", "rate", "timetree_crown")
TOPOLOGY_COLUMNS = ("genus", "tree", "distance", "crown_age", "newick")  # subtrees/topologies_<i>.tsv (#149)
# crown sources whose point age is a midpoint of two bounds (#42, #54, #79): drawn log-uniformly between them
_MIDPOINTS = ("midpoint", "midpoint_barcode_max", "midpoint_timetree_demoted")


def rate_factor(settings: Settings, replicate: int) -> tuple[float, list[dict]]:
    """The factor on every genus's substitution rate in one replicate, and its draw (``genus_rate``; #144).

    Drawn in scope ``replicate``, so every shard gets the same factor without reading another's output; the
    backbone step records it.
    """
    draws = Draws(settings, replicate, "replicate")
    f = settings.rate_range
    value = draws.draw("genus_rate", "rate_factor", 1.0, lambda rng: math.exp(rng.uniform(-math.log(f), math.log(f))))
    return value, draws.rows


@dataclass
class GenusContext:
    """What a replicate genus needs of the run to recompute its crown age as the point build does (#144)."""

    crown_cfg: dict  # the marker's crown_age block
    known: dict = field(default_factory=dict)  # the user's crown age table (``read_crown_table``)

    def crown(self, point: dict, stem: float, factor: float, distance: float, exact: dict | None = None):
        """The crown age and its bounds, from the point row of ``subtrees/shard_<i>.tsv``, under ``stem``, the
        rate times ``factor`` and a rooted tree at ``distance``.

        ``exact`` is the genus's chosen-root line of ``subtrees/roots_<i>.tsv``, which holds the rate and TimeTree
        crown at full precision; the shard rounds them (a rate to 5 decimals), so without it the crown is the
        point crown only up to that rounding (6e-5 relative on the reference run).
        """
        from timegraft.dating import crown_age, plausibility_for, taxa_from_source

        cfg = self.crown_cfg
        genus = point["genus"]
        source = exact if exact is not None else point
        rate = float(source["rate"]) if source.get("rate") else cfg.get("rate")
        if rate is not None and not (math.isfinite(float(rate)) and float(rate) > 0):
            raise ValueError(f"{genus}: the rate must be a positive number to recompute the crown, not {rate!r}")
        tt = source.get("timetree_crown")
        return crown_age(genus, stem, None, self.known, method=cfg["method"],
                         rate=rate * factor if rate else rate, fraction=cfg.get("fraction"),
                         cap_fraction=cfg.get("cap_fraction", 0.9), suggested={genus: float(tt)} if tt else {},
                         timetree_bound=cfg.get("timetree_bound", "max"), estimate=cfg.get("estimate", "minimum"),
                         plausibility=plausibility_for(cfg.get("plausibility"),
                                                       taxa_from_source(point.get("plausibility_source")))[0],
                         n_units=int(point["n_units"]),
                         n_species=int(point["n_species"]) if point.get("n_species") else None, distance=distance)


def draw_crown(settings: Settings, draws: Draws, crown, stem: float, cap_fraction: float = 0.9) -> float:
    """The crown age of one replicate genus, given its crown under this replicate's stem, rate and root (#144).

    A midpoint (of the barcode age and the stem, TimeTree or table bound) is drawn between those two, as
    ``settings.crown_distribution`` says (:func:`midpoint_sampler`), and then clipped at the barcode cap exactly
    as the point age is (#79), so the median draw is the point age. A TimeTree crown is drawn log-normally around it with ``timetree_crown_sigma``, cut at ``cap_fraction``
    of the stem and as far below in log terms, so that it stays the median. Other ages (a table, a bound alone)
    are not drawn.
    """
    if crown.source in _MIDPOINTS and crown.lower and crown.centre and crown.centre > crown.lower:
        between = midpoint_sampler(settings.crown_distribution, crown.lower, crown.centre)
        return draws.draw("genus_crowns", "crown_age", crown.age, lambda rng: min(between(rng), crown.upper))
    if crown.source == "timetree":
        cap = cap_fraction * stem
        if crown.age < cap:
            low = crown.age ** 2 / cap
            return draws.draw("genus_crowns", "crown_age", crown.age,
                              lambda rng: truncated_lognormal(rng, crown.age, settings.timetree_crown_sigma, low, cap))
    return crown.age


def midpoint_sampler(distribution: str, low: float, high: float) -> Callable[[random.Random], float]:
    """A sampler of ages between ``low`` and ``high`` whose median is their log midpoint, sqrt(low * high) (#144).

    ``log_uniform``: every factor of the range equally likely. ``exponential``: an exponential offset at ``low``
    and cut at ``high``, the calibration prior BEAST users give a node with a hard minimum and a soft maximum;
    its mean is solved for so that the median of the cut distribution is the log midpoint. The density is then
    highest at the barcode age and falls towards the upper bound; for a range of 2 to 36 Myr the mean is 9.8 Myr
    above the minimum, and 3.1% of the uncut exponential lies above the maximum, close to the 97.5% of a soft
    maximum by convention. A narrow range (under a factor of about 4) leaves far more above it.
    """
    if distribution == "log_uniform":
        a, b = math.log(low), math.log(high)
        return lambda rng: math.exp(rng.uniform(a, b))
    if distribution != "exponential":
        raise ValueError(f"unknown crown distribution {distribution!r}")
    mean = exponential_mean(low, high)
    width = high - low
    top = -math.expm1(-width / mean)  # the share of the uncut exponential below ``high``
    return lambda rng: min(low - mean * math.log1p(-top * rng.random()), high)


def exponential_mean(low: float, high: float) -> float:
    """The mean of an exponential offset at ``low`` whose median, once cut at ``high``, is sqrt(low * high).

    The cut median solves exp(-d / m) = (1 + exp(-w / m)) / 2, with d the distance of the log midpoint above
    ``low`` and w the width of the range. As d < w / 2 always (the log midpoint lies below the middle), there is
    one solution; it is found by bisection on the log of the mean.
    """
    d, w = math.sqrt(low * high) - low, high - low

    def above(m):  # the cut median lies above the log midpoint: its cumulative probability there is below one half
        return math.exp(-d / m) > 0.5 * (1.0 + math.exp(-w / m))

    lo, hi = d * 1e-6, w * 1e6
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if above(mid):
            hi = mid
        else:
            lo = mid
    return math.sqrt(lo * hi)


def replicate_genus(settings: Settings, replicate: int, genus: str, newick: str, crown_age: float,
                    point: dict | None = None, stem: float | None = None, factor: float = 1.0,
                    roots: list[dict] = (), context: GenusContext | None = None,
                    topologies: list[dict] = ()) -> tuple[dict, list[dict]]:
    """One genus subtree in one replicate, from its point subtree, and the draws made for it (#142, #144).

    ``point`` is the genus's row of ``subtrees/shard_<i>.tsv``, ``stem`` its stem age in this replicate's
    backbone, ``factor`` the replicate's rate factor (:func:`rate_factor`), ``roots`` its rows of
    ``subtrees/roots_<i>.tsv`` and ``context`` the run's crown settings. Without them, or with the point stem,
    rate and root and no genus source on, the replicate is the point subtree. ``topologies`` are its rows of
    ``subtrees/topologies_<i>.tsv``: bootstrap trees of an ML genus tree (#149). With ``genus_topologies`` on,
    one of them is drawn and takes the place of the point tree; the root is then the one the rule gives that
    tree, and ``genus_roots`` is not drawn for the genus in this replicate.

    The crown is recomputed as the point build does under this replicate's stem, rate and root, so it follows
    a backbone drawn by #143 even with no genus source on, then drawn (``genus_crowns``). The subtree is scaled
    to it as a whole: mean path length and LSD2 place nodes at fixed fractions of the crown age.
    """
    draws = Draws(settings, replicate, f"genus:{genus}")
    row = {"replicate": replicate, "genus": genus, "seed": draws.seed, "crown_age": crown_age, "newick": newick}
    if point is None or context is None or not point.get("root_to_tip"):
        return row, draws.rows
    point_stem = float(point["stem_age"])
    stem = point_stem if stem is None else stem
    chosen = next((r for r in roots if str(r["root"]) == "0"), None)  # full precision; absent before #144
    if chosen is not None:
        crown_age = float(chosen["crown_age"])
    candidates = [{"distance": float(chosen["distance"] if chosen else point["root_to_tip"]),
                   "crown_age": crown_age, "newick": newick}]
    candidates += [{"distance": float(r["distance"]), "crown_age": float(r["crown_age"]), "newick": r["newick"]}
                   for r in roots if str(r["root"]) != "0"]
    choice = 0
    if topologies and settings.on("genus_topologies"):
        # a bootstrap tree in place of the ML tree, logged by its own number in topologies_<i>.tsv (from 1;
        # 0 is the point tree), which skips trees that could not be dated
        by_id = {int(t["tree"]): t for t in topologies}
        ids = sorted(by_id)
        pick = draws.draw("genus_topologies", "tree", 0, lambda rng: ids[rng.randrange(len(ids))])
        boot = by_id[pick]
        candidates.append({"distance": float(boot["distance"]), "crown_age": float(boot["crown_age"]),
                           "newick": boot["newick"]})
        choice = len(candidates) - 1
    elif len(candidates) > 1:
        choice = draws.draw("genus_roots", "root", 0, lambda rng: rng.randrange(len(candidates)))
    same_stem = abs(stem - point_stem) <= 5e-5 * max(point_stem, 1.0)  # the shard rounds stems to 4 decimals
    if choice == 0 and same_stem and factor == 1.0 and not settings.on("genus_crowns"):
        return row, draws.rows
    tree = candidates[choice]
    crown = context.crown(point, stem, factor, tree["distance"], chosen)
    if choice == 0 and same_stem and factor == 1.0:
        crown.age = crown_age  # the point age exactly, not its rounding: the centre of the draws
    age = draw_crown(settings, draws, crown, stem, context.crown_cfg.get("cap_fraction", 0.9))
    if age == tree["crown_age"] and choice == 0:
        return row, draws.rows
    row["crown_age"] = age
    row["newick"] = _scaled(tree["newick"], age / _height(tree["newick"]))
    return row, draws.rows


def _height(text: str) -> float:
    """The age of the root of an ultrametric newick tree: its path to the first tip."""
    import dendropy

    node = dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True, rooting="force-rooted").seed_node
    age = 0.0
    while node.child_nodes():
        node = node.child_nodes()[0]
        age += node.edge.length or 0.0
    return age


register_source("backbone_timetree",
                "per TimeTree calibration: raw or adjusted time, chosen with a probability that grows with their "
                "disagreement, then an age drawn log-normally with the calibration's sigma; all ages refitted (#143)")
register_source("backbone_interpolation",
                "per node TimeTree does not date: an age drawn log-normally around its pure-birth position, within "
                "its parent and oldest dated descendant (#143)")
register_source("backbone_polytomies",
                "per polytomy: a random resolution under pure birth (equal-rates Markov), the new nodes dated by "
                "pure-birth interpolation as the build dates undated nodes (#143)")

BACKBONE_SOURCES = ("backbone_timetree", "backbone_interpolation", "backbone_polytomies")


def draw_sigma(settings: Settings, row: dict, sigma: float, fit_higher_factor: float = 2.0) -> float:
    """The spread of a calibration's draw in a tree set, from its sigma in the fit (#145).

    The fit's sigma weighs calibrations against each other; held-out TimeTree ages on the reference run show it is
    too narrow where it comes from TimeTree's confidence interval (which treats the studies behind it as
    independent) and too wide for ages from enclosing taxa. So the draw widens the first by
    ``interval_sigma_factor`` and replaces the fit's factor on the second (``fit_higher_factor``, the run's
    ``ages.fit.higher_taxa_factor``, 2 by default) by ``higher_taxa_sigma_factor``; then all are times
    ``sigma_scale``. The fit itself, and so the point tree, is unchanged.
    """
    try:
        interval = 0 < float(row.get("timetree_ci_low") or 0) < float(row.get("timetree_ci_high") or 0)
    except ValueError:
        interval = False
    if interval:
        sigma *= settings.interval_sigma_factor
    # from enclosing taxa: by its source, or by the attempt that gave the answer, which also holds for a bound or
    # an attached answer of the node check (#123), whose source names how it was used rather than where it came from
    if "higher_taxa" in (row.get("source") or "") or row.get("timetree_attempt") == "higher_taxa":
        sigma *= settings.higher_taxa_sigma_factor / fit_higher_factor
    return settings.sigma_scale * sigma


def p_adjusted(raw: float, adjusted: float | None, factor: float = 1.5) -> float:
    """Probability that a replicate calibrates with TimeTree's adjusted time rather than its raw one (#143).

    d^2 / (d^2 + (ln factor)^2) for d the log of the ratio between the two: nought where they agree, one half at
    the ``factor`` where the point tree switches from raw to adjusted (#108), 0.8 at twice that log distance (the
    factor squared) and 0.94 at four times. Below the factor the point tree's raw time is the likelier draw, above
    it the adjusted time, but neither is certain.
    """
    if not adjusted or adjusted <= 0 or not raw or raw <= 0:
        return 0.0
    d = math.log(adjusted / raw) ** 2
    return d / (d + math.log(factor) ** 2)


_NORMAL = NormalDist()


def _lower_tail(z: float) -> float:
    """The standard normal cumulative probability, accurate far into the lower tail (erfc, not 1 + erf)."""
    return 0.5 * math.erfc(-z / math.sqrt(2.0))


def truncated_lognormal(rng: random.Random, central: float, sigma: float, low: float, high: float) -> float:
    """``central`` times exp(N(0, sigma)), conditioned on lying between ``low`` and ``high`` (#143).

    Sampled by inversion in log space, so it is exact however small the allowed range or however far it lies
    in a tail: the standard normal is drawn between the bounds' quantiles, on the side of the mean where they
    are smallest, which keeps the cumulative probabilities away from 1 where they would lose precision. With
    no spread, or bounds that leave no room, the result is ``central`` kept within the bounds.
    """
    if not (central > 0 and high > low and sigma > 0):
        return min(max(central, low), high)
    a = (math.log(low) - math.log(central)) / sigma if low > 0 else -math.inf
    b = (math.log(high) - math.log(central)) / sigma if math.isfinite(high) else math.inf
    flip = a > 0  # both quantiles above the mean: mirror, so the probabilities are small, not near 1
    if flip:
        a, b = -b, -a
    pa = _lower_tail(a) if math.isfinite(a) else 0.0
    pb = _lower_tail(b) if math.isfinite(b) else 1.0
    if pb > pa:
        u = pa + (pb - pa) * rng.random()
        z = _NORMAL.inv_cdf(u) if 0.0 < u < 1.0 else (a if u <= 0.0 else b)
        z = min(max(z, a), b)
    else:  # further out than double precision resolves (beyond 38 sd): the range's bound nearer the mean
        z = b
    if flip:
        z = -z
    return min(max(central * math.exp(sigma * z), low), high)


def _node_names(tree, nodes: dict[str, dict] | None = None) -> dict:
    """The names node_ages.tsv gives the nodes of the backbone: n<i> in preorder, leaves included.

    A backbone with nodes added by taxonomy (#199) has them named t<i>, and the others as they were without them.
    The names of its internal nodes are then read from ``nodes``, whose rows are in preorder.
    """
    if not any(name.startswith("t") for name in nodes or ()):
        return {node: f"n{i}" for i, node in enumerate(tree.preorder_node_iter())}
    internal = [node for node in tree.preorder_node_iter() if not node.is_leaf()]
    if len(internal) != len(nodes):
        raise ValueError(f"node_ages.tsv has {len(nodes)} nodes and the backbone {len(internal)}")
    names = dict(zip(internal, nodes))
    names.update((leaf, f"tip:{leaf.taxon.label}") for leaf in tree.leaf_node_iter())
    for node, name in zip(internal, nodes):
        if nodes[name].get("parent", "") != (names[node.parent_node] if node.parent_node else ""):
            raise ValueError(f"node_ages.tsv does not list the nodes of the backbone in preorder: {name}")
    return names


def _ages(tree) -> dict:
    age = {}
    for node in tree.postorder_node_iter():
        age[node] = 0.0 if node.is_leaf() else max(age[c] + (c.edge.length or 0.0) for c in node.child_node_iter())
    return age


def replicate_backbone(settings: Settings, replicate: int, backbone: "dendropy.Tree",
                       nodes: dict[str, dict] | None = None, options: dict | None = None,
                       floors: dict[str, float] | None = None) -> tuple["dendropy.Tree", list[dict]]:
    """The backbone of one replicate, from the point backbone, and the draws made for it (#143).

    ``nodes`` is ``backbone/node_ages.tsv`` by node name; it is needed for the TimeTree and interpolation
    sources, which redraw ages from the calibrations and positions recorded there, without asking TimeTree
    again. ``options`` holds ``method`` and ``fit`` (``backbone_build.ages``), ``factor``
    (``ages.timetree_time.factor``) and ``interpolation`` (the method); ``interpolation_sigma`` there overrides
    the one of ``settings``. With no backbone source switched on the replicate is the point backbone, unchanged.

    ``floors`` gives, per genus tip, the youngest stem age its crown allows (:func:`stem_floors`); with
    ``settings.stem_floor`` on, no node is drawn younger than the floor of any tip below it: dated (refitted)
    nodes are raised where they fall below, and interpolated nodes, those a polytomy resolution adds included,
    are placed above it (#146).

    Each quantity draws from its own stream of random numbers (``Draws.rng``), so switching a source on or off
    does not change the numbers any other draw gets (its value can still change, as it is placed relative to the
    ages around it).
    """
    from timegraft import agefit
    from timegraft.backbone_build import interpolate

    draws = Draws(settings, replicate, "backbone")
    tree = backbone.clone(depth=1)
    on = {source: settings.on(source) for source in BACKBONE_SOURCES}
    if not any(on.values()):
        return tree, draws.rows
    options = dict(options or {})
    names = _node_names(tree, nodes)
    age = _ages(tree)
    redo = on["backbone_timetree"] or on["backbone_interpolation"]
    # the nodes whose ages are kept or refitted; every other internal node is interpolated below
    dated = {node: a for node, a in age.items()}

    if redo:
        if not nodes:
            raise ValueError("the backbone_timetree and backbone_interpolation sources need backbone/node_ages.tsv, "
                             "so the backbone has to be built (backbone_build.enabled)")
        if on["backbone_timetree"] and options.get("method", "fit") != "fit":
            raise ValueError("the backbone_timetree source refits the ages, so it needs backbone_build.ages.method: fit")
        fit = dict(options.get("fit") or {})
        factor = float(options.get("factor", 1.5))
        dated = {n: 0.0 for n in tree.leaf_node_iter()}
        calibrations, parent, nearest, depth = {}, {}, {}, {}
        for node in tree.preorder_node_iter():
            depth[node] = 0 if node.parent_node is None else depth[node.parent_node] + 1
            if node.is_leaf():
                continue
            row = nodes[names[node]]
            up = node.parent_node
            anc = None if up is None else (up if up in calibrations else nearest.get(up))
            nearest[node] = anc
            if row.get("calibration_age") and row.get("calibration_sigma"):
                calibrations[node] = agefit.Calibration(float(row["calibration_age"]), float(row["calibration_sigma"]))
            elif up is None:  # a root age set in the configuration: fixed, as in the point fit
                calibrations[node] = agefit.Calibration(age[node], 1.0, "configured", fixed=True)
            else:
                continue
            parent[node] = anc
        if on["backbone_timetree"]:
            for node, cal in list(calibrations.items()):
                if cal.fixed:
                    continue
                name = names[node]
                # the answer behind the calibration: a node the node check attached an answer to (#123) is drawn
                # around that answer, with its times and interval, not around an answer of its own it did not use
                row = nodes.get(nodes[name].get("calibration_from") or "", nodes[name])
                raw = float(row["timetree_age"]) if row.get("timetree_age") else cal.age
                adjusted = float(row["timetree_adjusted_age"]) if row.get("timetree_adjusted_age") else None
                base = cal.age
                if adjusted and abs(adjusted - raw) > 1e-9 * max(raw, 1.0):
                    point_time = "adjusted" if abs(cal.age - adjusted) < abs(cal.age - raw) else "raw"
                    p = p_adjusted(raw, adjusted, factor)
                    time = draws.draw("backbone_timetree", f"{name}:time", point_time,
                                      lambda rng: "adjusted" if rng.random() < p else "raw")
                    base = adjusted if time == "adjusted" else raw
                spread = draw_sigma(settings, row, cal.sigma,
                                    float(fit.get("higher_taxa_factor", agefit.HIGHER_TAXA_FACTOR)))
                drawn = draws.draw("backbone_timetree", f"{name}:calibration", cal.age,
                                   lambda rng: base * math.exp(rng.gauss(0.0, spread)))
                calibrations[node] = agefit.Calibration(drawn, cal.sigma, cal.source)
            result = agefit.fit_ages(parent, depth, calibrations,
                                     min_gap=float(fit.get("min_gap", agefit.MIN_GAP)),
                                     huber_k=float(fit.get("huber_k", agefit.HUBER_K)),
                                     outlier_z=float(fit.get("outlier_z", agefit.OUTLIER_Z)))
            dated.update(result.age)
        else:
            # the point ages of the nodes the point backbone did not interpolate, exactly
            dated.update({node: age[node] for node in tree.preorder_node_iter() if not node.is_leaf()
                          and not nodes[names[node]].get("age_source", "").startswith("interpolated")})

    richness = {}
    if nodes:
        richness = {node: int(nodes[names[node]]["clade_genera"]) for node in tree.preorder_node_iter()
                    if not node.is_leaf() and nodes.get(names[node], {}).get("clade_genera")}
    if on["backbone_polytomies"]:
        for new in _resolve_polytomies(tree, names, draws):  # new nodes come back children first
            if richness:  # the genera of a new clade: those of the children it joins
                richness[new] = sum(1 if c.is_leaf() else richness.get(c, len(c.leaf_nodes()))
                                    for c in new.child_node_iter())
    if redo or on["backbone_polytomies"]:
        method = options.get("interpolation", "pure_birth")
        if method == "pure_birth" and nodes and not richness:
            method = "even"
        sigma = float(options.get("interpolation_sigma", settings.interpolation_sigma))
        perturb = None
        if on["backbone_interpolation"]:
            def perturb(node, central, low, high):
                # cut as far on the other side of the central age as the nearer bound, in log terms, so that it
                # stays the median: cut at one side only, the draws ran 16% young on the reference run (#145)
                lo = max(low, central * central / high) if high > 0 else low
                hi = min(high, central * central / low) if low > 0 else high
                return draws.draw("backbone_interpolation", f"{names[node]}:age", central,
                                  lambda rng: truncated_lognormal(rng, central, sigma, lo, hi))
        minimum = None
        if settings.stem_floor and floors:
            minimum = _floor_minimum(tree, floors)
            _raise_dated(tree, dated, minimum)
        age = dict(dated)
        age.update(interpolate(tree, dated, method=method, richness=richness or None, perturb=perturb,
                               minimum=minimum))

    for node in tree.preorder_node_iter():
        node.edge.length = None if node.parent_node is None else age[node.parent_node] - age[node]
    return tree, draws.rows


def stem_floors(provenance: Iterable[dict], cap_fraction: float = 0.9) -> dict[str, float]:
    """Per genus with a subtree, the youngest stem that leaves room for its crown's lower bound: the bound over
    ``cap_fraction``, as a crown is never more than that fraction of its stem (#146)."""
    out = {}
    for row in provenance:
        if row.get("status") == "subtree" and row.get("crown_lower"):
            lower = float(row["crown_lower"])
            if lower > 0:
                out[row["genus"]] = lower / cap_fraction
    return out


def _floor_minimum(tree, floors: dict[str, float]) -> dict:
    """Per internal node, the highest floor of the genus tips below it."""
    minimum = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            minimum[node] = floors.get(node.taxon.label, 0.0) if node.taxon is not None else 0.0
        else:
            minimum[node] = max(minimum[c] if not c.is_leaf() else minimum[c] for c in node.child_node_iter())
    return {n: v for n, v in minimum.items() if not n.is_leaf() and v > 0}


def _raise_dated(tree, dated: dict, minimum: dict, gap: float = 1e-3) -> None:
    """Raise each dated internal node to at least its floor, and above every dated or raised node below it."""
    required = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            required[node] = 0.0
            continue
        below = max((dated[c] if c in dated and not c.is_leaf() else required[c]) for c in node.child_node_iter())
        need = max(minimum.get(node, 0.0), below * (1.0 + gap) if below > 0 else 0.0)
        if node in dated and dated[node] < need:
            dated[node] = need
        required[node] = dated.get(node, need) if node in dated else need


def _resolve_polytomies(tree, names: dict, draws: Draws) -> list:
    """Every node with more than two children resolved at random (#143); returns the new nodes.

    The topology follows the equal-rates Markov (Yule) model: a set of k children is split in two by a size
    drawn uniformly from 1 to k - 1 and a random subset of that size, recursively. The new nodes are left
    undated, for the caller to interpolate as the build does any node TimeTree does not date; they are named
    ``<polytomy>.<i>`` in ``names`` and returned children first. The draw recorded per polytomy is its
    resolution, as nested child positions in the point tree's order, e.g. ``((2,0),(1,3))``.
    """
    import dendropy

    created = []
    for node in [n for n in tree.preorder_node_iter() if len(n.child_nodes()) > 2]:
        children = list(node.child_node_iter())
        position = {child: i for i, child in enumerate(children)}

        def resolve(rng):
            def split(block):
                """The two parts of ``block``, as nested lists of children."""
                block = list(block)
                rng.shuffle(block)
                m = rng.randint(1, len(block) - 1)
                return [part[0] if len(part) == 1 else split(part) for part in (block[:m], block[m:])]
            return split(children)

        def text(item):
            return "(" + ",".join(text(x) for x in item) + ")" if isinstance(item, list) else str(position[item])

        structure = draws.draw("backbone_polytomies", f"{names[node]}:resolution", len(children), resolve)
        draws.rows[-1]["value"] = text(structure)
        for child in children:
            node.remove_child(child)
        made = []

        def attach(under, items):
            for item in items:
                if isinstance(item, list):
                    new = dendropy.Node()
                    under.add_child(new)
                    made.append(new)
                    names[new] = f"{names[node]}.{len(made)}"
                    attach(new, item)
                    created.append(new)
                else:
                    under.add_child(item)

        attach(node, structure)
    return created


class RowWriter:
    """A table written row by row, gzipped if the name ends in .gz; floats with 6 decimals so that replicates
    compare exactly. Use as a context manager; rows are written as they come, so nothing accumulates in memory."""

    def __init__(self, path: str | Path, columns: Iterable[str]):
        self.path, self.columns = Path(path), list(columns)

    def __enter__(self) -> "RowWriter":
        self.path.parent.mkdir(parents=True, exist_ok=True)
        if str(self.path).endswith(".gz"):
            # no time stamp or file name in the gzip header, so that two runs from the same seed give
            # byte-identical files (Gate 1 metric 2b)
            self._raw = open(self.path, "wb")
            try:
                self.handle = io.TextIOWrapper(gzip.GzipFile(filename="", mode="wb", fileobj=self._raw, mtime=0),
                                               newline="")
            except BaseException:
                self._raw.close()
                raise
        else:
            self._raw = None
            self.handle = open(self.path, "wt", newline="")
        self.handle.write("\t".join(self.columns) + "\n")
        return self

    def write(self, row: dict) -> None:
        self.handle.write("\t".join(_fmt(row.get(c, "")) for c in self.columns) + "\n")

    def __exit__(self, *exc) -> None:
        try:
            self.handle.close()
        finally:
            if self._raw is not None:
                self._raw.close()


def write_rows(path: str | Path, rows: Iterable[dict], columns: Iterable[str]) -> None:
    """A table from any iterable of rows, a generator included, written as the rows come."""
    with RowWriter(path, columns) as writer:
        for row in rows:
            writer.write(row)


def iter_rows(path: str | Path):
    """The rows of a table one at a time, so that a large table is never held in memory whole."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as h:
        header = h.readline().rstrip("\n").split("\t")
        for line in h:
            if line.strip():
                yield dict(zip(header, line.rstrip("\n").split("\t")))


def read_rows(path: str | Path) -> list[dict[str, str]]:
    return list(iter_rows(path))


def _fmt(value) -> str:
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def assemble(backbone_path: str | Path, genus_tables: Iterable[str | Path], singles_path: str | Path,
             replicate: int, prune_empty: bool = True, taxa: Iterable[str] | None = None,
             allow_missing: bool = False, cap_fraction: float = 0.9, point_backbone_path: str | Path | None = None,
             fitted: list | None = None) -> dendropy.Tree:
    """The whole tree of one replicate, grafted from its parts; or, with ``taxa``, the subtree spanning them.

    ``backbone_path`` is the replicate's backbone, ``genus_tables`` the replicate genus tables of all shards,
    ``singles_path`` the single-unit genera (``genera/singles.tsv``). Units placed after grafting (set aside, or
    without a genus) are not in the parts and so not in the assembled tree; they are placed per replicate by
    later steps (#146, #163). ``taxa`` may name units or genera; a genus stands for all its units. A name that is
    not in the tree is an error, so that an incomplete subtree is never returned silently; with ``allow_missing``
    such names are logged as a warning and left out instead.

    The genus tables are read one row at a time and only the rows of ``replicate`` are kept, so memory holds one
    replicate, not the whole tree set.

    A replicate backbone can give a genus a younger stem than the point tree did (#143), so a crown dated under
    the point stem may no longer fit. Each genus subtree is therefore scaled down, as a whole, wherever its crown
    exceeds ``cap_fraction`` of the replicate's stem: the rule the crown ages obey in the point tree. A genus
    whose point crown already lay above that fraction (a point age from the user's table) keeps its point ratio
    as its limit instead, given ``point_backbone_path``, so that a replicate with no source on is the point tree.
    Each genus scaled is appended to ``fitted`` as (genus, crown age, new crown age, stem age).
    """
    from timegraft.backbone import read_backbone
    from timegraft.graft import graft
    from timegraft.seqio import read_tsv

    backbone = read_backbone(backbone_path)
    subtrees = {}
    wanted = str(replicate)
    for path in genus_tables:
        for row in iter_rows(path):
            if row["replicate"] == wanted:
                subtrees[row["genus"]] = (row["newick"], float(row["crown_age"]))
    point_stems = {}
    if point_backbone_path is not None:
        point_stems = {tip.taxon.label: float(tip.edge.length) for tip in read_backbone(point_backbone_path).leaf_node_iter()}
    singles = {r["genus"]: r["unit_id"] for r in read_tsv(singles_path)}
    tree = assemble_parts(backbone, subtrees, singles, prune_empty, cap_fraction, point_stems, fitted)
    if taxa is not None:
        tree = _span(tree, set(taxa), subtrees, singles, allow_missing)
    return tree


def partition_genus_tables(genus_tables: Iterable[str | Path], folder: str | Path,
                           replicates: Iterable[int]) -> dict[int, Path]:
    """Split the genus tables of a tree set into one file per replicate, in a single pass over them (#146).

    For a caller that assembles every replicate: :func:`assemble` scans all tables for the one it is asked for,
    so calling it n times reads the whole tree set n times. The files are plain TSV with the columns of the
    genus tables, in ``folder``; memory holds one row at a time.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    paths = {r: folder / f"{r}.tsv" for r in replicates}
    handles = {}
    try:
        for r, path in paths.items():
            handles[str(r)] = open(path, "w", newline="")
            handles[str(r)].write("\t".join(GENUS_COLUMNS) + "\n")
        for table in genus_tables:
            for row in iter_rows(table):  # copied as read: the same unquoted, tab-separated text
                handle = handles.get(row["replicate"])
                if handle is not None:
                    handle.write("\t".join(row[c] for c in GENUS_COLUMNS) + "\n")
    finally:
        for h in handles.values():
            h.close()
    return paths


def read_parts(path: str | Path) -> dict[str, tuple[str, float]]:
    """The genus subtrees of one replicate from a file of :func:`partition_genus_tables`."""
    return {row["genus"]: (row["newick"], float(row["crown_age"])) for row in iter_rows(path)}


def assemble_parts(backbone, subtrees: dict[str, tuple[str, float]], singles: dict[str, str],
                   prune_empty: bool = True, cap_fraction: float = 0.9, point_stems: dict | None = None,
                   fitted: list | None = None):
    """The grafting step of :func:`assemble`, on parts in memory: ``subtrees`` maps a genus to its newick and
    crown age, and is updated where a crown is scaled down to fit under its stem."""
    from timegraft.graft import graft

    point_stems = point_stems or {}
    stems = {tip.taxon.label: float(tip.edge.length) for tip in backbone.leaf_node_iter()}
    for genus, (text, crown) in list(subtrees.items()):
        if genus not in stems:
            continue
        limit = cap_fraction
        if point_stems.get(genus):
            limit = max(limit, crown / point_stems[genus])
        limit = min(limit, 1.0 - 1e-9)  # a crown at its stem cannot be grafted
        if crown > limit * stems[genus] * (1 + 1e-12):
            target = limit * stems[genus]
            subtrees[genus] = (_scaled(text, target / crown), target)
            if fitted is not None:
                fitted.append((genus, crown, target, stems[genus]))
    tree, _ = graft(backbone, subtrees, singles, prune_empty=prune_empty)
    return tree


def _scaled(text: str, factor: float) -> str:
    """A newick subtree with every branch length multiplied by ``factor``."""
    import dendropy

    sub = dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True, rooting="force-rooted")
    for node in sub.preorder_node_iter():
        if node.edge.length is not None:
            node.edge.length *= factor
    return newick(sub)


def _span(tree: dendropy.Tree, wanted: set[str], subtrees: dict, singles: dict,
          allow_missing: bool = False) -> dendropy.Tree:
    """Keep the tips named in ``wanted``, or belonging to a genus named in it; prune the rest."""
    import dendropy

    units_of = {}
    for genus, (newick, _) in subtrees.items():
        sub = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-rooted")
        units_of[genus] = {leaf.taxon.label for leaf in sub.leaf_node_iter()}
    for genus, unit in singles.items():
        units_of.setdefault(genus, set()).add(unit)
    tips = {leaf.taxon.label for leaf in tree.leaf_node_iter()}
    keep = set()
    for name in wanted:
        keep |= units_of.get(name, {name})
    missing = sorted(name for name in wanted if not units_of.get(name, {name}) & tips)
    if missing:
        shown = ", ".join(missing[:5]) + (f" and {len(missing) - 5} more" if len(missing) > 5 else "")
        note = (f"{len(missing)} of {len(wanted)} taxa are not in the tree: {shown}. Units placed after grafting "
                "(set aside by screening, or without a genus) are not in replicate parts yet")
        if not allow_missing or len(missing) == len(wanted):
            raise ValueError(note)
        import logging
        logging.getLogger(__name__).warning("%s; left out", note)
    drop = [leaf.taxon for leaf in tree.leaf_node_iter() if leaf.taxon.label not in keep]
    if drop:
        tree.prune_taxa(drop, suppress_unifurcations=True)
    return tree


def newick(tree: dendropy.Tree) -> str:
    """As the point tree is written (``workflow/scripts/graft.py``)."""
    return tree.as_string(schema="newick", suppress_rooting=True, preserve_spaces=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Assemble a replicate tree from its parts (#142).")
    parser.add_argument("outdir", type=Path, help="the output folder of a run with replicates.n > 0")
    parser.add_argument("replicate", type=int, help="replicate number, from 1")
    parser.add_argument("-o", "--output", type=Path, help="tree file to write (default: standard output)")
    parser.add_argument("--taxa", type=Path, help="file with one unit or genus per line: write only their subtree")
    parser.add_argument("--keep-empty", action="store_true", help="keep backbone genera without units")
    parser.add_argument("--allow-missing", action="store_true",
                        help="with --taxa: leave out names that are not in the tree, with a warning, instead of failing")
    parser.add_argument("--point-backbone", type=Path,
                        help="the point backbone (default: backbone/backbone.tre in outdir, if the run built it); "
                             "a genus whose point crown lay above --cap-fraction of its stem keeps that ratio (#143)")
    parser.add_argument("--cap-fraction", type=float, default=0.9,
                        help="largest crown age as a fraction of the replicate's stem age, as in the run's "
                             "crown_age.cap_fraction (default 0.9); larger crowns are scaled down with their subtree")
    args = parser.parse_args(argv)
    import logging
    logging.basicConfig(level=logging.WARNING, format="%(levelname)s: %(message)s")
    backbones = sorted((args.outdir / "replicates" / "backbone").glob("*.tre"))
    backbone = next((b for b in backbones if int(b.stem) == args.replicate), None)
    if backbone is None:
        parser.error(f"no backbone for replicate {args.replicate} in {args.outdir / 'replicates' / 'backbone'}")
    tables = sorted((args.outdir / "replicates" / "genus").glob("shard_*.tsv.gz"))
    taxa = None
    if args.taxa:
        taxa = [line.strip() for line in args.taxa.read_text().splitlines() if line.strip()]
    point = args.point_backbone
    if point is None and (args.outdir / "backbone" / "backbone.tre").exists():
        point = args.outdir / "backbone" / "backbone.tre"
    fitted = []
    try:
        tree = assemble(backbone, tables, args.outdir / "genera" / "singles.tsv", args.replicate,
                        prune_empty=not args.keep_empty, taxa=taxa, allow_missing=args.allow_missing,
                        cap_fraction=args.cap_fraction, point_backbone_path=point, fitted=fitted)
    except ValueError as err:
        parser.exit(1, f"error: {err}\n")
    if fitted:
        logging.warning("%d genus crowns scaled down to fit under the replicate's stems", len(fitted))
    text = newick(tree)
    if args.output:
        args.output.write_text(text)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
