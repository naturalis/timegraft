"""Whether a pattern between samples survives without the genera that the backbone may have wrong (#265).

    python -m timegraft.robustness genera CASE DIVERSITY OUTDIR --out genera.txt
    python -m timegraft.robustness test CASE DIVERSITY OUTDIR --genera-check FOLDER --out FOLDER [--try-out]

Step 2 of ``docs/science/preview-criteria.md``, which fixes the tests, the limits and the definitions; this follows
them and decides nothing else. CASE holds ``asvs.fasta``, ``asv_table.tsv`` and ``samples.tsv``. DIVERSITY is the
folder that ``timegraft.sample_pd --asvs --trees`` wrote for them on all 100 replicates, and OUTDIR the output folder
of the build. All three are only read.

``genera`` writes the genera of the samples' ASVs, one per line, for ``timegraft.genera_check``. Its results on that
list are the ``--genera-check`` of ``test``. An ASV that matches a unit of a genus subtree belongs to the genus of
that unit; one that is placed, or matches a unit that was itself placed, to the genus in the row of the placements. If
the nearest units are of several genera, that row names them all: the ASV then belongs to each, so it is affected if
one of them is, and goes if one of them is removed.

The measures are those of ``timegraft.diversity``, on the replicates in DIVERSITY, after libraries of one sample are
pooled. They are of tips: ASVs that match one unit are one tip, so a sample of two such ASVs has no MPD. Values that
differ by less than one part in 10^9 count as equal, for ranks and for the sign of a contrast.

``test`` writes ``outcome.tsv`` (per measure every test with its value, limit and result, and the outcome),
``samples.tsv`` (per sample the shares of affected taxa, what is kept, and whether each measure exists before and
after), ``positions.tsv`` (the median shares and the numbers of samples per position), ``contrasts.tsv`` (per
replicate), ``draws.tsv`` (every random set per measure, also those that did not count, and why) and ``inputs.tsv``.
``asv_table_all.tsv`` and ``asv_table_without.tsv`` are the ASV table with the libraries of a sample pooled, with all
ASVs and without those of the affected genera, for ``timegraft.sample_pd --asv-table``: the same analysis on both is what
the criteria ask for. A sample that is left with nothing is not in the second.

Everything has to be of one build, the one of the ``manifest.json`` in OUTDIR: DIVERSITY and the genera check were made
with that manifest, the files of the build are those that the check read, its Open Tree files are those of the
manifest, and the files of both folders are those that their ``outputs.tsv`` lists. ``inputs.tsv`` lists all of them.

A value can be undefined although a sample has enough tips: tips without any branch length between them and the root
have no UniFrac and no share of PD. Nothing is left out for that. A share, correlation or contrast that rests on such
a value is undefined itself, and a test on it is not passed. A measure that is undefined for any eligible sample, or
pair of them, on any replicate, with all taxa or without the affected genera, is a NO-GO: there is no result to interpret.
A tree with a branch length that is missing, negative or
no finite number is refused. So is a case in which no ASV has a genus: this step can say nothing about it.

Exit status 0 whatever the outcome is, and 2 if something is missing, malformed or of other data. The criteria are for
replicates 1 to 100. ``--try-out`` accepts others, and a build without a manifest, for made-up data, and every outcome
then says that it is none.
"""

from __future__ import annotations

import argparse
import logging
import math
import random
import statistics
import sys
from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

import dendropy
import numpy as np

from timegraft.case_study import SAMPLE_COLUMNS, TABLE_COLUMNS, _columns, _sampled, _some, reads_per_sample
from timegraft.deep import deep_trees
from timegraft.genera_check import BUILD_FILES, GENUS_COLUMNS, MANIFEST, OF_MANIFEST, SEEDS, SETTING_COLUMNS
from timegraft.genera_check import INPUT_COLUMNS as CHECKED_COLUMNS
from timegraft.genera_check import pins_of_manifest
from timegraft.placement import PLACEMENT_COLUMNS
from timegraft.quality import Incomplete, _sha256, rows
from timegraft.replicates import write_rows
from timegraft.sample_pd import INPUT_COLUMNS, RUN_COLUMNS
from timegraft.subtree import OUTPUTS, check_outputs, publish

log = logging.getLogger(__name__)

MEASURES = ("mpd", "faith_pd", "unifrac_unweighted", "unifrac_weighted")      # MPD is the primary one
OF_PAIRS = MEASURES[2:]
SHARES = ("asvs", "reads", "pd")

# docs/science/preview-criteria.md, step 2
POSITION_LIMIT, SAMPLE_LIMIT, DIFFERENCE_LIMIT = 0.10, 0.25, 0.05
SAMPLES_LEFT, POSITIONS_LEFT, KEPT = 3, 4, 0.50
REPLICATES, SAME_SIGN = 100, 0.95
DRAWS, PERCENTILE, SEED, ATTEMPTS = 200, 0.05, 265, 1_000_000
ASVS_WITHIN, SAMPLES_WITHIN = 0.20, 0.10
EQUAL = 1e-9

OUTCOME_COLUMNS = ("measure", "test", "value", "limit", "result", "detail")
SHARE_COLUMNS = ("sample", "libraries", "position", "asvs", "reads", "affected_asvs", "affected_reads", "affected_pd",
                 *(f"{m}_{when}" for m in MEASURES for when in ("before", "after")))
POSITION_COLUMNS = ("position", "samples", "in_tree", *(f"median_{s}" for s in SHARES),
                    *(f"{m}_{when}" for m in MEASURES for when in ("before", "after", "eligible")))
CONTRAST_COLUMNS = ("measure", "replicate", "all_taxa", "without_affected", "same_sign")
DRAW_COLUMNS = ("measure", "draw", "asvs_removed", "eligible_samples", "correlation", "counts", "reason", "genera")
TABLES = ("asv_table_all.tsv", "asv_table_without.tsv")
PRODUCTS = ("outcome.tsv", "samples.tsv", "positions.tsv", "contrasts.tsv", "draws.tsv", "inputs.tsv",
            *TABLES)


@dataclass
class Case:
    """The samples of a case, pooled, and their ASVs that are in the tree."""
    samples: list[str]
    libraries: list[list[str]]
    position: np.ndarray
    asvs: list[str]
    tip: list[str]                 # per ASV
    genera: list[frozenset[str]]   # per ASV; empty if none is known
    reads: np.ndarray              # ASVs x samples

    def without(self, removed: Iterable[str]) -> np.ndarray:
        """Per ASV, whether it stays if the genera ``removed`` go."""
        removed = set(removed)
        return np.array([not (g & removed) for g in self.genera], dtype=bool)

    def all_genera(self) -> list[str]:
        return sorted(set().union(*self.genera)) if self.genera else []


def read_case(folder: Path, diversity: Path, out: Path) -> Case:
    check_outputs(diversity, ("inputs.tsv", "placements.tsv"))
    given = _columns(diversity / "inputs.tsv", INPUT_COLUMNS)
    for name, file in (("asv_table", "asv_table.tsv"), ("asvs", "asvs.fasta")):
        if [r["sha256"] for r in given if r["input"] == name] != [_sha256(folder / file)]:
            raise ValueError(f"{diversity} was not made from {file} as it is now: run timegraft.sample_pd again")
    reads = reads_per_sample(folder)
    described = _columns(folder / "samples.tsv", SAMPLE_COLUMNS)
    names = [r["sample"] for r in described]
    if len(set(names)) != len(names):
        raise ValueError("samples.tsv: a sample is on more than one row")
    if unknown := sorted(reads.keys() - set(names)):
        raise ValueError(f"samples.tsv lacks samples of asv_table.tsv: {_some(unknown)}")
    pooled: dict[tuple, list[dict]] = defaultdict(list)
    for r in described:
        if blank := [c for c in ("site", "position", "date", "replicate") if not r[c]]:
            raise ValueError(f"samples.tsv: no {blank[0]} for {r['sample']}")
        try:
            finite = math.isfinite(float(r["position"]))
        except ValueError:
            finite = False
        if not finite:
            raise ValueError(f"samples.tsv: position {r['position']!r} of {r['sample']} is no distance from the farm")
        pooled[_sampled(r)].append(r)

    own = {r["unit_id"]: r["genus"] for r in rows(out / "units/representatives.tsv", ("unit_id", "genus"))}
    own |= {r["unit_id"]: r["genus"] for r in rows(out / "units_placed.tsv", ("unit_id", "genus"))}
    tip, genera = {}, {}
    for r in rows(diversity / "placements.tsv", PLACEMENT_COLUMNS):
        if not r["tip"]:
            continue
        if r["status"] == "matched" and r["unit_id"] not in own:
            raise ValueError(f"{r['asv_id']} matches {r['unit_id']}, which is no unit of {out}")
        found = own[r["unit_id"]] if r["status"] == "matched" else r["genus"]
        tip[r["asv_id"]], genera[r["asv_id"]] = r["tip"], frozenset(filter(None, (found or "").split(";")))
    libraries = [[r["sample"] for r in group] for group in pooled.values()]
    joined = ["+".join(g) for g in libraries]
    if twice := sorted({n for n in joined if joined.count(n) > 1}):
        raise ValueError(f"samples.tsv: two samples would be called {_some(twice)} once libraries of one sample are "
                         "pooled: rename a library, in asv_table.tsv too")
    asvs = sorted({a for table in reads.values() for a in table} & tip.keys())
    row = {a: i for i, a in enumerate(asvs)}
    table = np.zeros((len(asvs), len(libraries)))
    for s, group in enumerate(libraries):
        for library in group:
            for a, n in reads.get(library, {}).items():
                if a in row:
                    table[row[a], s] += n
    if not any(genera[a] for a in asvs):
        raise ValueError("no ASV in the tree has a genus, so step 2 of the criteria cannot be assessed for this case")
    return Case(joined, libraries, np.array([float(group[0]["position"]) for group in pooled.values()]), asvs,
                [tip[a] for a in asvs], [genera[a] for a in asvs], table)


class Tree:
    """The edges of a replicate as the ranges of its tips that hang from them, the root edge included."""

    def __init__(self, newick: str, tip_of: list[str]):
        tree = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-rooted")
        order: dict[str, int] = {}
        first: dict[dendropy.Node, int] = {}
        spans = []
        for node in tree.postorder_node_iter():
            children = node.child_nodes()
            if children:
                first[node] = min(first[c] for c in children)
            else:
                first[node] = len(order)
                if node.taxon.label in order:
                    raise ValueError(f"{node.taxon.label} is in a replicate twice")
                order[node.taxon.label] = len(order)
            length = node.edge.length
            if length is None and node.parent_node is None:
                length = 0.0
            if length is None or not math.isfinite(length) or length < 0:
                raise ValueError(f"a replicate has a branch of length {length}")
            spans.append((first[node], len(order), length))
        if order.keys() != set(tip_of):
            other = _some(sorted(order.keys() ^ set(tip_of)))
            raise ValueError(f"replicates.tre has other tips than the samples: {other}")
        self.start = np.array([s for s, _, _ in spans])
        self.end = np.array([e for _, e, _ in spans])
        self.length = np.array([length for _, _, length in spans])
        self.row = np.array([order[t] for t in tip_of])       # per ASV
        self.tips = len(order)

    def below(self, table: np.ndarray) -> np.ndarray:
        """Edges x samples: the sums of ``table`` (tips x samples) over the tips below each edge."""
        total = np.vstack([np.zeros((1, table.shape[1])), np.cumsum(table, axis=0)])
        return total[self.end] - total[self.start]

    def measure(self, reads: np.ndarray, keep: np.ndarray) -> dict[str, np.ndarray]:
        """Every measure of the ASVs in ``keep``: per sample, or samples x samples; nan where it does not exist or is
        undefined, as UniFrac is where no tip of either sample has any length above it."""
        table = np.zeros((self.tips, reads.shape[1]))
        np.add.at(table, self.row[keep], reads[keep])
        count = self.below((table > 0).astype(float))
        richness, total = (table > 0).sum(axis=0), table.sum(axis=0)
        used = count.any(axis=1)
        count, length = count[used], self.length[used]
        with np.errstate(divide="ignore", invalid="ignore"):
            share = self.below(table / np.where(total > 0, total, 1.0))[used]
            covered = (count > 0).astype(float)
            pd = length @ covered
            mpd = (length @ (count * (richness - count))) / (richness * (richness - 1) / 2)
            shared = covered.T @ (length[:, None] * covered)
            union = pd[:, None] + pd[None, :] - shared
            depth = length @ share             # mean distance of a tip to the root, by abundance
            differ = np.array([length @ np.abs(share - share[:, [i]]) for i in range(share.shape[1])])
            found = {"mpd": np.where(richness > 1, mpd, np.nan), "faith_pd": np.where(richness > 0, pd, np.nan),
                     "unifrac_unweighted": (union - shared) / union,
                     "unifrac_weighted": differ / (depth[:, None] + depth[None, :])}
        empty = richness == 0
        for m in OF_PAIRS:
            found[m][empty, :] = found[m][:, empty] = np.nan
        return found


def exists(case: Case, keep: np.ndarray) -> dict[str, np.ndarray]:
    """Per measure, which samples have enough tips for it. That does not depend on the replicate. A value can still be
    undefined on a tree without lengths: it is not left out, and what is computed from it is undefined."""
    names = {t: i for i, t in enumerate(sorted(set(case.tip)))}
    table = np.zeros((len(names), len(case.samples)))
    np.add.at(table, np.array([names[t] for t in case.tip], dtype=int)[keep], case.reads[keep])
    richness = (table > 0).sum(axis=0)
    return {m: richness >= (2 if m == "mpd" else 1) for m in MEASURES}


def ranks(values: np.ndarray) -> np.ndarray:
    """Ranks from 1, the average for ties."""
    order = np.argsort(values, kind="stable")
    out = np.empty(len(values))
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] - values[order[j - 1]] <= EQUAL * abs(values[order[j]]):
            j += 1
        out[order[i:j]] = (i + 1 + j) / 2
        i = j
    return out


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    """The rank correlation; nan if it is undefined, as with any value that is no finite number."""
    if len(a) < 2 or not (np.isfinite(a).all() and np.isfinite(b).all()):
        return math.nan
    x, y = ranks(a), ranks(b)
    x, y = x - x.mean(), y - y.mean()
    size = math.sqrt((x @ x) * (y @ y))
    return float(x @ y) / size if size else math.nan


def chosen(measure: str, values: np.ndarray, eligible: np.ndarray) -> np.ndarray:
    """The values of the eligible samples, or of all pairs of them."""
    if measure not in OF_PAIRS:
        return values[eligible]
    i, j = np.triu_indices(len(eligible), 1)
    both = eligible[i] & eligible[j]
    return values[i[both], j[both]]


def undefined_in(measure: str, values: np.ndarray, eligible: np.ndarray) -> int:
    """For how many eligible samples, or pairs of them, ``values`` (replicates first) has no finite number somewhere."""
    return int((~np.isfinite([chosen(measure, v, eligible) for v in values])).any(axis=0).sum())


def contrast(measure: str, values: np.ndarray, eligible: np.ndarray, position: np.ndarray) -> float:
    """Below the farm against upstream, on one replicate; nan if it cannot be computed."""
    up, down = np.flatnonzero(eligible & (position < 0)), np.flatnonzero(eligible & (position > 0))
    if not len(up) or not len(down):
        return math.nan
    if measure not in OF_PAIRS:
        a, b = float(np.median(values[down])), float(np.median(values[up]))
    else:
        same = [values[i, j] for side in (up, down) for k, i in enumerate(side) for j in side[k + 1:]]
        if not same:
            return math.nan
        a, b = float(values[np.ix_(up, down)].mean()), float(np.mean(same))
    if not (math.isfinite(a) and math.isfinite(b)):
        return math.nan
    return 0.0 if abs(a - b) <= EQUAL * max(abs(a), abs(b)) else a - b


def same_sign(a: float, b: float) -> bool:
    """Zero, or no number, agrees with nothing."""
    return math.isfinite(a) and math.isfinite(b) and (a > 0 and b > 0 or a < 0 and b < 0)


def is_enough(case: Case, kept: np.ndarray, eligible: np.ndarray) -> tuple[bool, list[float]]:
    """Whether enough is left (``kept``: per sample, whether it keeps half of its ASVs and reads), and where."""
    good = kept & eligible
    at = [p for p in sorted(set(case.position)) if (good & (case.position == p)).sum() >= SAMPLES_LEFT]
    return len(at) >= POSITIONS_LEFT and min(at) < 0 < max(at), at


def half_kept(case: Case, keep: np.ndarray) -> np.ndarray:
    asvs, reads = (case.reads > 0).sum(axis=0), case.reads.sum(axis=0)
    return ((asvs > 0) & ((case.reads[keep] > 0).sum(axis=0) >= KEPT * asvs)
            & (case.reads[keep].sum(axis=0) >= KEPT * reads))


def random_sets(case: Case, affected: frozenset[str]) -> Iterator[frozenset[str]]:
    """Different sets of as many genera as are affected that remove about as many ASVs, in the order of the seed."""
    rng, genera = random.Random(SEED), case.all_genera()
    wanted = int((~case.without(affected)).sum())
    possible = math.comb(len(genera), len(affected))
    drawn: set[frozenset[str]] = set()        # all sets, where they can run out
    given: set[frozenset[str]] = {affected}
    of_genus: dict[str, set[int]] = defaultdict(set)
    for i, found in enumerate(case.genera):
        for g in found:
            of_genus[g].add(i)
    for _ in range(ATTEMPTS):
        found = frozenset(rng.sample(genera, len(affected)))
        if possible <= 100_000:
            drawn.add(found)
        if found not in given and abs(len(set().union(*(of_genus[g] for g in found))) - wanted) <= ASVS_WITHIN * wanted:
            given.add(found)
            yield found
        if len(drawn) == possible:
            return


def medians(trees: list[Tree], case: Case, keep: np.ndarray) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Per measure the values on every replicate, and their medians."""
    found = [tree.measure(case.reads, keep) for tree in trees]
    every = {m: np.array([f[m] for f in found]) for m in MEASURES}
    return every, {m: np.median(v, axis=0) for m, v in every.items()}


def draw(case: Case, trees: list[Tree], affected: frozenset[str], full: dict[str, np.ndarray],
         before: dict[str, np.ndarray], eligible: dict[str, np.ndarray], measures: list[str]
         ) -> tuple[dict[str, list[float]], list[dict]]:
    """Per measure the correlations of up to ``DRAWS`` random removals that count, and a row for every one tried."""
    counted: dict[str, list[float]] = {m: [] for m in measures}
    table = []
    for n, removed in enumerate(random_sets(case, affected) if measures else (), 1):
        keep = case.without(removed)
        after, kept, values = exists(case, keep), half_kept(case, keep), None
        for m in measures:
            if len(counted[m]) == DRAWS:
                continue
            both = before[m] & after[m]
            target = int(eligible[m].sum())
            row = {"measure": m, "draw": n, "asvs_removed": int((~keep).sum()), "eligible_samples": int(both.sum()),
                   "genera": ";".join(sorted(removed)), "counts": False}
            table.append(row)
            if not is_enough(case, kept, both)[0]:
                row["reason"] = "too little is left"
            elif abs(int(both.sum()) - target) > SAMPLES_WITHIN * target:
                row["reason"] = "another number of eligible samples"
            else:
                if values is None:
                    values = medians(trees, case, keep)[1]
                rho = spearman(chosen(m, full[m], both), chosen(m, values[m], both))
                if not math.isfinite(rho):
                    row["reason"] = "the correlation is undefined"
                else:
                    row |= {"correlation": rho, "counts": True}
                    counted[m].append(rho)
                    if len(counted[m]) % 50 == 0:
                        log.info("%s: %d of %d random removals", m, len(counted[m]), DRAWS)
        if all(len(found) == DRAWS for found in counted.values()):
            break
    return counted, table


def largest(found: Iterable[tuple]) -> tuple:
    """The tuple with the highest number in front, or the first whose number is undefined: ``max`` can miss those."""
    found = list(found)
    return next((f for f in found if not math.isfinite(f[0])), None) or max(found)


def shown(value: float) -> float | str:
    """How a table has a number: empty if it is undefined."""
    return value if math.isfinite(value) else ""


def judge(case: Case, trees: list[Tree], affected: frozenset[str]) -> dict[str, list[dict]]:
    """The tables of ``test``, by the name of their file. ``affected`` are the affected genera of the samples."""
    everything = np.ones(len(case.asvs), dtype=bool)
    keep = case.without(affected)
    full, full_median = medians(trees, case, everything)
    less, less_median = medians(trees, case, keep)
    before, after = exists(case, everything), exists(case, keep)
    eligible = {m: before[m] & after[m] for m in MEASURES}
    in_tree = before["faith_pd"]
    n_asvs, n_reads = (case.reads > 0).sum(axis=0), case.reads.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        shares = {"asvs": (case.reads[~keep] > 0).sum(axis=0) / n_asvs,
                  "reads": case.reads[~keep].sum(axis=0) / n_reads,
                  "pd": np.median((full["faith_pd"] - np.nan_to_num(less["faith_pd"])) / full["faith_pd"], axis=0)}
    at = {p: in_tree & (case.position == p) for p in sorted(set(case.position))}
    middle = {s: {p: float(np.median(shares[s][found])) for p, found in at.items() if found.any()} for s in SHARES}

    samples = [{"sample": name, "libraries": len(case.libraries[i]), "position": case.position[i],
                "asvs": int(n_asvs[i]), "reads": int(n_reads[i]),
                **{f"affected_{s}": shown(shares[s][i]) if in_tree[i] else "" for s in SHARES},
                **{f"{m}_{when}": bool(found[m][i]) for m in MEASURES for when, found in (("before", before),
                                                                                         ("after", after))}}
               for i, name in enumerate(case.samples)]
    positions = [{"position": p, "samples": int((case.position == p).sum()), "in_tree": int(found.sum()),
                  **{f"median_{s}": shown(middle[s].get(p, math.nan)) for s in SHARES},
                  **{f"{m}_{when}": int((w[m] & (case.position == p)).sum()) for m in MEASURES
                     for when, w in (("before", before), ("after", after), ("eligible", eligible))}}
                 for p, found in at.items()]
    out = {"samples.tsv": samples, "positions.tsv": positions, "contrasts.tsv": [], "draws.tsv": []}
    if not affected:
        # about the genera only: a measure that is undefined gets no permission from it
        out["outcome.tsv"] = [{"measure": m, "test": "outcome", "result": "GO",
                               "detail": "no genus of the samples is affected" + (
                                   f"; the measure itself is undefined for {lacks} "
                                   f"{'pairs' if m in OF_PAIRS else 'samples'}"
                                   if (lacks := undefined_in(m, full[m], before[m])) else "")} for m in MEASURES]
        return out

    kept = half_kept(case, keep)
    enough = {m: is_enough(case, kept, eligible[m]) for m in MEASURES}
    lacking = {m: [undefined_in(m, v[m], eligible[m]) for v in (full, less)] for m in MEASURES}
    rho = {m: spearman(*(chosen(m, v[m], eligible[m]) for v in (full_median, less_median))) for m in MEASURES}
    counted, out["draws.tsv"] = draw(case, trees, affected, full_median, before, eligible,
                                     [m for m in MEASURES
                                      if enough[m][0] and not any(lacking[m]) and not math.isnan(rho[m])])
    worst = largest((middle[s][p], s, p) for s in SHARES for p in middle[s]) if in_tree.any() else None
    single = largest((float(shares[s][i]), s, case.samples[i]) for s in SHARES for i in np.flatnonzero(in_tree)
                 ) if in_tree.any() else None
    apart = largest((float(np.ptp(list(v.values()))), s) for s, v in middle.items()) if in_tree.any() else None

    def within(value: float, limit: float) -> bool:
        return math.isfinite(value) and value <= limit + EQUAL

    def undefined(found: tuple) -> str:
        return "" if math.isfinite(found[0]) else ", which is undefined"

    minor = bool(in_tree.any()) and within(worst[0], POSITION_LIMIT) and within(single[0], SAMPLE_LIMIT) and within(
        apart[0], DIFFERENCE_LIMIT)
    table = []
    for m in MEASURES:
        def add(test: str, passed: bool | None, value="", limit="", detail="") -> None:
            table.append({"measure": m, "test": test, "value": value, "limit": limit, "detail": detail,
                          "result": {True: "pass", False: "fail", None: "does not count"}[passed]})

        if in_tree.any():
            add("minor: highest median share of a position", within(worst[0], POSITION_LIMIT), shown(worst[0]),
                POSITION_LIMIT, f"{worst[1]} at {worst[2]:g}{undefined(worst)}")
            add("minor: highest share of a sample", within(single[0], SAMPLE_LIMIT), shown(single[0]), SAMPLE_LIMIT,
                f"{single[1]} of {single[2]}{undefined(single)}")
            add("minor: largest difference between positions", within(apart[0], DIFFERENCE_LIMIT),
                shown(apart[0]), DIFFERENCE_LIMIT, f"{apart[1]}{undefined(apart)}")
        else:
            add("minor", False, detail="no sample has an ASV in the tree")
        left, where = enough[m]
        add("enough left: positions with enough samples", left, len(where), POSITIONS_LEFT,
            "at " + ", ".join(f"{p:g}" for p in where) if where else "")
        add(f"enough left: {'pairs' if m in OF_PAIRS else 'samples'} without a defined value", not any(lacking[m]),
            max(lacking[m]), 0, f"{lacking[m][0]} with all taxa, {lacking[m][1]} without the affected genera, on any "
                                f"replicate, of {len(chosen(m, full_median[m], eligible[m]))}")
        left = left and not any(lacking[m])
        found = sorted(counted.get(m, ()))
        level = found[round(PERCENTILE * DRAWS) - 1] if len(found) == DRAWS else math.nan
        chance = rho[m] >= level - EQUAL           # not so if either is undefined
        mine = [r for r in out["draws.tsv"] if r["measure"] == m]
        sizes = sorted(r["eligible_samples"] for r in mine if r["counts"])
        add("robust: rank correlation against random removals", chance if left else None,
            "" if math.isnan(rho[m]) else rho[m], "" if math.isnan(level) else level,
            f"{len(found)} random removals, {len(mine) - len(found)} replaced" + (
                f"; eligible samples {sizes[0]} to {sizes[-1]}, median {statistics.median(sizes):g}" if sizes else ""))
        agree = 0
        for r in range(len(trees)):
            a, b = (contrast(m, v[m][r], eligible[m], case.position) for v in (full, less))
            agree += same_sign(a, b)
            out["contrasts.tsv"].append({"measure": m, "replicate": r + 1, "all_taxa": "" if math.isnan(a) else a,
                                         "without_affected": "" if math.isnan(b) else b, "same_sign": same_sign(a, b)})
        needed = math.ceil(SAME_SIGN * len(trees) - EQUAL)
        add("robust: contrast has the same sign", agree >= needed if left else None, agree, needed,
            f"of {len(trees)} replicates")
        n, n_before = int(eligible[m].sum()), int(before[m].sum())
        pairs = f", {math.comb(n, 2)} pairs of {math.comb(n_before, 2)}" if m in OF_PAIRS else ""
        lost = [case.samples[i] for i in np.flatnonzero(~eligible[m])]
        go = minor and not lacking[m][0] or left and chance and agree >= needed
        table.append({"measure": m, "test": "outcome", "result": "GO" if go else "conditional GO" if left else "NO-GO",
                      "detail": f"{n} eligible samples of {len(case.samples)}{pairs}"
                                + (f"; without {', '.join(lost)}" if lost else "")})
    out["outcome.tsv"] = table
    return out


def pooled_tables(case: Case, folder: Path, affected: frozenset[str]) -> list[list[dict]]:
    """The rows of ``TABLES``: the reads in ``folder`` per sample, those of ASVs that are not in the tree too."""
    reads = reads_per_sample(folder)
    gone = {a for a, stays in zip(case.asvs, case.without(affected)) if not stays}
    every = []
    for name, libraries in zip(case.samples, case.libraries):
        total: dict[str, int] = defaultdict(int)
        for library in libraries:
            for asv, n in reads.get(library, {}).items():
                total[asv] += n
        every += [{"sample": name, "asv_id": asv, "reads": n} for asv, n in sorted(total.items())]
    return [every, [r for r in every if r["asv_id"] not in gone]]


def _digests(folder: Path, name: str) -> list[str]:
    """What the inputs of ``timegraft.genera_check`` in ``folder`` have for the file ``name`` of the build."""
    parts = Path(name).parts
    return [r["sha256"] for r in rows(folder / "inputs.tsv", CHECKED_COLUMNS)
            if Path(r["path"]).parts[-len(parts):] == parts]


def check_provenance(diversity: Path, checked: Path, out: Path, try_out: bool) -> list[int]:
    """Refuse results of ``sample_pd`` and ``genera_check`` that are not of the build in ``out``, as the manifest there
    has it. Returns the numbers of the replicates in ``replicates.tre``, in the order of its lines."""
    check_outputs(diversity, ("run.tsv", "replicates.tre"))
    check_outputs(checked, ("genera.tsv", "inputs.tsv", "settings.tsv"))
    about = {r["what"]: r["value"] for r in rows(diversity / "run.tsv", RUN_COLUMNS)}
    if about.get("settings") != "manifest" and not try_out:
        raise ValueError(f"{diversity} is not known to be of {out} by a manifest (run.tsv says "
                         f"{about.get('settings')}): only --try-out takes that")
    for name in BUILD_FILES:
        if _digests(checked, name) != [_sha256(out / name)]:
            raise ValueError(f"{checked} is not of the build in {out}: {name} differs")
    if (out / MANIFEST).is_file() or not try_out:
        # the checksums of the Open Tree files, once the manifest and the seeds are known to be of one run
        pinned, context = pins_of_manifest(out / MANIFEST, out)
        own = _sha256(out / MANIFEST)
        if about.get("manifest_sha256") != own:
            raise ValueError(f"{diversity} was not made with the manifest in {out}")
        if set(_digests(checked, MANIFEST)) != {own} or _digests(checked, SEEDS) != [_sha256(out / SEEDS)]:
            raise ValueError(f"{checked} was not made with the manifest in {out}")
        used = [(Path(r["path"]).name, r["sha256"]) for r in rows(checked / "inputs.tsv", CHECKED_COLUMNS)
                if r["checked_against"] == OF_MANIFEST]
        if sorted(used) != sorted(pinned.items()):
            raise ValueError(f"{checked} was made with other Open Tree files than the build in {out}")
        settings = [(r["setting"], r["value"], r["from"]) for r in rows(checked / "settings.tsv", SETTING_COLUMNS)]
        if sorted(settings) != sorted((f"backbone_build.{name}", value, OF_MANIFEST) for name, value in (
                ("context", str(context)), ("polytomies.taxonomy", "off"), ("graft_units.mode", "off"))):
            raise ValueError(f"{checked} was made with other settings than the build in {out}")
    numbers = [int(n) for n in about.get("replicates", "").split(",") if n]
    if not numbers or numbers != list(range(1, REPLICATES + 1)) and not try_out:
        raise ValueError(f"{diversity} is of {len(numbers)} replicates, and the criteria are for {REPLICATES}, "
                         f"numbered from 1")
    return numbers


def read_affected(folder: Path, genera: list[str]) -> frozenset[str]:
    """The affected ones of ``genera``, from the results of ``timegraft.genera_check``."""
    table = {r["genus"]: r for r in rows(folder / "genera.tsv", GENUS_COLUMNS)}
    if lacking := [g for g in genera if table.get(g, {"status": "not_in_build"})["status"] == "not_in_build"]:
        raise ValueError(f"{folder} lacks {len(lacking)} genera of the samples: {_some(lacking)}. Run "
                         "timegraft.genera_check on the list that 'robustness genera' writes")
    for r in table.values():
        if {r["on_polytomy"], r["not_one_clade"]} - {"True", "False", ""}:
            raise ValueError(f"{folder / 'genera.tsv'}: {r['genus']} has a flag that is not True or False")
    return frozenset(g for g in genera if table[g]["on_polytomy"] == "True" and table[g]["would_group"]
                     or table[g]["not_one_clade"] == "True")


def run_test(args: argparse.Namespace, folder: Path) -> list[dict]:
    numbers = check_provenance(args.diversity, args.genera_check, args.outdir, args.try_out)
    case = read_case(args.case, args.diversity, args.outdir)
    affected = read_affected(args.genera_check, case.all_genera())
    with open(args.diversity / "replicates.tre") as handle:
        trees = [Tree(line, case.tip) for line in handle if line.strip()]
    if len(trees) != len(numbers):
        raise ValueError(f"replicates.tre has {len(trees)} trees, and run.tsv names {len(numbers)}")
    log.info("%d samples, %d ASVs in the tree, %d of %d genera affected", len(case.samples), len(case.asvs),
             len(affected), len(case.all_genera()))
    if unknown := sum(not g for g in case.genera):
        log.warning("%d of %d ASVs in the tree have no genus: they count as not affected", unknown, len(case.asvs))
    found = judge(case, trees, affected)
    for r in found["contrasts.tsv"]:
        r["replicate"] = numbers[r["replicate"] - 1]
    if args.try_out:
        for r in found["outcome.tsv"]:
            if r["test"] == "outcome":
                r["result"] = f"try-out, no outcome: {r['result']}"
    for name, columns in (("outcome.tsv", OUTCOME_COLUMNS), ("samples.tsv", SHARE_COLUMNS),
                          ("positions.tsv", POSITION_COLUMNS), ("contrasts.tsv", CONTRAST_COLUMNS),
                          ("draws.tsv", DRAW_COLUMNS)):
        write_rows(folder / name, found[name], columns)
    for name, table in zip(TABLES, pooled_tables(case, args.case, affected)):
        write_rows(folder / name, table, TABLE_COLUMNS)
    read = [*(args.case / n for n in ("asvs.fasta", "asv_table.tsv", "samples.tsv")),
            *(args.diversity / n for n in ("inputs.tsv", "placements.tsv", "run.tsv", "replicates.tre", OUTPUTS)),
            *(p for n in (MANIFEST, SEEDS, *BUILD_FILES) if (p := args.outdir / n).is_file()),
            *(args.genera_check / n for n in ("genera.tsv", "inputs.tsv", "settings.tsv", OUTPUTS))]
    write_rows(folder / "inputs.tsv", [{"input": p, "sha256": _sha256(p)} for p in read], INPUT_COLUMNS)
    return found["outcome.tsv"]


@deep_trees()
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Do patterns survive without the affected genera (#265)?")
    sub = parser.add_subparsers(dest="command", required=True)
    for name, text in (("genera", "list the genera of the samples, for timegraft.genera_check"),
                       ("test", "step 2 of docs/science/preview-criteria.md")):
        p = sub.add_parser(name, help=text)
        p.add_argument("case", type=Path, help="folder with asvs.fasta, asv_table.tsv and samples.tsv")
        p.add_argument("diversity", type=Path, help="the folder that sample_pd --asvs --trees wrote for them")
        p.add_argument("outdir", type=Path, help="output folder of the build")
        p.add_argument("--out", type=Path, required=True,
                       help="file for the list" if name == "genera" else "folder for the results")
    p.add_argument("--genera-check", type=Path, required=True, help="what timegraft.genera_check wrote for that list")
    p.add_argument("--try-out", action="store_true", help="for made-up data: accept any number of replicates, "
                                                          "and a run that no manifest identifies")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    if {args.outdir.resolve(), args.diversity.resolve()} & {args.out.resolve(), *args.out.resolve().parents}:
        parser.error("--out must be outside outdir and diversity, which are only read")
    try:
        if args.command == "genera":
            if args.out.exists():
                raise ValueError(f"{args.out} exists")
            names = read_case(args.case, args.diversity, args.outdir).all_genera()
            args.out.write_text("".join(f"{n}\n" for n in names))
            print(f"{len(names)} genera: {args.out}")
            return 0
        with publish(args.out, PRODUCTS) as folder:
            found = run_test(args, folder)
    except (Incomplete, ValueError, KeyError, OSError) as err:
        print(f"ERROR: {type(err).__name__}: {err}", file=sys.stderr)
        return 2
    for r in found:
        if r["test"] == "outcome":
            print(f"{r['measure']}: {r['result']} ({r['detail']})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
