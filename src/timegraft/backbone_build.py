"""Dating a genus-level topology with TimeTree node ages, interpolating the rest.

For every internal node, a few genera from each child clade are sent to
TimeTree, and the age of the node that joins them is taken as a calibration.
Conflicting calibrations are resolved by a weighted fit of all of them under
the constraint that ages decrease towards the tips (#52, :mod:`timegraft.agefit`),
or, with the precedence rule used before, by discarding ages that would make
a node older than a dated ancestor. Nodes
without an age are placed between their nearest dated ancestor and their
oldest dated descendant, by default by their expected height under a
pure-birth model, or evenly as in BLADJ (#16).
"""

from __future__ import annotations

import hashlib
import logging
import math
from collections import Counter
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor

import dendropy

from .col import GENUS_COLUMNS as COL_GENUS_COLUMNS
from .col import compare_ids
from . import agefit
from . import requery as rq
from .requery import COLUMNS as REQUERY_COLUMNS
from . import ttcheck
from .timetree import EVIDENCE_COLUMNS, TimeTree

# which of TimeTree's two times a calibration uses (#108): see date_topology
TIMETREE_TIMES = ("raw", "downweight", "replace", "adjusted")
# whether to check which node TimeTree dated (#108, step 2), and what to do with an answer that dates another
# node (#123): see date_topology
NODE_CHECK_MODES = ("reject", "report", "off", "bound", "downweight", "attach", "attach_bound")
# a bound that the fit and interpolation already respect is not used; one they break becomes a calibration at
# the bound, and the ages are fitted again, at most this many times (#123)
BOUND_ROUNDS = 20

REPORT_COLUMNS = (
    "node", "parent", "n_genera", "clade_genera", "age", "source", "timetree_age", "conflict_ratio", "query_ids",
    "example_genera",
    # evidence and provenance for the consistency layer (#46, #47); none of these changes an age
    "timetree_attempt", "timetree_picks", "timetree_correspondence", "timetree_unfound", "conflict_with",
    *(f"timetree_{c}" for c in EVIDENCE_COLUMNS),
    "synth_node", *(f"synth_{k}" for k in ("supported_by", "conflicts_with", "resolves", "partial_path_of",
                                           "terminal")),
    # weighted fit of all calibrations (#52): the calibration's uncertainty and weight, the fitted age, the
    # residual log(fitted / TimeTree) and over sigma, whether it is an outlier; and, for comparison, the age
    # and source the precedence rule before #52 gives the node
    "calibration_sigma", "calibration_weight", "fitted_age", "calibration_residual", "calibration_z",
    "calibration_outlier", "precedence_age", "precedence_source",
    # re-query of conflicting nodes with disjoint picks, and what it says about the cause (#53)
    *REQUERY_COLUMNS,
    # where the final age comes from (#84): its own calibration, the fit, interpolation (between which dated
    # nodes) or the root; and the genera whose identifiers were sent to TimeTree for it
    "age_source", "interpolated_from", "query_genera",
    # TimeTree's adjusted time for the same answer (its tree made ultrametric), and the age the calibration
    # used: the raw or the adjusted time, after ages.timetree_time (#108)
    "timetree_adjusted_age", "calibration_age",
    # whether TimeTree dated the intended node (#108, step 2; see timegraft.ttcheck): the outcome, the NCBI
    # common ancestor of the ids it recognised, how many genera of the run that ancestor holds outside the node
    # and lacks of it, and the genera probed for an unnamed answer
    "timetree_node_check", "timetree_ncbi_ancestor", "timetree_genera_outside", "timetree_genera_missing",
    "timetree_probes",
    # what ages.node_check.mode did with an answer that dates another node (#123): rejected, downweighted,
    # upper_bound or lower_bound (with ":used" where the bound became a calibration), attached_to:<node>;
    # and, for a node calibrated with another node's answer, that node
    "timetree_check_use", "calibration_from",
    # with ages.node_check.basis clade (#123): the outcome on whole clades, with the share of the clade's
    # genera missing from TimeTree's taxon and of the taxon's genera outside the clade
    "timetree_clade_check",
    # whether the enclosing taxa an answer was asked with stand for their sides (#204, from the picks of #210):
    # own (no enclosing taxon), within, wider or unchecked, per enclosing taxon with the share of its genera
    # outside its side; with ages.node_check.correspondence check, a wider answer is used as the mode uses one
    "timetree_correspondence_check",
    # what the node check's outcome rests on (#204 review): taxon (the taxon TimeTree names), ancestor (the
    # NCBI ancestor of an unnamed answer), probes (and probes that were limited in number), ancestor+probes
    "timetree_check_evidence",
    # the node matched against a dated reference tree (#118, see timegraft.ttmatch): matched, unresolved,
    # conflict or untestable; the reference's summary and smoothed times of the matched node; and how many
    # covered genera of the run the reference's common ancestor of the node's genera holds
    "reference_match", "reference_time", "reference_adjusted_time", "reference_genera",
)
REFERENCE_MODES = ("off", "match", "only")
# columns reserved for later issues, written empty until those land
RESERVED_COLUMNS = ()
AGE_METHODS = ("fit", "precedence")


def _ids(value) -> list[int]:
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return [int(v) for v in value if v]
    return [int(value)]


def _spread(genera: Sequence[str], first: int) -> list[str]:
    """The genera of a clade in the order they are tried: ``first`` spread evenly over the sorted clade (the
    picks of the scheme before #210), then the rest by a hash of the name, so the order does not depend on the
    run and still spreads over the clade."""
    genera = sorted(genera)
    if not genera:
        return []
    step = len(genera) / min(first, len(genera))
    head = sorted({genera[int(i * step)] for i in range(min(first, len(genera)))})
    rest = sorted(set(genera) - set(head), key=lambda g: hashlib.sha1(g.encode()).hexdigest())
    return head + rest


def _candidates(value, per_genus: int) -> list[int]:
    """NCBI ids a genus may be represented by, in order: up to ``per_genus`` of its species, then the genus.

    Species come first: TimeTree holds many species of genera it does not hold itself, and replaces a genus id
    it lacks by an ancestor, which may hold other ids of the query (#208).
    """
    if isinstance(value, (list, tuple)):
        head = [int(value[0])] if value and value[0] else []
        return [int(v) for v in value[1:] if v][:per_genus] + head
    return [int(i) for i in _ids(value)]


class _Picker:
    """Chooses the TimeTree taxa that represent the child clades of a node (#210).

    Every id is resolved on its own first (:meth:`TimeTree.resolve`): whether TimeTree holds the taxon, replaces
    it by an ancestor it holds, or knows nothing of it. A side is represented by up to ``per_side`` taxa from
    different genera, taken in :func:`_spread` order from at most ``max_genera`` genera: the first candidate of
    each genus (:func:`_candidates`) that TimeTree holds itself, or that it replaces by an enclosing taxon of that
    genus. A side none of whose genera gives one is represented by the enclosing taxa of its genera
    (``higher``). A side with fewer than ``per_side`` picks from its genera is used as it is, not filled up with
    enclosing taxa: one taxon of a genus of the side dates the node more surely than an enclosing taxon does. A species or genus id TimeTree holds is the genus's own; an enclosing taxon stands for the side
    only if no genus of the tree outside the side lies in it (:meth:`membership`).

    Membership is judged on what is known of every genus of the tree: its NCBI lineage (``known``) and its OTT
    lineage with the NCBI ids OTT gives (``higher``). An enclosing taxon that holds a genus outside the side is
    ``unsafe`` and not used; one that holds none of the genera with a lineage is ``safe`` when every genus
    outside the side has a lineage, and ``indeterminate`` otherwise, and is then used and reported as such
    (``timetree_correspondence``; how to weight it is #204's). Without any lineage, enclosing taxa are not used.
    Each pick is recorded with its genus, the id asked, the taxon TimeTree holds, how it was resolved and its
    membership (``timetree_picks``).
    """

    def __init__(self, ncbi: dict, timetree, per_side: int, per_genus: int, max_genera: int,
                 known: dict[str, set[str]] | None, higher: dict | None):
        self.ncbi, self.timetree, self.per_side, self.per_genus = ncbi, timetree, per_side, per_genus
        self.max_genera, self.known, self.higher = max_genera, known or {}, higher
        # which genera of the tree each NCBI taxon and each OTT taxon holds, from every lineage known
        self.ncbi_members: dict[str, set[str]] = {}
        self.ott_members: dict[str, set[str]] = {}
        with_lineage = set()
        for genus in ncbi:
            path = set(self.known.get(genus) or ())
            ott = (higher or {}).get(genus) or []
            path |= {str(nid) for _, nid in ott if nid}
            for taxon in path:
                self.ncbi_members.setdefault(taxon, set()).add(genus)
            for uid, _ in ott:
                self.ott_members.setdefault(str(uid), set()).add(genus)
            if path or ott:
                with_lineage.add(genus)
        self.without_lineage = set(ncbi) - with_lineage
        self.any_lineage = bool(with_lineage)

    def membership(self, taxon: int, genus: str, side: set[str]) -> str:
        """Whether NCBI ``taxon``, enclosing ``genus``, stands for the side of genera ``side``: ``safe``,
        ``indeterminate`` (no genus outside the side known to lie in it, but some have no lineage), ``unsafe``
        (a genus outside the side lies in it) or ``unknown`` (no lineage puts it above ``genus``)."""
        holds = self.ncbi_members.get(str(taxon), set())
        if genus not in holds:
            return "unknown"
        if holds - side:
            return "unsafe"
        return "indeterminate" if self.without_lineage - side else "safe"

    def _pick(self, cand: int, genus: str, side: set[str], via: str) -> dict | None:
        r = self.timetree.resolve(cand)
        if r["status"] == "self" and via == "genus":
            return {"genus": genus, "asked": cand, "taxon": int(cand), "resolved": "self", "membership": "own"}
        if r["status"] in ("self", "remapped") and r.get("taxon"):
            member = self.membership(int(r["taxon"]), genus, side)
            if member in ("safe", "indeterminate"):
                return {"genus": genus, "asked": cand, "taxon": int(r["taxon"]), "resolved": r["status"],
                        "membership": member, "via": via}
        return None

    def side(self, genera: list[str], others: list[str] | None = None) -> tuple[list[dict], str]:
        """The picks for one side and how they were found: ``genera``, ``genera_remapped`` (a genus stood for
        by an enclosing taxon), ``higher_taxa``, or why there are none."""
        side = set(genera)
        order = _spread([g for g in genera if _ids(self.ncbi.get(g))], self.per_side)[: self.max_genera]
        picks: list[dict] = []
        tried = 0
        for start in range(0, len(order), 2 * self.per_side):
            chunk = order[start:start + 2 * self.per_side]
            if hasattr(self.timetree, "resolve_many"):
                self.timetree.resolve_many(c for g in chunk for c in _candidates(self.ncbi[g], self.per_genus))
            for genus in chunk:
                tried += 1
                for cand in _candidates(self.ncbi[genus], self.per_genus):
                    pick = self._pick(cand, genus, side, "genus")
                    if pick:
                        if pick["taxon"] not in {p["taxon"] for p in picks}:
                            picks.append(pick)
                        break
                if len(picks) >= self.per_side:
                    break
            if len(picks) >= self.per_side:
                break
        if picks:
            return picks, "genera_remapped" if any(p["resolved"] == "remapped" for p in picks) else "genera"
        higher = self._higher(genera)
        if higher:
            return higher, "higher_taxa"
        return [], f"none of {tried} genera" + (" or their enclosing taxa" if self.higher else "")

    def own(self, genus: str) -> int | None:
        """The first candidate of ``genus`` (:func:`_candidates`) that TimeTree holds itself, or None: the id
        a probe of the node check sends for the genus (#204). A bare genus id beside species ids is what TimeTree
        replaces by an ancestor and drops other ids for (#208)."""
        for cand in _candidates(self.ncbi.get(genus), self.per_genus):
            if self.timetree.resolve(cand)["status"] == "self":
                return int(cand)
        return None

    def _higher(self, genera: list[str]) -> list[dict]:
        if not self.higher:
            return []
        side = set(genera)
        picks: list[dict] = []
        for genus in _spread(genera, self.per_side):
            for uid, nid in self.higher.get(genus, []):
                if self.ott_members.get(str(uid), set()) - side:
                    break  # from here up the taxon also holds genera outside the side
                if not nid:
                    continue
                pick = self._pick(int(nid), genus, side, "higher")
                if pick:
                    if pick["taxon"] not in {p["taxon"] for p in picks}:
                        picks.append(pick)
                    break  # the nearest enclosing taxon TimeTree holds, for this genus
            if len(picks) >= self.per_side:
                break
        return picks

    def node(self, node: dendropy.Node) -> tuple[list[list[int]], str, list[str], list[list[dict]]]:
        """The sides of ``node`` (TimeTree taxa), how they were found (``higher_taxa`` if any side needed
        enclosing taxa, else ``genera_remapped`` if any genus was stood for by an enclosing taxon, else
        ``genera``), per side a note, and per side the picks. A taxon picked for two sides witnesses neither and
        is left out of both."""
        clades = [[l.taxon.label for l in c.leaf_iter()] for c in node.child_node_iter()]
        found = [self.side(genera) for genera in clades]
        count: dict[int, int] = {}
        for picks, _ in found:
            for t in {p["taxon"] for p in picks}:
                count[t] = count.get(t, 0) + 1
        sides, notes, all_picks, hows = [], [], [], []
        for genera, (picks, note) in zip(clades, found):
            shared = [p for p in picks if count[p["taxon"]] > 1]
            picks = [p for p in picks if count[p["taxon"]] == 1]
            if shared:
                note += f" ({'+'.join(str(p['taxon']) for p in shared)} also on another side: left out)"
            notes.append(f"{genera[0]}...: {note}" if not picks
                         else f"{genera[0]}...: {'+'.join(str(p['taxon']) for p in picks)} by {note}")
            if picks:
                sides.append([p["taxon"] for p in picks])
                all_picks.append(picks)
                hows.append(note.split(" ")[0])
        how = ("higher_taxa" if "higher_taxa" in hows else "genera_remapped" if "genera_remapped" in hows
               else "genera")
        return sides, how, notes, all_picks


class _ProbeIds:
    """Genus to the id a probe sends for it (:meth:`_Picker.own`), resolved when first asked for."""

    def __init__(self, picker: "_Picker"):
        self.picker, self.ids = picker, {}

    def get(self, genus, default=None):
        if genus not in self.ids:
            self.ids[genus] = self.picker.own(genus)
        return self.ids[genus] if self.ids[genus] is not None else default


def _picks_text(all_picks: list[list[dict]]) -> str:
    """The picks of a node for the node table: per side, ``genus>asked=taxon(resolved,membership)``."""
    return " | ".join(";".join(f"{p['genus']}>{p['asked']}={p['taxon']}({p['resolved']},{p['membership']})"
                               for p in picks) for picks in all_picks)


def _correspondence(all_picks: list[list[dict]]) -> str:
    """``own`` where every side is stood for by its genera's own taxa, else the weakest membership of an
    enclosing taxon used: ``safe`` or ``indeterminate``."""
    kinds = {p["membership"] for picks in all_picks for p in picks}
    return "indeterminate" if "indeterminate" in kinds else "safe" if "safe" in kinds else "own" if kinds else ""


INTERPOLATION_METHODS = ("pure_birth", "even")


def yule_height(n: int) -> float:
    """Expected crown age of a pure-birth (Yule) clade of ``n`` tips, in units of 1/lambda.

    With k lineages the waiting time to the next split has mean 1/(k lambda),
    so the crown of n tips is expected sum_{k=2}^{n} 1/k = H_n - 1 time
    units before the present; a single tip has height 0.
    """
    if n <= 1:
        return 0.0
    if n <= 1000:
        return sum(1.0 / k for k in range(2, n + 1))
    # asymptotic expansion of the harmonic number, exact to well below 1e-12 here
    return math.log(n) + 0.5772156649015329 + 1 / (2 * n) - 1 / (12 * n * n) - 1.0


def interpolate(
    tree: dendropy.Tree,
    age: dict[dendropy.Node, float],
    method: str = "pure_birth",
    richness: dict[dendropy.Node, int] | None = None,
    anchors: dict | None = None,
    perturb: Callable[[dendropy.Node, float, float, float], float] | None = None,
    minimum: dict[dendropy.Node, float] | None = None,
) -> dict[dendropy.Node, float]:
    """Ages for the internal nodes missing from ``age``; the root must be dated.

    Each undated node is placed, from the root down, between the age of its
    parent and that of its oldest dated descendant (a tip, at 0, if there is
    none), so that ages decrease strictly towards the tips and every dated
    age is kept.

    ``even`` spaces the nodes of an undated chain evenly, as BLADJ does.
    ``pure_birth`` places them by their expected height under a pure-birth
    model (:func:`yule_height`): a node of richness ``n`` under a parent of
    richness ``n_p`` and above a dated floor of richness ``n_f`` is put at the
    fraction (h(n) - h(n_f)) / (h(n_p) - h(n_f)) of the way from the floor to
    the parent, with h = 0 for a tip. This amounts to a constant speciation
    rate between each pair of dated nodes, fitted to that pair.

    ``richness`` is the number of species (or other terminal taxa) in the
    full clade of each internal node, for example from the synthetic tree.
    Without it the genera in ``tree`` are counted, which with sparse sampling
    makes shallow nodes far too young (see ``data/iberia/backbone-interpolation``).
    Where the heights do not increase strictly towards the root, the node is
    spaced evenly instead.

    Given a dict as ``anchors``, it gets for each interpolated node the two
    dated nodes its age is placed between: its nearest dated ancestor and its
    oldest dated descendant (a leaf when there is none, at age 0) (#84).

    ``perturb``, for tree sets (#143), is called for each interpolated node, from the root down, with the node,
    its interpolated age, and the ages it must lie between (its oldest dated descendant and its parent); it
    returns the age to use. Nodes below are then placed relative to that age. Without it, nothing changes.

    ``minimum``, for tree sets (#146), raises the floor a node is placed above to at least its value: the node
    is then placed between its parent and the higher of the two. Without it, nothing changes.
    """
    if method not in INTERPOLATION_METHODS:
        raise ValueError(f"unknown interpolation method {method!r}; use one of {', '.join(INTERPOLATION_METHODS)}")
    root = tree.seed_node
    if root not in age:
        raise ValueError("the root needs an age before the other nodes can be interpolated")
    tips: dict[dendropy.Node, int] = {}
    for node in tree.postorder_node_iter():
        tips[node] = 1 if node.is_leaf() else sum(tips[c] for c in node.child_node_iter())

    def height(node: dendropy.Node) -> float:
        if node.is_leaf():
            return 0.0
        n = richness.get(node) if richness else None
        return yule_height(n if n else tips[node])

    heights = {node: height(node) for node in tree.preorder_node_iter()} if method == "pure_birth" else {}
    # oldest dated descendant: its age, the length of the undated chain to it, the node itself
    below: dict[dendropy.Node, tuple[float, int, dendropy.Node]] = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            below[node] = (0.0, 0, node)
            continue
        best = None
        for child in node.child_node_iter():
            candidate = (age[child], 0, child) if child in age else below[child]
            if best is None or candidate[0] > best[0] or (candidate[0] == best[0] and candidate[1] > best[1]):
                best = candidate
        below[node] = (best[0], best[1] + 1, best[2])

    out: dict[dendropy.Node, float] = {}
    for node in tree.preorder_node_iter():
        if node is root or node.is_leaf() or node in age:
            continue
        parent = node.parent_node
        parent_age = age[parent] if parent in age else out[parent]
        floor, steps, floor_node = below[node]
        if minimum is not None and minimum.get(node, 0.0) > floor:
            floor = min(minimum[node], parent_age * (1.0 - 1e-6))
        fraction = 1.0 / (steps + 1)
        if method == "pure_birth":
            h_parent, h_node, h_floor = heights[parent], heights[node], heights[floor_node]
            if h_parent > h_node > h_floor:
                fraction = (h_parent - h_node) / (h_parent - h_floor)
        out[node] = parent_age - (parent_age - floor) * fraction
        if perturb is not None:
            out[node] = perturb(node, out[node], floor, parent_age)
        if anchors is not None:
            up = parent
            while up not in age:
                up = up.parent_node
            anchors[node] = (up, floor_node)
    return out


def date_topology(
    tree: dendropy.Tree,
    ncbi: dict[str, object],
    timetree: TimeTree,
    per_side: int = 2,
    root_age: float | None = None,
    per_genus: int = 3,
    max_genera: int = 25,
    higher: dict[str, list[tuple[int, int | None]]] | None = None,
    interpolation: str = "pure_birth",
    richness: dict[dendropy.Node, int] | None = None,
    synth_nodes: dict[dendropy.Node, str] | None = None,
    support: dict[str, dict[str, int]] | None = None,
    method: str = "fit",
    fit: dict | None = None,
    requery: dict | None = None,
    timetree_time: dict | None = None,
    node_check: dict | None = None,
    lineage: Callable[[str], Sequence[str] | None] | None = None,
    clade_check: Callable[[dendropy.Node, object], dict | None] | None = None,
    reference=None,
    reference_mode: str = "off",
    diagnostics: dict | None = None,
    names: dict[dendropy.Node, str] | None = None,
) -> tuple[dendropy.Tree, list[dict]]:
    """Set branch lengths in Ma on a genus-level topology, in place.

    Nodes left without an age are filled in by :func:`interpolate`, with
    ``interpolation`` as its method. ``pure_birth`` needs ``richness``, the
    number of genera in the full clade of each internal node (see
    :func:`timegraft.otol_static.clade_richness`); without it the nodes are
    spaced evenly, since a pure-birth model of the sampled genera alone makes
    shallow nodes far too young (#16).

    Each node is asked once, with taxa TimeTree is known to hold (:class:`_Picker`, #210): up to ``per_side``
    per child clade, one per genus, from at most ``max_genera`` genera, trying up to ``per_genus`` species of a
    genus before the genus itself. A side none of whose genera TimeTree holds is represented by enclosing taxa
    from ``higher`` (per genus, (OTT id, NCBI id) pairs, nearest first) that hold no genus of another side, so
    the MRCA stays the same node; such ages are marked ``timetree_higher_taxa``. Why a node got no age is in the
    report's ``timetree_attempt`` (``no_sides`` or ``no_age``) and, for the root, in the error.

    The report has one row per internal node (see ``REPORT_COLUMNS``). Besides
    the age and its source it records the evidence behind it, none of which
    changes an age (#47): which attempt gave TimeTree's answer, the node it
    conflicted with, what TimeTree said (see :meth:`TimeTree.evidence`), and,
    given ``synth_nodes`` (the label of the synthesis node behind each node)
    and ``support`` (per label, the number of source trees per kind of
    annotation, see :func:`timegraft.otol_static.synthesis_support`), how
    well the synthetic tree supports the node.

    How conflicting calibrations are resolved depends on ``method``. With
    ``fit`` (#52) all TimeTree ages are fitted together as soft constraints,
    weighted by their evidence, under the hard constraint that ages decrease
    towards the tips (:mod:`timegraft.agefit`; ``fit`` holds its settings:
    ``sigma_floor``, ``sigma_single``, ``higher_taxa_factor``,
    ``taxonomy_only_factor``, ``huber_k``, ``outlier_z``, ``min_gap``). With
    ``precedence`` an age that is not younger than its nearest dated
    ancestor is dropped, as before #52. Either way the report also gives the
    ages and sources of the precedence rule, for comparison.

    ``requery`` (#53; settings ``mode``: ``classify`` or ``off``;
    ``z_trigger``, ``ratio_trigger``, ``move``) re-asks TimeTree about
    conflicting nodes with picks disjoint from the first query, and
    classifies the conflict (:mod:`timegraft.requery`). The classification is
    a diagnostic: no age depends on it. (Mode ``apply``, which let a re-query
    age replace the first, was removed in #86: the fit already discounts the
    calibrations it would replace.)

    ``timetree_time`` (#108; settings ``use``, ``factor``, ``sigma_factor``)
    chooses which of TimeTree's two times a calibration uses. Every answer
    has a summary over studies (``age``) and an ``adjusted_age``, the time
    after TimeTree smooths its tree to make it ultrametric, where conflicting
    studies left an ancestor younger than its descendants. With ``raw`` (as
    before) the summary is used; with ``adjusted`` the adjusted time; with
    ``downweight`` the summary, but where the two differ by more than
    ``factor`` the calibration's sigma is multiplied by ``sigma_factor``: the
    answer is out of order in TimeTree's own tree; with ``replace`` the
    summary, but the adjusted time where the two differ by more than
    ``factor``.

    ``node_check`` (#108, step 2; settings ``mode``: ``reject``, ``report``
    or ``off``; ``probes``) checks with ``lineage`` (a taxon's NCBI ids from
    the root to itself, or None) whether each TimeTree answer dates the
    intended node (:mod:`timegraft.ttcheck`): a named answer against the taxon
    TimeTree reports, an unnamed one against the NCBI common ancestor of the
    ids it recognised, with probes for genera outside and inside the node.
    With ``reject`` an answer that dates a wider or a narrower node is not
    used: the node is interpolated (source
    ``interpolated_timetree_other_node``). The root keeps its answer whatever
    the check says. With ``report`` the outcome is only recorded. Either way the report
    gives both times and the age the calibration used.

    What to do instead with an answer that dates another node, so that ages
    depend less on the genera a run samples (#123), is chosen by the other
    modes (``downweight``, ``bound``, ``attach``, ``attach_bound``; see
    :func:`_other_node_use`; ``sigma_factor`` for ``downweight``). Which
    answers date another node is decided by ``basis``: ``run`` compares the
    genera of the run, as above; ``clade`` compares whole clades with
    ``clade_check`` (a node and an NCBI id to the shares of
    :meth:`timegraft.otol_static.CladeCheck.shares`), which does not depend on
    the sample: an answer is ``narrower`` where more than ``tolerance`` of the
    clade's genera are outside TimeTree's taxon, and a named one ``wider``
    where more than ``tolerance`` of the taxon's genera are outside the
    clade. An unnamed answer lies somewhere within the NCBI common ancestor,
    so only ``narrower`` can be told; it is otherwise ``unchecked`` and kept.

    ``correspondence`` (#204) decides what is done with an answer asked with
    enclosing taxa (the picks of #210, ``timetree_correspondence``) that may
    reach beyond their sides, judged on the same ``basis``
    (:func:`_correspondence_check`): with ``report`` (the default) the outcome
    is only recorded (``timetree_correspondence_check``); with ``check`` such
    an answer is used as the mode uses a ``wider`` one (an upper bound with
    ``bound``), unless the node check already found it to date another node.

    ``diagnostics``, a dict, is filled with what the node check decided (``outcomes``, ``uses``,
    ``correspondence``) and how the bounds settled (``bounds``: how many, in use, calibrating or merged into
    an ancestor, rounds, ``settled``, and how many are broken by the final ages and by how much).

    ``reference`` (#118, step 3 of #108; a :class:`timegraft.ttmatch.Reference`) dates nodes by matching a
    dated reference tree, such as TimeTree's, by content. With ``reference_mode`` ``match`` a node the
    reference holds with the same genera takes its time (source ``timetree_tree``; the smoothed tree's time as
    the adjusted time, under ``timetree_time`` as for an answer), and is not queried; every other node is
    queried as before. With ``only`` the other nodes are not queried but interpolated. With ``off`` (the
    default) the reference is not used. A matched node has no study estimates behind it, so its calibration
    has the uncertainty of a single estimate (``fit.sigma_single``); the node check does not apply to it.

    ``names`` gives the nodes their names in the report, instead of n<i> in preorder: for a backbone with nodes
    added by taxonomy (#199, :func:`timegraft.polytomies.node_names`).
    """
    if method not in AGE_METHODS:
        raise ValueError(f"unknown age method {method!r}; use one of {', '.join(AGE_METHODS)}")
    fit = dict(fit or {})
    tt_time = dict(timetree_time or {})
    use_time = tt_time.get("use", "raw")
    if use_time not in TIMETREE_TIMES:
        raise ValueError(f"ages.timetree_time.use must be one of {', '.join(TIMETREE_TIMES)}, not {use_time!r}")
    age: dict[dendropy.Node, float] = {}
    source: dict[dendropy.Node, str] = {}
    raw: dict[dendropy.Node, float] = {}  # TimeTree's answer, kept even when it is later dropped
    used: dict[dendropy.Node, list[int]] = {}
    attempt_of: dict[dendropy.Node, str] = {}  # which picks gave the age: 0, 1, ... "higher_taxa" or "tree"
    # the reference tree first (#118): a node it matches is dated from it and not queried
    rf_mode = {False: "off"}.get(reference_mode, reference_mode) if reference is not None else "off"
    if rf_mode not in REFERENCE_MODES:
        raise ValueError(f"backbone_build.reference.mode must be one of {', '.join(REFERENCE_MODES)}, "
                         f"not {rf_mode!r}")
    matched: dict[dendropy.Node, dict] = {}
    if rf_mode != "off":
        reference.screen(tree)  # homonyms the reference places in another part of the tree of life
        for node in tree.postorder_node_iter():
            if not node.is_leaf():
                matched[node] = reference.date([{l.taxon.label for l in c.leaf_iter()} for c in node.child_node_iter()])
    from_tree = {n for n, m in matched.items() if m["outcome"] == "matched"}
    query = (lambda n: False) if rf_mode == "only" else (lambda n: n not in from_tree)
    # every NCBI lineage the replacements and the node check need, fetched a few at a time (cached by the caller)
    genus_ids = {g: (_ids(v) or [None])[0] for g, v in ncbi.items()}
    known: dict[str, set[str]] = {}
    if lineage is not None:
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(lineage, sorted({str(i) for i in genus_ids.values() if i})))
        known = ttcheck.genus_lineages(genus_ids, lineage)
    picker = _Picker(ncbi, timetree, per_side, per_genus, max_genera, known, higher)
    # the first candidate of every genus, resolved concurrently; the rest as they are needed
    if hasattr(timetree, "resolve_many") and rf_mode != "only":
        timetree.resolve_many(c[0] for v in ncbi.values() if (c := _candidates(v, per_genus)))
    why: dict[dendropy.Node, str] = {}
    picks_of: dict[dendropy.Node, list[list[dict]]] = {}
    unfound_of: dict[dendropy.Node, list[int]] = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            age[node], source[node] = 0.0, "tip"
            continue
        if node in from_tree:
            age[node], source[node] = matched[node]["time"], "timetree_tree"
            raw[node], attempt_of[node] = matched[node]["time"], "tree"
            continue
        if not query(node):  # reference_mode only: left to interpolation, with the reason
            source[node] = f"reference_{matched[node]['outcome']}"
            continue
        sides, how, notes, node_picks = picker.node(node)
        picks_of[node] = node_picks
        if len(sides) < 2:
            why[node] = "fewer than two sides with a taxon TimeTree holds: " + "; ".join(notes)
            attempt_of[node] = "no_sides"
            continue
        answer = timetree.split(sides) if hasattr(timetree, "split") else {"age": timetree.split_age(sides)}
        value = answer["age"]
        if answer.get("unfound"):
            unfound_of[node] = answer["unfound"]
        if value is None:
            why[node] = ("TimeTree has no age for the common ancestor of " + "; ".join(notes)
                         + (f" (found on {answer['witness_sides']} sides)" if "witness_sides" in answer else ""))
            attempt_of[node] = "no_age"
            continue
        age[node], source[node] = value, "timetree" if how != "higher_taxa" else "timetree_higher_taxa"
        raw[node], used[node] = value, sorted({i for side in sides for i in side})
        attempt_of[node] = how

    # whether each answer dates the intended node (#108, step 2)
    nc = dict(node_check or {})
    # YAML 1.1 reads an unquoted `off` as False
    nc_mode = {False: "off"}.get(nc.get("mode", "off"), nc.get("mode", "off")) if lineage is not None else "off"
    if nc_mode not in NODE_CHECK_MODES:
        raise ValueError(f"ages.node_check.mode must be one of {', '.join(NODE_CHECK_MODES)}, not {nc_mode!r}")
    if method == "precedence" and nc_mode in ("bound", "attach_bound"):
        # the precedence rule drops calibrations rather than fitting them, so it has no place for a one-sided
        # constraint: without this, the bounds would silently be left out and the mode would act as reject
        raise ValueError(f"ages.node_check.mode {nc_mode} needs ages.method: fit; precedence cannot apply bounds")
    checked: dict[dendropy.Node, dict] = {}
    by_clade: dict[dendropy.Node, dict] = {}  # the outcome on whole clades (#123)
    basis = nc.get("basis", "run")
    if basis not in ("run", "clade"):
        raise ValueError(f"ages.node_check.basis must be run or clade, not {basis!r}")
    if basis == "clade" and nc_mode != "off" and clade_check is None:
        raise ValueError("ages.node_check.basis clade needs the static Open Tree files "
                         "(backbone_build.source: static)")
    if basis == "clade" and nc_mode.startswith("attach"):
        raise ValueError("ages.node_check.mode attach compares the genera of the run; use it with basis run")
    tolerance = float(nc.get("tolerance", 0.1))
    if nc_mode != "off":
        genus_ids = {g: (_ids(v) or [None])[0] for g, v in ncbi.items()}
        # every lineage needed, fetched a few at a time (the lookups are cached by the caller)
        needed = {str(i) for i in genus_ids.values() if i}
        # nodes dated from the reference tree (#118) have no answer and are not checked
        needed |= {str(i) for n in raw if n in used for i in _cache_entry(timetree, used[n]).get("found") or []}
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(lineage, sorted(needed)))
        known = ttcheck.genus_lineages(genus_ids, lineage)
        # what a probe sends for a genus: a taxon of it that TimeTree holds itself, as the picks are (#204)
        probe_ids = _ProbeIds(picker) if hasattr(timetree, "resolve") else genus_ids
        for node in tree.preorder_node_iter():
            if node not in raw or node not in used:  # a node dated from the reference tree is checked by content
                continue
            entry = _cache_entry(timetree, used[node])
            genera = {leaf.taxon.label for leaf in node.leaf_iter()}
            found, reported, ttid = entry.get("found") or [], entry.get("mrca_ncbi") or 0, entry.get("mrca_ttid")
            result = ttcheck.check(found, genera, known, lineage, reported)
            result["evidence"] = "taxon" if reported else "ancestor"
            tried: list[tuple[str, bool | None]] = []
            n_probes = int(nc.get("probes", 3))

            def coverage():
                """Probe with the genera of the node no recognised id stands for: (outcome, how many were left)."""
                stood_for = ttcheck.represented(found, genera, genus_ids, lineage)
                candidates = [g for g in ttcheck.interleave(node) if g not in stood_for]
                outcome, more = ttcheck.probe(used[node], ttid, candidates, probe_ids, timetree._query, n_probes,
                                              stop_when_inside=False, witnesses=found)
                tried.extend(more)
                return outcome, len(candidates)

            if not reported and result["outcome"] == "wider":
                # is any genus outside the node, but within the NCBI ancestor, inside TimeTree's node?
                within = {g for g, path in known.items() if result["ancestor"] in path}
                outcome, tried = ttcheck.probe(used[node], ttid, ttcheck.nearest_outside(node, within), probe_ids,
                                               timetree._query, n_probes, stop_when_inside=True, witnesses=found)
                if outcome == "wider":
                    # it holds a genus outside the node; it is wider only if it also holds the node (#204 review)
                    cover, left = coverage()
                    result["evidence"] = "probes"
                    if not left:
                        result["outcome"], result["evidence"] = "wider", "ancestor+probes"
                    else:
                        result["outcome"] = {"passed": "wider", "narrower": "overlap"}.get(cover, "mismatch")
                elif outcome == "passed":
                    result["outcome"], result["evidence"] = "probed_outside", "probes"
                    if coverage()[0] == "narrower":  # only a few genera outside were tried: no direction
                        result["outcome"] = "mismatch"
                else:
                    result["outcome"] = "unchecked"
            elif not reported and result["outcome"] == "match":
                # the ancestor holds no genus outside the node, so neither does the answer: a genus of the node
                # outside TimeTree's node makes it a clade within the node
                if coverage()[0] == "narrower":
                    result["outcome"], result["evidence"] = "narrower", "ancestor+probes"
            result["probes"] = tried
            checked[node] = result
            if basis == "clade":
                # on whole clades, with the tolerance: approximately nested, not shown to be (#204 review)
                ancestor = str(reported) if reported else result["ancestor"]
                shares = clade_check(node, ancestor) if ancestor else None
                if shares is None:
                    outcome = "unchecked"
                else:
                    missing, outside = shares["missing"] > tolerance, shares["outside"] > tolerance
                    if reported:
                        outcome = ("overlap" if missing and outside else "narrower" if missing
                                   else "wider" if outside else "match")
                    else:  # the answer lies within the ancestor: only what it lacks is known
                        outcome = ("mismatch" if missing and outside else "narrower" if missing else "unchecked")
                by_clade[node] = {"outcome": outcome, "ancestor": ancestor, "shares": shares}

    # whether the enclosing taxa of each answer stand for their sides (#204): see _correspondence_check
    corr_mode = nc.get("correspondence", "report")
    if corr_mode not in CORRESPONDENCE_MODES:
        raise ValueError(f"ages.node_check.correspondence must be one of {', '.join(CORRESPONDENCE_MODES)}, "
                         f"not {corr_mode!r}")
    corr_of: dict[dendropy.Node, dict] = {}
    if nc_mode != "off":
        for node in checked:
            found = _cache_entry(timetree, used[node]).get("found") or []
            corr_of[node] = _correspondence_check(node, picks_of.get(node, []), found, basis, clade_check,
                                                  tolerance)

    # what to do with answers that date another node (#123): see _other_node_use
    named = {n: _cache_entry(timetree, used[n]).get("mrca_ncbi") or 0 for n in checked}
    decided = dict(by_clade if basis == "clade" else checked)
    for node, corr in corr_of.items():
        if corr["outcome"] != "outside_parent":
            continue
        own = decided.get(node, {}).get("outcome")
        if own in ("match", "probed_outside"):
            # the node check has direct evidence that TimeTree dated the node: it is not overridden, the
            # contradiction is recorded (#204 review)
            corr["contradicts"] = own
        elif own == "unchecked" and corr_mode == "check":
            # an answer whose found enclosing taxon reaches outside the node dates an ancestor of it
            decided[node] = {**decided.get(node, {}), "outcome": "wider"}
            corr["used"] = True
            named[node] = 0  # not attached: the taxon TimeTree names is no evidence of where it belongs
    check_use, attached_from, bounds_of, check_factor = _other_node_use(
        tree, decided, nc_mode, named, known if nc_mode != "off" else {}, raw,
        float(nc.get("sigma_factor", 3.0)))
    for node in check_use:
        if check_use[node] in ("rejected", "upper_bound", "lower_bound", "attached"):
            del age[node]
            source[node] = "timetree_other_node"
    for target, origin in attached_from.items():
        age[target], source[target] = raw[origin], "timetree_attached"

    # TimeTree's adjusted time of each answer, and which time each calibration uses (#108)
    adjusted: dict[dendropy.Node, float] = {}
    for node in raw:  # recorded for every answer, used or not
        value = (matched[node]["adjusted_time"] if node in from_tree
                 else _cache_entry(timetree, used[node]).get("adjusted_age"))
        if value and value > 0:
            adjusted[node] = float(value)
    sigma_factor: dict[dendropy.Node, float] = {}
    for node in raw:
        # an answer rejected by the node check stays out (#108). A bound keeps the weight of its time, so that it
        # has it if it becomes a calibration (#123). A node that takes another node's answer (attach) gets its
        # time and weight from that answer, below, not from an answer of its own that was not used
        if node in attached_from or (node not in age and node not in bounds_of):
            continue
        value, differs = choose_time(raw[node], adjusted.get(node), tt_time)
        if node in age:
            age[node] = value
        if differs and use_time == "downweight":
            sigma_factor[node] = float(tt_time.get("sigma_factor", 3.0))
    for target, origin in attached_from.items():  # at the time its own node would have used (#123)
        age[target], differs = choose_time(raw[origin], adjusted.get(origin), tt_time)
        if differs and use_time == "downweight":
            sigma_factor[target] = float(tt_time.get("sigma_factor", 3.0))
    for node in check_factor:  # ages.node_check.mode downweight (#123)
        sigma_factor[node] = sigma_factor.get(node, 1.0) * check_factor[node]
    # the bounds of mode bound: (upper or lower, the time the answer would have calibrated with)
    bounds = {n: (kind, choose_time(raw[n], adjusted.get(n), tt_time)[0]) for n, kind in bounds_of.items()}
    # the answer behind each calibration: its own, or for an attached node the answer of the node it came from
    evidence_ids = {**used, **{t: used[o] for t, o in attached_from.items()}}
    # whether each calibration's answer comes from enclosing taxa: for an attached node, the answer it takes
    higher = {n for n in raw if attempt_of.get(n) == "higher_taxa" and n not in attached_from}
    higher |= {t for t, o in attached_from.items() if attempt_of.get(o) == "higher_taxa"}

    root = tree.seed_node
    if root not in age:
        if root_age is None:
            raise ValueError("TimeTree has no age for the root; set backbone_build.root_age. "
                             + why.get(root, "the root was not asked"))
        age[root], source[root] = root_age, "configured"
    if interpolation == "pure_birth" and not richness:
        logging.getLogger(__name__).warning(
            "no clade richness for a pure-birth interpolation (it needs the static Open Tree files); "
            "spacing undated nodes evenly instead"
        )
        interpolation = "even"

    # the precedence rule (before #52), kept for comparison and as a fallback
    p_age, p_source, conflict, conflict_with = _precedence(tree, dict(age), dict(source))
    p_anchors: dict = {}
    for node, value in interpolate(tree, p_age, method=interpolation, richness=richness, anchors=p_anchors).items():
        p_age[node] = value
        p_source[node] = {
            "dropped_inconsistent": "interpolated_after_drop",
            "timetree_same_as_ancestor": "interpolated_unresolved_in_timetree",
            "timetree_other_node": "interpolated_timetree_other_node",
        }.get(p_source.get(node), _interpolated(p_source.get(node)))

    # the calibrations and their uncertainty, whichever method, so that the conflict metrics of both
    # methods are computed with the same weights
    calibrations, cal_parent, unresolved = _calibrations(tree, age, source, evidence_ids, timetree, synth_nodes,
                                                         support, fit, sigma_factor, higher)
    calibration_rows = _calibration_rows(calibrations)
    requery = dict(requery or {})
    rq_mode = {False: "off", True: "classify"}.get(requery.get("mode"), requery.get("mode", "classify"))
    if rq_mode == "apply":
        raise ValueError("requery mode 'apply' was removed (#86): the fit already discounts the calibrations it "
                         "replaced; use classify or off")
    if rq_mode not in ("classify", "off"):
        raise ValueError(f"requery mode must be classify or off, not {rq_mode!r}")
    requery_rows: dict[dendropy.Node, dict[str, str]] = {}
    if method == "precedence":
        age, source, anchors = p_age, p_source, p_anchors
        if rq_mode != "off":
            requery_rows = _requery(tree, calibrations, {}, set(), conflict, conflict_with, p_age, used, ncbi,
                                    timetree, per_side, per_genus, requery, tt_time)
    else:
        # a bound is a one-sided soft constraint (#123), like every TimeTree answer a soft one: it adds nothing
        # where the ages hold it, and where they break it, it pulls the age towards the bound with the weight
        # of the answer (a calibration at the bound). The bounds in use (the active set) are found by refitting:
        # a broken bound is added; a bound in use whose age has moved to its own side is released, since there
        # it would pull the age back across. Settled when neither happens. A bound in use can then still be
        # broken, by less than without it, where other calibrations outweigh it: that is reported, not forced
        active: set = set()
        settled = not bounds
        bound_info = diagnostics.setdefault("bounds", {}) if diagnostics is not None else {}
        bound_info.update(total=len(bounds), upper=sum(1 for k, _ in bounds.values() if k == "upper_bound"),
                          lower=sum(1 for k, _ in bounds.values() if k == "lower_bound"), settled=settled,
                          rounds=0)
        for rounds in range(1, BOUND_ROUNDS + 1 if bounds else 0):
            fitted, *_ = _fit(tree, calibrations, cal_parent, unresolved, source, fit)
            full = {**fitted, **interpolate(tree, fitted, method=interpolation, richness=richness, anchors={})}
            add = [n for n in bounds if n not in active and _bound_side(full[n], *bounds[n]) > 0]
            release = [n for n in active if _bound_side(full[n], *bounds[n]) < 0]
            if not add and not release:
                settled = True
                break
            for node in add:
                age[node], source[node] = bounds[node][1], "timetree_bound"
                active.add(node)
            for node in release:
                del age[node]
                source[node] = "timetree_other_node"
                active.discard(node)
            calibrations, cal_parent, unresolved = _calibrations(tree, age, source, evidence_ids, timetree,
                                                                 synth_nodes, support, fit, sigma_factor, higher)
            calibration_rows = _calibration_rows(calibrations)
        if bounds and not settled:
            logging.getLogger(__name__).warning("node check bounds: not settled after %d rounds; %d in use",
                                                BOUND_ROUNDS, len(active))
        for node in active:
            # a bound in use that is no calibration of its own (the same age as its ancestor) is merged into it
            calibrating = node in calibrations and not calibrations[node].fixed
            check_use[node] += ":used" if calibrating else ":used_merged"
        age, source, fitted_rows, result = _fit(tree, calibrations, cal_parent, unresolved, source, fit)
        if rq_mode != "off":
            requery_rows = _requery(tree, calibrations, result.z, result.outlier, conflict, conflict_with,
                                    result.age, used, ncbi, timetree, per_side, per_genus, requery, tt_time)
        for node, row in fitted_rows.items():
            calibration_rows[node].update(row)
        anchors = {}
        for node, value in interpolate(tree, age, method=interpolation, richness=richness, anchors=anchors).items():
            age[node] = value
            source[node] = {"timetree_same_as_ancestor": "interpolated_unresolved_in_timetree",
                            "timetree_other_node": "interpolated_timetree_other_node"}.get(
                source.get(node), _interpolated(source.get(node)))
        if bounds:  # on the final ages: a bound in use may be no calibration of its own (same age as its ancestor)
            still = [abs(math.log(age[n] / bounds[n][1])) for n in active if _bound_side(age[n], *bounds[n]) > 0]
            broken_free = [abs(math.log(age[n] / bounds[n][1])) for n in bounds
                           if n not in active and _bound_side(age[n], *bounds[n]) > 0]
            logging.getLogger(__name__).info(
                "node check bounds: %d of %d in use after %d rounds; %d of those broken by the fit, by a factor of "
                "at most %.3f", len(active), len(bounds), rounds, len(still), math.exp(max(still, default=0.0)))
            bound_info.update(
                rounds=rounds, settled=settled, in_use=len(active),
                calibrating=sum(1 for c in check_use.values() if c.endswith(":used")),
                merged=sum(1 for c in check_use.values() if c.endswith(":used_merged")),
                broken_in_use=len(still), max_factor_in_use=round(math.exp(max(still, default=0.0)), 4),
                broken_not_in_use=len(broken_free),
                max_factor_not_in_use=round(math.exp(max(broken_free, default=0.0)), 4))

    for node in tree.preorder_node_iter():
        if node is root:
            node.edge.length = None
        else:
            node.edge.length = age[node.parent_node] - age[node]

    # the genera whose own identifiers (genus or species NCBI ids) were sent for a node (#84); a side
    # represented by enclosing taxa, or by an ancestor TimeTree put in place of an id, adds none (#210)
    own_ids = {g: set(_ids(v)) for g, v in ncbi.items()}

    def query_genera(node):
        if node not in used:
            return ""
        ids = set(used[node])
        return ";".join(sorted(g for g in {leaf.taxon.label for leaf in node.leaf_iter()}
                               if own_ids.get(g, set()) & ids))

    def age_source(node):
        if node is root:
            return "root"
        if node in anchors:
            return "interpolated"
        if node in raw and abs(age[node] - raw[node]) <= 1e-6 * max(1.0, raw[node]):
            return "timetree"
        return "fit"

    report = []
    if names is None:
        names = {node: f"n{i}" for i, node in enumerate(tree.preorder_node_iter())}
    for node in tree.preorder_node_iter():
        if node.is_leaf():
            continue
        genera = sorted(l.taxon.label for l in node.leaf_iter())
        report.append(
            {
                "node": names[node],
                "parent": names.get(node.parent_node, ""),
                "n_genera": len(genera),
                "clade_genera": richness.get(node, "") if richness else "",
                "age": f"{age[node]:.4f}",
                "source": source[node],
                "timetree_age": f"{raw[node]:.4f}" if node in raw else "",
                # TimeTree age over that of the dated ancestor it conflicted with; large values
                # often point to a genus misplaced in the synthetic tree
                "conflict_ratio": f"{conflict[node]:.3f}" if node in conflict else "",
                "query_ids": "+".join(map(str, used.get(node, []))),
                "example_genera": ";".join(genera[:3]),
                "timetree_attempt": attempt_of.get(node, ""),
                # which taxa stood for each side, and how sure it is that they date this node (#210 review)
                "timetree_picks": _picks_text(picks_of.get(node, [])),
                "timetree_correspondence": _correspondence(picks_of.get(node, [])),
                "timetree_unfound": "+".join(map(str, unfound_of.get(node, []))),
                "conflict_with": names[conflict_with[node]] if node in conflict_with else "",
            }
        )
        row = report[-1]
        evidence = timetree.evidence(used[node]) if node in used else {c: "" for c in EVIDENCE_COLUMNS}
        row.update({f"timetree_{c}": v for c, v in evidence.items()})
        label = (synth_nodes or {}).get(node, "")
        row["synth_node"] = label
        # a node without annotations rests on the taxonomy alone: no source tree either way
        counts = support.get(label, {}) if label and support is not None else None
        for kind in ("supported_by", "conflicts_with", "resolves", "partial_path_of", "terminal"):
            row[f"synth_{kind}"] = "" if counts is None else str(counts.get(kind, 0))
        row.update({c: "" for c in ("calibration_sigma", "calibration_weight", "fitted_age", "calibration_residual",
                                    "calibration_z", "calibration_outlier")})
        row.update(calibration_rows.get(node, {}))
        row.update(precedence_age=f"{p_age[node]:.4f}", precedence_source=p_source[node])
        row["timetree_adjusted_age"] = f"{adjusted[node]:.4f}" if node in adjusted else ""
        cal = calibrations.get(node)
        row["calibration_age"] = f"{cal.age:.4f}" if cal is not None and not cal.fixed else ""
        result = checked.get(node)
        row["timetree_node_check"] = result["outcome"] if result else ""
        row["timetree_ncbi_ancestor"] = result["ancestor"] if result else ""
        row["timetree_genera_outside"] = str(len(result["outside"])) if result else ""
        row["timetree_genera_missing"] = str(len(result["missing"])) if result else ""
        row["timetree_probes"] = ";".join(f"{g}:{'lost' if inside is None else 'in' if inside else 'out'}"
                                          for g, inside in result["probes"]) if result else ""
        clade = by_clade.get(node)
        row["timetree_clade_check"] = "" if clade is None else clade["outcome"] + (
            "" if clade["shares"] is None else
            f";missing={clade['shares']['missing']:.3f};outside={clade['shares']['outside']:.3f}")
        corr = corr_of.get(node)
        row["timetree_correspondence_check"] = "" if corr is None else corr["outcome"] + (
            f";contradicts_{corr['contradicts']}" if corr.get("contradicts") else "") + (
            ";used" if corr.get("used") else "") + "".join(
            f";{t}({via}):{status}={'?' if share is None else f'{share:.3f}'}"
            for t, via, status, share in corr["taxa"])
        row["timetree_check_evidence"] = result.get("evidence", "") if result else ""
        attached_to = {o: t for t, o in attached_from.items()}
        row["timetree_check_use"] = (f"attached_to:{names[attached_to[node]]}" if node in attached_to
                                     else check_use.get(node, ""))
        row["calibration_from"] = names[attached_from[node]] if node in attached_from else ""
        row.update({c: "" for c in REQUERY_COLUMNS})
        row.update(requery_rows.get(node, {}))
        row.update({c: "" for c in RESERVED_COLUMNS})
        row["age_source"] = age_source(node)
        row["interpolated_from"] = (
            f"{names[anchors[node][0]]};{'tips' if anchors[node][1].is_leaf() else names[anchors[node][1]]}"
            if node in anchors else "")
        row["query_genera"] = query_genera(node)
        m = matched.get(node)
        row["reference_match"] = m["outcome"] if m else ""
        row["reference_time"] = f"{m['time']:.4f}" if m and m["time"] is not None else ""
        row["reference_adjusted_time"] = f"{m['adjusted_time']:.4f}" if m and m.get("adjusted_time") else ""
        row["reference_genera"] = str(m["reference_genera"]) if m else ""
    if diagnostics is not None:
        # what the node check decided and did, for the build's metadata (#204 review): the outcomes it decided by,
        # how the answers were used, the correspondence outcomes, and (above) whether the bounds settled
        diagnostics["outcomes"] = dict(Counter(d.get("outcome", "") for d in decided.values()))
        diagnostics["uses"] = dict(Counter(r["timetree_check_use"] for r in report if r["timetree_check_use"]))
        diagnostics["correspondence"] = dict(Counter(c["outcome"] for c in corr_of.values()))
        diagnostics.setdefault("bounds", {"total": 0, "settled": True, "rounds": 0})
    return tree, report


CORRESPONDENCE_MODES = ("report", "check")


def _correspondence_check(node, all_picks, found, basis, clade_check, tolerance) -> dict:
    """Whether the enclosing taxa an answer was asked with keep it to the node (#204).

    The picker of #210 (:class:`_Picker`) stands for a side by the genera's own taxa where TimeTree holds them,
    and otherwise by an enclosing taxon: one TimeTree gave in a genus's place (``remapped``) or a higher taxon
    (``higher``). What matters for the age is whether such a taxon reaches outside the *node*: then TimeTree's
    common ancestor of the picks holds a genus outside the node and picks from two of its children, which (where
    TimeTree's tree agrees with the backbone about the node) makes it an ancestor of the node. A taxon that only
    leaks into another child of the same node keeps the answer at the node (#204 review).

    Only enclosing taxa TimeTree found in the answer count; a pick it dropped or replaced is ``dropped``. Per
    enclosing taxon:

    - ``basis: clade``: ``outside_parent`` where more than ``tolerance`` of the taxon's genera in the synthesis
      lie outside the node's clade; else ``side_leak`` where more than ``tolerance`` lie outside its side's
      clade; else ``within``; ``unknown`` where it cannot be compared. Approximate, by the tolerance;
    - ``basis: run``: the picker uses only taxa that hold no genus of the run outside their side, so ``safe``
      is ``within`` (on the genera of the run), and ``indeterminate`` (some genus has no lineage) ``unknown``.
      The run never shows a taxon reaching outside the node.

    Returns ``outcome``: ``own`` (no enclosing taxon), else the first of ``outside_parent``, ``unknown``,
    ``side_leak``, ``within``, ``dropped`` that a taxon has; and ``taxa``: per enclosing taxon (taxon, remapped
    or higher, its status, the share of its genera outside the node, or None).
    """
    child_of = {}
    for child in node.child_node_iter():
        for leaf in child.leaf_iter():
            child_of[leaf.taxon.label] = child
    found = {int(i) for i in found or ()}
    statuses, taxa = [], []
    for picks in all_picks:
        for p in picks:
            if p.get("membership", "own") == "own":
                continue
            via = "higher" if p.get("via") == "higher" else "remapped"
            share = None
            if int(p["taxon"]) not in found:
                status = "dropped"
            elif basis == "clade":
                whole = clade_check(node, p["taxon"]) if clade_check is not None else None
                side = child_of.get(p["genus"])
                part = clade_check(side, p["taxon"]) if clade_check is not None and side is not None else None
                if whole is None:
                    status = "unknown"
                else:
                    share = whole["outside"]
                    status = ("outside_parent" if share > tolerance
                              else "side_leak" if part is not None and part["outside"] > tolerance else "within")
            else:
                status = "unknown" if p["membership"] == "indeterminate" else "within"
            statuses.append(status)
            taxa.append((p["taxon"], via, status, share))
    order = ("outside_parent", "unknown", "side_leak", "within", "dropped")
    outcome = "own" if not statuses else next(o for o in order if o in statuses)
    return {"outcome": outcome, "taxa": taxa}


def _other_node_use(tree, checked, mode, reported, known, raw, factor=3.0):
    """What ``ages.node_check.mode`` does with each answer that dates another node than intended (#123).

    ``checked`` holds the outcome of :mod:`timegraft.ttcheck` per node, ``reported`` the NCBI taxon TimeTree
    reports per answer (0 for an unnamed one), ``known`` the NCBI lineage of each genus of the run and ``raw``
    TimeTree's answer per node. The root keeps its answer whatever the check says. The modes, for an answer
    that dates another node (``wider``, ``narrower``, ``overlap`` or ``mismatch``):

    - ``report`` (and ``off``): kept as a calibration;
    - ``reject``: not used, the node is interpolated (#108);
    - ``downweight``: kept, with its sigma multiplied by ``factor``;
    - ``bound``: a one-sided constraint. A wider answer dates an ancestor of the node, so it is an upper bound
      on its age; a narrower one dates a clade within it, so it is a lower bound. The bound is used only where
      the ages without it break it (see :func:`date_topology`). An ``overlap`` or ``mismatch`` dates another
      node in no known direction, so it is no bound: it is kept with its sigma multiplied by ``factor``, as
      with ``downweight`` (#204 review);
    - ``attach``: a named answer is moved to the node of the backbone that holds exactly the genera of the run
      within the taxon TimeTree reports, when that node has no answer of its own that is kept; the rest is
      rejected. ``attach_bound``: the same, but the rest are bounds.

    Returns, per node with such an answer, what was done with it (``rejected``, ``downweighted``,
    ``upper_bound``, ``lower_bound`` or ``attached``); the attached nodes, each with the node whose answer it
    takes; the bounds (``upper_bound`` or ``lower_bound``) per node; and the sigma factor per node.
    """
    use: dict = {}
    attached_from: dict = {}
    bounds: dict = {}
    factors: dict = {}
    if mode in ("off", "report"):
        return use, attached_from, bounds, factors
    root = tree.seed_node
    flagged = [n for n in tree.preorder_node_iter()
               if n in checked and checked[n]["outcome"] in ttcheck.REJECT and n is not root]
    if mode.startswith("attach"):
        # the youngest node holding each set of genera of the run whose lineages are known
        node_of: dict[frozenset, dendropy.Node] = {}
        for node in tree.postorder_node_iter():
            if not node.is_leaf():
                node_of.setdefault(frozenset(l.taxon.label for l in node.leaf_iter()) & set(known), node)
        own = {n for n in raw if n not in flagged}  # nodes that keep an answer of their own
        for node in flagged:
            if not reported.get(node):
                continue
            ancestor = checked[node]["ancestor"]
            within = frozenset(g for g, path in known.items() if ancestor in path)
            target = node_of.get(within) if within else None
            if target is None or target is root or target in own or target in attached_from:
                continue
            attached_from[target] = node
            use[node] = "attached"
    for node in flagged:
        if node in use:
            continue
        if node in attached_from:
            # its own answer dates another node, and it takes the answer it was attached instead: its own is not
            # used, not even as a bound, so that the node has one calibration and one source of evidence
            use[node] = "rejected"
            continue
        if mode == "downweight":
            use[node], factors[node] = "downweighted", factor
        elif mode in ("bound", "attach_bound"):
            outcome = checked[node]["outcome"]
            if outcome in ttcheck.DIRECTIONAL:
                kind = "upper_bound" if outcome == "wider" else "lower_bound"
                use[node], bounds[node] = kind, kind
            else:  # overlap or mismatch: another node, in no known direction, so no bound (#204 review)
                use[node], factors[node] = "downweighted", factor
        else:
            use[node] = "rejected"
    return use, attached_from, bounds, factors


def _bound_side(value: float, kind: str, bound: float, tolerance: float = 1e-6) -> int:
    """Where an age lies against a bound of the node check (#123): 1 where it breaks the bound, -1 where it
    holds it with room to spare, 0 at the bound (within ``tolerance``, relative, so that a bound in use whose
    age sits on it is neither released nor counted as broken)."""
    over = math.log(value / bound) if value > 0 and bound > 0 else (value - bound)
    if kind == "lower_bound":
        over = -over
    return 1 if over > tolerance else -1 if over < -tolerance else 0


def _interpolated(source: str | None) -> str:
    """The source of an interpolated node: with the reason where a reference tree left it undated (#118)."""
    return f"interpolated_{source}" if source and source.startswith("reference_") else "interpolated"


def _precedence(tree, age, source):
    """The conflict rule before #52, on copies of ``age`` and ``source``: drops calibrations in place.

    A calibration that is not younger than its nearest dated ancestor is
    dropped; equal ages mean TimeTree does not resolve the node. A direct
    TimeTree age outranks one from enclosing taxa; between equals, the
    ancestor is kept.
    """
    root = tree.seed_node

    def dated_ancestor(node):
        up = node.parent_node
        while up is not None and up not in age:
            up = up.parent_node
        return up

    conflict, conflict_with = {}, {}
    changed = True
    while changed:
        changed = False
        for node in tree.preorder_node_iter():
            if node.is_leaf() or node is root or node not in age:
                continue
            anc = dated_ancestor(node)
            if anc is None or age[node] < age[anc]:
                continue
            if abs(age[node] - age[anc]) <= 1e-9 * max(1.0, age[anc]):
                del age[node]
                source[node] = "timetree_same_as_ancestor"
            elif source[anc] == "timetree_higher_taxa" and source[node] == "timetree" and anc is not root:
                conflict[anc] = age[node] / age[anc]
                conflict_with[anc] = node
                del age[anc]
                source[anc] = "dropped_inconsistent"
            else:
                conflict[node] = age[node] / age[anc]
                conflict_with[node] = anc
                del age[node]
                source[node] = "dropped_inconsistent"
            changed = True
            break
    return age, source, conflict, conflict_with


def _cache_entry(timetree, ids) -> dict:
    entry = timetree.cache.get(timetree._key(ids)) if hasattr(timetree, "cache") else None
    return entry if isinstance(entry, dict) else {}


def _valid_estimates(entry: dict) -> list[float]:
    """The study estimates of a cache entry that are usable ages (TimeTree can return sentinels such as -1)."""
    return [e for e in entry.get("estimates") or () if e and e > 0]


def _sigma(entry: dict, node, higher_taxa: bool, synth_nodes, support, settings) -> float:
    """Uncertainty of a TimeTree age (#52), with the configured settings and the node's synthesis support.

    A node added by taxonomy (#199) rests on taxonomy alone whether or not the annotations of the synthesis, which
    give the support of the other nodes, are at hand."""
    label = (synth_nodes or {}).get(node, "")
    taxonomy_only = label.startswith("taxonomy_") or (
        bool(label) and support is not None and not (support.get(label) or {}).get("supported_by"))
    return agefit.calibration_sigma(
        _valid_estimates(entry), entry.get("ci_low"), entry.get("ci_high"),
        higher_taxa=higher_taxa, taxonomy_only=taxonomy_only,
        floor=float(settings.get("sigma_floor", agefit.SIGMA_FLOOR)),
        single=float(settings.get("sigma_single", agefit.SIGMA_SINGLE)),
        higher_factor=float(settings.get("higher_taxa_factor", agefit.HIGHER_TAXA_FACTOR)),
        taxonomy_factor=float(settings.get("taxonomy_only_factor", agefit.TAXONOMY_ONLY_FACTOR)))


def _calibrations(tree, age, source, used, timetree, synth_nodes, support, settings, sigma_factor=None,
                  higher=None):
    """Every usable calibration with its uncertainty, whichever age method is used (#52).

    ``used`` gives the ids of the answer behind each calibration. The sigma of a calibration is multiplied by
    its ``sigma_factor``, if any: where TimeTree's raw and adjusted times differ too much
    (``ages.timetree_time.use: downweight``, #108), or where the answer dates another node
    (``ages.node_check.mode: downweight``, #123). ``higher`` holds the nodes whose answer comes from enclosing
    taxa; without it, those whose source is ``timetree_higher_taxa``.

    Returns the calibrations, each one's nearest calibrated ancestor (None
    for the root), and the nodes left out because their TimeTree age equals
    that of their nearest calibrated ancestor (TimeTree does not resolve
    them).
    """
    root = tree.seed_node
    calibrations: dict[dendropy.Node, agefit.Calibration] = {}
    parent: dict[dendropy.Node, dendropy.Node | None] = {}
    unresolved: set[dendropy.Node] = set()
    nearest: dict[dendropy.Node, dendropy.Node | None] = {}
    for node in tree.preorder_node_iter():
        if node.is_leaf():
            continue
        up = node.parent_node
        anc = None if up is None else (up if up in calibrations else nearest.get(up))
        nearest[node] = anc
        if node not in age:
            continue
        if node is not root and anc is not None and abs(age[node] - calibrations[anc].age) <= 1e-9 * max(
                1.0, calibrations[anc].age):
            unresolved.add(node)
            continue
        if source[node] == "configured":
            calibrations[node] = agefit.Calibration(age[node], 1.0, "configured", fixed=True)
        else:
            from_higher = node in higher if higher is not None else source[node] == "timetree_higher_taxa"
            # a node dated from the reference tree has no study estimates: the sigma of a single estimate
            entry = _cache_entry(timetree, used[node]) if node in used else {}
            sigma = _sigma(entry, node, from_higher, synth_nodes, support, settings)
            sigma *= (sigma_factor or {}).get(node, 1.0)
            calibrations[node] = agefit.Calibration(age[node], sigma, source[node])
        parent[node] = anc
    return calibrations, parent, unresolved


def _calibration_rows(calibrations) -> dict:
    """The uncertainty columns of node_ages.tsv, which do not depend on the age method."""
    return {node: {"calibration_sigma": f"{c.sigma:.4f}", "calibration_weight": f"{c.weight:.4f}"}
            for node, c in calibrations.items() if not c.fixed}


def _fit(tree, calibrations, parent, unresolved, source, settings):
    """Ages of the calibrated nodes from a weighted fit of all calibrations (#52); the rest is left undated."""
    depth: dict[dendropy.Node, int] = {}
    for node in tree.preorder_node_iter():
        depth[node] = 0 if node.parent_node is None else depth[node.parent_node] + 1
    new_source = {n: s for n, s in source.items() if n.is_leaf()}
    new_source.update({n: "timetree_same_as_ancestor" for n in unresolved})
    # answers that date another node than intended (#108): kept out of the fit, and interpolated
    new_source.update({n: s for n, s in source.items()
                       if s == "timetree_other_node" or s.startswith("reference_")})
    result = agefit.fit_ages(parent, depth, calibrations, min_gap=float(settings.get("min_gap", agefit.MIN_GAP)),
                             huber_k=float(settings.get("huber_k", agefit.HUBER_K)),
                             outlier_z=float(settings.get("outlier_z", agefit.OUTLIER_Z)))
    fitted = {n: 0.0 for n in tree.leaf_node_iter()}
    rows = {}
    for node, c in calibrations.items():
        fitted[node] = result.age[node]
        if c.fixed:
            new_source[node] = "configured"
            continue
        suffix = "_outlier" if node in result.outlier else ""
        new_source[node] = f"{c.source}_fit{suffix}"
        rows[node] = {
            "calibration_weight": f"{result.weight[node]:.4f}",
            "fitted_age": f"{result.age[node]:.4f}",
            "calibration_residual": f"{result.residual[node]:.4f}",
            "calibration_z": f"{result.z[node]:.3f}",
            "calibration_outlier": "yes" if node in result.outlier else "",
        }
    return fitted, new_source, rows, result


def _bracket(node, reference) -> tuple[float | None, float | None]:
    """The ages the rest of the tree allows a node: the oldest of its nearest dated descendants (tips at 0)
    and its nearest dated ancestor, from ``reference`` (ages of the other nodes; the node's own is ignored)."""
    up = node.parent_node
    while up is not None and up not in reference:
        up = up.parent_node
    stack, low = list(node.child_node_iter()), 0.0
    while stack:
        n = stack.pop()
        if n.is_leaf():
            continue
        if n in reference:
            low = max(low, reference[n])
        else:
            stack.extend(n.child_node_iter())
    return low, (reference[up] if up is not None else None)


def choose_time(raw: float, adjusted: float | None, settings: dict | None) -> tuple[float, bool]:
    """The time a TimeTree answer calibrates with under ``ages.timetree_time`` (#108), and whether its raw and
    adjusted times differ by more than ``factor``: the raw time, the adjusted one (``use: adjusted``, or
    ``replace`` where they differ), or the raw one with less weight (``downweight``, done by the caller)."""
    settings = settings or {}
    use = settings.get("use", "raw")
    if not adjusted or adjusted <= 0:
        return raw, False
    differs = max(adjusted / raw, raw / adjusted) > float(settings.get("factor", 1.5))
    if use == "adjusted" or (use == "replace" and differs):
        return adjusted, differs
    return raw, differs


def _requery(tree, calibrations, z, outliers, conflict, conflict_with, reference, used, ncbi, timetree, per_side,
             per_genus, settings, time_settings=None):
    """Re-query triggered nodes with disjoint picks and classify them (#53); the report columns per node.

    Both answers are taken at the time ``ages.timetree_time`` chooses (``time_settings``, #108), so that the
    first and the re-query compare like with like."""
    todo = rq.triggers(z, outliers, conflict, conflict_with, float(settings.get("z_trigger", rq.Z_TRIGGER)),
                       float(settings.get("ratio_trigger", rq.RATIO_TRIGGER)))
    rows = {}
    for node in tree.preorder_node_iter():
        if node not in todo or node not in calibrations or calibrations[node].fixed or node not in used:
            continue
        first = calibrations[node].age
        exclude = set(used[node])
        sides = [rq.disjoint_side([l.taxon.label for l in child.leaf_iter()], ncbi, exclude, per_side, per_genus)
                 for child in node.child_node_iter()]
        row = {c: "" for c in rq.COLUMNS}
        row["requery_trigger"] = todo[node]
        if sum(1 for s in sides if s) < 2:
            row.update(conflict_class="unresolved", conflict_detail="no_disjoint_picks")
            rows[node] = row
            continue
        # up to `attempts` disjoint pick sets, until TimeTree finds taxa on two sides
        again, ids = None, sorted({i for side in sides for i in side})
        for attempt in range(int(settings.get("attempts", 3))):
            if attempt:
                sides = [rq.disjoint_side([l.taxon.label for l in child.leaf_iter()], ncbi, exclude, per_side,
                                          per_genus, attempt) for child in node.child_node_iter()]
                if sum(1 for s in sides if s) < 2:
                    break
            ids = sorted({i for side in sides for i in side})
            again = timetree.split_age([s for s in sides if s])
            if again is not None:
                break
        if again is not None:  # at the same choice of time as the first answer (#108)
            again = choose_time(again, _cache_entry(timetree, ids).get("adjusted_age"), time_settings)[0]
        evidence = timetree.evidence(ids) if hasattr(timetree, "evidence") else {}
        # only usable estimates count towards confidence, as towards the uncertainty
        n_first = len(_valid_estimates(_cache_entry(timetree, used[node])))
        n_again = len(_valid_estimates(_cache_entry(timetree, ids))) if again is not None else 0
        cls, detail, confidence = rq.classify(first, again, reference.get(node, first), n_first, n_again,
                                              float(settings.get("move", rq.MOVE)),
                                              bracket=_bracket(node, reference))
        row.update(requery_ids="+".join(map(str, ids)), requery_age="" if again is None else f"{again:.4f}",
                   requery_mrca_ncbi=evidence.get("mrca_ncbi", "") if again is not None else "",
                   requery_n_estimates=str(n_again) if again is not None else "",
                   conflict_class=cls, conflict_detail=detail, conflict_confidence=confidence)
        rows[node] = row
    return rows


def age_fit_summary(report: list[dict], severe: float = 1.5) -> dict:
    """Conflict metrics over all calibrations, for the final ages and for the precedence rule (#52)."""
    calibrations, final, precedence = {}, {}, {}
    for row in report:
        # the calibrations of the fit, which carry their uncertainty in either method. The age a calibration
        # used: TimeTree's raw or adjusted time (#108), or the time of the answer a node was attached (#123),
        # which has no TimeTree answer of its own in timetree_age; older reports have only the raw time
        used_age = row.get("calibration_age") or row.get("timetree_age")
        if not used_age or not row.get("calibration_sigma"):
            continue
        calibrations[row["node"]] = agefit.Calibration(float(used_age), float(row["calibration_sigma"]))
        final[row["node"]] = float(row["age"])
        precedence[row["node"]] = float(row["precedence_age"])
    return {
        "final": agefit.misfit(final, calibrations, severe),
        "precedence": agefit.misfit(precedence, calibrations, severe),
        "outliers": sum(1 for r in report if r.get("calibration_outlier") == "yes"),
    }


# genera.tsv (#47). The first four columns are as before; the rest is evidence for the
# consistency layer (#46) and does not change how a genus is matched or placed.
GENERA_COLUMNS = (
    "genus", "status", "ott_id", "ncbi_id",
    # how the name was matched in OTT (static source only); ott_resolution is "col" where COL chose
    # between OTT homonyms (#48)
    "ott_resolution", "ott_candidates", "ott_candidates_in_context", "ott_candidate_ids", "ott_flags", "ott_sourceinfo",
    "ott_ncbi_ids", "ott_worms_ids", "ott_gbif_ids",
    # OTT lineage of the matched genus
    "ott_family", "ott_order", "ott_class", "ott_phylum",
    # where it sits in the synthetic tree
    "anchor_node", "anchor_clade_genera", "n_species_ott", "n_species_in_synthesis",
    # how a genus that is not a node of the synthesis was anchored on its species (#51)
    "anchor_rule", "anchor_fallback", "anchor_basis", "anchor_species", "anchor_species_inside", "anchor_outside_share",
    "anchor_outside_species", "anchor_mrca_node", "anchor_mrca_clade_genera",
    # lineage from the reference records: the most common name per rank, and its share
    "records_n", "records_family", "records_family_share", "records_order", "records_order_share",
    "records_class", "records_class_share", "records_phylum", "records_phylum_share",
    # COL XR as identifier hub (#48): the COL usage, its lineage, and the NCBI and OTT ids derived from it
    *COL_GENUS_COLUMNS,
    # the NCBI id the genus is sent to TimeTree with, and where it came from (#48)
    "join_ncbi_id", "join_ncbi_source",
    # placement concordance (#49; details in concordance.tsv): rank level at which the OTT placement and the
    # reference family part, and the merged NCBI ids part; share of barcode neighbours in the phyla of the
    # backbone sisters; flag, review, empty or not_evaluable
    "lineage_distance", "merged_id_distance", "neighbour_concordance", "concordance_flag",
    # re-anchoring of flagged genera (#50): what was done, from where to where, why, on whose authority
    "placement_action", "original_status", "original_anchor", "reanchor_target", "reanchor_how",
    # where within the target the genus was attached, and on how many of its species inside the target (#70)
    "reanchor_species_inside",
    "reanchor_trigger", "reanchor_source", "reanchor_note",
    # NCBI ids of a re-anchored genus checked against its new place, and dropped (#69; which, in concordance.tsv)
    "reanchor_ids_checked", "reanchor_ids_dropped",
)
GENERA_RESERVED = ()
LINEAGE_RANKS = ("family", "order", "class", "phylum")


def records_lineage(records) -> dict[str, dict[str, str]]:
    """Per genus, the most common family, order, class and phylum among its records, with its share.

    The share is over the records of the genus that name that rank. This is
    the reference lineage that placement concordance compares OTT with (#49).
    """
    from collections import Counter, defaultdict

    counts: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    n: Counter = Counter()
    for record in records:
        genus = (record.get("genus") or "").strip()
        if not genus:
            continue
        n[genus] += 1
        for rank in LINEAGE_RANKS:
            name = (record.get(rank) or "").strip()
            if name:
                counts[genus][rank][name] += 1
    out = {}
    for genus in n:
        row = {"records_n": str(n[genus])}
        for rank in LINEAGE_RANKS:
            c = counts[genus][rank]
            if c:
                name, votes = c.most_common(1)[0]
                row[f"records_{rank}"], row[f"records_{rank}_share"] = name, f"{votes / sum(c.values()):.3f}"
            else:
                row[f"records_{rank}"], row[f"records_{rank}_share"] = "", ""
        out[genus] = row
    return out


def genera_rows(matches: dict[str, dict], *extra: dict[str, dict]) -> list[dict]:
    """Rows of genera.tsv: the match of each genus, plus any per-genus columns in ``extra``."""
    rows = []
    for genus, match in sorted(matches.items()):
        row = {c: "" for c in GENERA_COLUMNS}
        row.update({k: ("" if v is None else v) for k, v in match.items() if k in GENERA_COLUMNS})
        for table in extra:
            row.update({k: v for k, v in (table.get(genus) or {}).items() if k in GENERA_COLUMNS})
        row["genus"] = genus
        rows.append(row)
    return rows


def timetree_summary(report: list[dict], crowns: list[dict] | None = None) -> dict:
    """How much TimeTree evidence the outputs carry, for metadata.json."""
    from collections import Counter

    evidence, versions = Counter(), Counter()
    for row in list(report) + list(crowns or []):
        if row.get("query_ids"):
            evidence[row.get("timetree_evidence") or "none"] += 1
            if row.get("timetree_api_version"):
                versions[row["timetree_api_version"]] += 1
    return {"queries_by_evidence": dict(evidence), "api_versions": dict(versions)}


JOIN_MODES = ("ott", "col")
JOIN_CONFIDENCE = ("high", "medium")


def join_ncbi(ncbi: dict[str, object], matches: dict[str, dict], col_rows: dict[str, dict],
              info: dict[str, dict] | None = None, mode: str = "col") -> dict[str, dict[str, str]]:
    """Choose the NCBI id each genus is sent to TimeTree with; changes ``ncbi`` in place (#48).

    With ``mode`` ``ott`` the id is OTT's, as before. With ``col`` a COL-derived
    id of ``high`` or ``medium`` confidence replaces it where OTT has none, or
    where it is another of the ids OTT merged into the genus (OTT lists them in
    no particular order, and the first is not always right: for Onchidella it
    is the sand dollar Peronella). A COL id that OTT does not hold at all is
    not used, only reported (``col_ncbi_vs_ott`` = ``different``), since that
    is a disagreement for placement concordance (#49) to weigh, not a join.
    Species ids are left alone. Returns the ``join_ncbi_*`` and
    ``col_ncbi_vs_ott`` columns per genus.
    """
    if mode not in JOIN_MODES:
        raise ValueError(f"unknown col.join {mode!r}; use one of {', '.join(JOIN_MODES)}")
    out = {}
    for genus, match in matches.items():
        ott_first = "" if match.get("ncbi_id") in (None, "") else str(match["ncbi_id"])
        ott_ids = (info or {}).get(genus, {}).get("ott_ncbi_ids", "")
        col = col_rows.get(genus) or {}
        relation = compare_ids(col.get("col_ncbi_id", ""), ott_ids, ott_first)
        row = {"join_ncbi_id": ott_first, "join_ncbi_source": "ott" if ott_first else "", "col_ncbi_vs_ott": relation}
        usable = (mode == "col" and col.get("col_confidence") in JOIN_CONFIDENCE and col.get("col_ncbi_id")
                  and match.get("ott_id") not in (None, ""))
        if usable and (relation == "merged" or not ott_first):
            new = int(col["col_ncbi_id"])
            value = ncbi.get(genus)
            if isinstance(value, (list, tuple)):
                ncbi[genus] = [new] + list(value[1:])
            else:
                ncbi[genus] = new
            row.update(join_ncbi_id=str(new), join_ncbi_source="col")
        out[genus] = row
    return out
