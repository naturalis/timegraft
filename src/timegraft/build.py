"""Building one dated subtree per genus."""

from __future__ import annotations

import logging
import math
import shutil
import statistics
import subprocess
import tempfile
import time
from collections.abc import Iterable, Mapping
from pathlib import Path

import dendropy
import numpy as np

from . import alignment, distances, edgefit, mltree
from .bionj import bionj
from .dating import chronos_ultrametric, crown_age, lsd2_ultrametric, mean_root_to_tip, mpl_ultrametric
from .rooting import _root_split, copy_tree, root_genus, root_uncertainty
from .seqio import read_fasta, write_fasta

log = logging.getLogger(__name__)


def align_mafft(items: list[tuple[str, str]], threads: int = 1) -> list[tuple[str, str]]:
    """Align with MAFFT; returns sequences in input order."""
    if shutil.which("mafft") is None:
        raise RuntimeError("mafft not found on PATH; install it or set align: none")
    with tempfile.TemporaryDirectory() as tmp:
        infile = Path(tmp) / "in.fasta"
        # neutral names so unit identifiers never upset the aligner
        write_fasta(infile, [(f"s{i}", seq.replace("-", "")) for i, (_, seq) in enumerate(items)])
        result = subprocess.run(
            ["mafft", "--auto", "--quiet", "--thread", str(threads), str(infile)],
            check=True,
            capture_output=True,
            text=True,
        )
        outfile = Path(tmp) / "out.fasta"
        outfile.write_text(result.stdout)
        aligned = dict(read_fasta(outfile))
    return [(name, aligned[f"s{i}"]) for i, (name, _) in enumerate(items)]


def prepare_sequences(items: list[tuple[str, str]], method: str, align: str, trim: float = 0,
                      codes: Mapping[str, int] | None = None, trim_max_length: int = 0) -> list[tuple[str, str]]:
    """The sequences as a distance ``method`` needs them: unchanged for alignment-free methods, otherwise
    aligned and trimmed as :func:`align_genus` does (``align`` ``none``, ``mafft`` or ``codon``)."""
    if not distances.NEEDS_ALIGNMENT.get(method, False):
        return items
    if align == "none" and len({len(seq) for _, seq in items}) > 1:
        raise ValueError(
            f"distance method {method!r} needs aligned sequences but lengths differ; set align: mafft or codon"
        )
    return align_genus(items, {"align": align, "trim": trim, "trim_max_length": trim_max_length}, codes)[0]


def build_genus(
    genus: str,
    ingroup: list[tuple[str, str]],
    outgroup: list[tuple[str, str]],
    stem_age: float,
    marker_cfg: dict,
    known_crowns: dict[str, float],
    timetree_crowns: dict[str, float] | None = None,
    rooting: dict | None = None,
    rate: tuple[float | None, str] | None = None,
    crown_basis: dict[str, str] | None = None,
    unit_species: Mapping[str, Iterable[str]] | None = None,
    unit_codes: Mapping[str, int] | None = None,
) -> tuple[dendropy.Tree, dict]:
    """Return the dated ingroup subtree and a provenance record.

    ``known_crowns`` holds, per genus, a point age or a mapping with ``age``,
    ``min`` and ``max`` (see ``dating.crown_age``). ``rate`` is the substitution
    rate for this genus and where it came from (see ``rates.Rates``); without
    it the marker's ``crown_age.rate`` is used.

    ``rooting`` holds ``rule`` (tolerant or strict), ``fallback`` (mad or
    midpoint), ``uncertainty`` (whether to record how much the crown age
    and PD depend on the root, #34) and ``misplaced_action`` (``keep`` the
    units that the root puts among the outgroup, or ``set_aside``: build the
    subtree without them, once, and list them in ``misplaced_set_aside`` to
    be placed later like units set aside by screening, #75); the defaults are
    tolerant, mad, true and keep.
    ``crown_basis`` gives per genus which species the TimeTree crown age is
    the crown of (``sampled``, ``global``, ``global_fallback``; #54).
    ``unit_species`` gives per unit the species named among its records
    (:func:`species_names`); where the units of the subtree lump species, the
    barcodes do not cap the crown age (#79). ``unit_codes`` gives per unit
    its genetic code as the record filter resolved it, for ``align: codon``
    (#148); units without one are read under any of the codes tried.
    """
    rooting = rooting or {}
    if len(ingroup) < 2:
        raise ValueError("build_genus needs at least two units")
    try:
        items, labels, unrooted, built = genus_tree(genus, ingroup + outgroup, marker_cfg,
                                                    {n for n, _ in ingroup}, unit_codes)
    except TooFewRetained as few:
        return _single_unit(genus, few, stem_age, outgroup)
    # units the alignment screen left out (#210) never reached the tree; the rest of the build, and its
    # rebuilds without misplaced units or rate outliers, work on the retained units only
    failed = built.get("_set_aside") or {}
    out_failed = built.get("_outgroup_set_aside") or {}
    ingroup = [(n, s) for n, s in ingroup if n not in failed]
    outgroup = [(n, s) for n, s in outgroup if n not in out_failed]
    screen = _screen_columns(built)
    in_names, out_names = [n for n, _ in ingroup], [n for n, _ in outgroup]
    uncertainty = rooting.get("uncertainty", True)
    before = copy_tree(unrooted) if uncertainty else None  # root_genus changes the tree it is given
    tree, how, rooted = root_genus(unrooted, in_names, out_names,
                                   rule=rooting.get("rule", "tolerant"), fallback=rooting.get("fallback", "mad"))
    misplaced_action = rooting.get("misplaced_action", "keep")
    if misplaced_action not in ("keep", "set_aside"):
        raise ValueError(f"rooting.misplaced_action must be keep or set_aside, not {misplaced_action!r}")
    if misplaced_action == "set_aside" and rooted["misplaced"]:
        kept = [(n, s) for n, s in ingroup if n not in set(rooted["misplaced"])]
        if len(kept) >= 2:
            # rebuild without them, once: units misplaced in the rebuilt tree are kept (#75)
            tree, provenance = build_genus(genus, kept, outgroup, stem_age, marker_cfg, known_crowns,
                                           timetree_crowns, {**rooting, "misplaced_action": "keep"}, rate,
                                           crown_basis, unit_species, unit_codes)
            _carry_screen(provenance, screen)
            provenance.update(misplaced_set_aside=";".join(rooted["misplaced"]), misplaced_action="set_aside",
                              tree_seconds=_seconds(built, provenance),
                              align_seconds=_seconds(built, provenance, "align_seconds"))
            return tree, provenance
        misplaced_action = "kept: fewer than two units would be left"

    crown_cfg = marker_cfg["crown_age"]
    genus_rate, rate_source = rate if rate is not None else (crown_cfg.get("rate"), "default")
    root_to_tip = mean_root_to_tip(tree)
    screening = marker_cfg.get("screening") or {}
    outliers = rate_outliers(tree, float(screening.get("rate_outlier_z", 3.5)), labels=in_names)
    # without an explicit action, set aside only where screening is on for the marker (COI), as #73 measured;
    # with screening off or not configured (ITS until calibrated), only list them, as screen_units.py reads a
    # missing ``enabled`` as off
    action = screening.get("rate_outlier_action", "set_aside" if screening.get("enabled", False) else "flag")
    if action not in ("flag", "set_aside"):
        raise ValueError(f"screening.rate_outlier_action must be flag or set_aside, not {action!r}")
    if action == "set_aside" and outliers["units"]:
        kept = [(n, s) for n, s in ingroup if n not in set(outliers["units"])]
        if len(kept) >= 2:
            # rebuild without them; they are placed later like units set aside by screening
            flagged = {**marker_cfg, "screening": {**screening, "rate_outlier_action": "flag"}}
            tree, provenance = build_genus(genus, kept, outgroup, stem_age, flagged, known_crowns, timetree_crowns,
                                           rooting, rate, crown_basis, unit_species, unit_codes)
            _carry_screen(provenance, screen)
            provenance.update(rate_outliers=";".join(outliers["units"]), rate_outlier_z=outliers["max_z"],
                              rate_outlier_action="set_aside", tree_seconds=_seconds(built, provenance),
                              align_seconds=_seconds(built, provenance, "align_seconds"))
            return tree, provenance
        outliers["action"] = "kept: fewer than two units would be left"

    def species_count(units) -> int:
        """Species named among the records of ``units`` (#79)."""
        return len({n for unit in units for n in (unit_species or {}).get(unit, ())})

    n_species = species_count(in_names)
    in_set = set(in_names)

    def choose_crown(t: dendropy.Tree):
        # counted on the units of this tree: an alternative without the misplaced units has fewer (#79)
        units = [leaf.taxon.label for leaf in t.leaf_node_iter() if leaf.taxon.label in in_set]
        return crown_age(
            genus,
            stem_age,
            t,
            known_crowns,
            method=crown_cfg["method"],
            rate=genus_rate,
            fraction=crown_cfg.get("fraction"),
            cap_fraction=crown_cfg.get("cap_fraction", 0.9),
            suggested=timetree_crowns,
            timetree_bound=crown_cfg.get("timetree_bound", "max"),
            estimate=crown_cfg.get("estimate", "minimum"),
            plausibility=crown_cfg.get("plausibility"),
            n_units=len(units),
            n_species=species_count(units) if unit_species is not None else None,
        )

    dating = marker_cfg.get("dating", {"method": "mpl"})

    if dating.get("method", "mpl") not in ("mpl", "lsd2", "chronos"):
        raise ValueError(f"unknown dating method {dating.get('method')!r}; use mpl, lsd2 or chronos")

    def date(t: dendropy.Tree, age: float) -> dendropy.Tree:
        if dating.get("method", "mpl") == "chronos":
            return chronos_ultrametric(
                t, age, model=dating.get("model", "correlated"), lam=float(dating.get("lambda", 1.0)),
                executable=dating.get("rscript", "Rscript"),
            )
        if dating.get("method", "mpl") == "lsd2":
            return lsd2_ultrametric(
                t, age, seq_length=int(dating.get("seq_length", 650)),
                executable=dating.get("executable", "lsd2"),
            )
        return mpl_ultrametric(t, age)

    by_rate_method = crown_cfg["method"] == "rate"
    crown = choose_crown(tree)
    chosen_split = _root_split(tree)
    tree = date(tree, crown.age)
    spread = {"root_ambiguity": "", "root_alternatives": "", "crown_age_min": "", "crown_age_max": "",
              "pd_rel_range": ""}
    if uncertainty:
        spread = _root_spread(before, in_names, out_names, rooted["misplaced"], tree, crown,
                              chosen_split, choose_crown, date)
    provenance = {
        "genus": genus,
        "n_units": len(ingroup),
        "n_species": n_species if unit_species is not None else "",
        "stem_age": f"{stem_age:.4f}",
        "crown_age": f"{crown.age:.4f}",
        "crown_source": crown.source,
        "crown_lower": "" if crown.lower is None else f"{crown.lower:.4f}",
        "crown_upper": "" if crown.upper is None else f"{crown.upper:.4f}",
        "crown_upper_source": crown.upper_source,
        "barcode_age": "" if crown.barcode is None else f"{crown.barcode:.4f}",
        "timetree_crown": "" if crown.timetree is None else f"{crown.timetree:.4f}",
        "crown_basis": (crown_basis or {}).get(genus, "") if crown.timetree is not None else "",
        "crown_plausibility": crown.plausibility,
        "timetree_ratio": "" if crown.timetree_ratio is None else f"{crown.timetree_ratio:.2f}",
        "ratio_allowed": "" if crown.ratio_allowed is None else f"{crown.ratio_allowed:.2f}",
        "crown_decision": crown_decision(crown, (crown_basis or {}).get(genus, "")),
        "root_to_tip": f"{root_to_tip:.6f}",
        "rate_outliers": ";".join(outliers["units"]),
        "rate_outlier_z": outliers["max_z"],
        "rate_outlier_action": (outliers.get("action") or "flag") if outliers["units"] else "",
        "rate": f"{genus_rate:.5f}" if by_rate_method and genus_rate else "",
        "rate_source": rate_source if by_rate_method and genus_rate else "",
        "rooting": how,
        "violations": rooted["violations"],
        "misplaced": ";".join(rooted["misplaced"]),
        "misplaced_set_aside": "",
        "misplaced_action": misplaced_action if rooted["misplaced"] and misplaced_action != "keep" else "",
        **spread,
        "dating": dating.get("method", "mpl"),
        "tree_method": built["method"],
        "tree_model": built["model"],
        # the scale of the branch lengths, so that calibration keeps different scales apart (#220 review)
        "length_scale": built.get("length_scale", ""),
        "tree_program": built.get("tree_program", ""),
        "tree_seconds": f"{built['seconds']:.2f}",
        "align_seconds": built.get("align_seconds", ""),
        # tree: auto (#148): the route, why, and the measures of the alignment it was decided on
        **{k: built.get(k, "") for k in ROUTE_COLUMNS},
        # the overlap check of the alignment (#210)
        **screen,
        "outgroup": ";".join(n for n, _ in outgroup),
        "status": "subtree",
        # not provenance columns: what tree sets need to recompute the crown at full precision (#144)
        "_crown_inputs": {"distance": root_to_tip, "crown_age": crown.age, "timetree": crown.timetree,
                          "rate": genus_rate if by_rate_method and genus_rate else None},
    }
    if built["bootstrap"]:
        provenance["_topologies"] = _topologies(built["bootstrap"], in_names, out_names, rooting, choose_crown,
                                                date)
    return tree, provenance


ROUTE_COLUMNS = ("route", "route_reason", "align", "aln_gap_cells", "aln_frame_breaking", "max_ingroup_p",
                 "divergence_flag")
ROUTE_DEFAULTS = {
    "ml_max_sequences": 100,   # genera with more sequences (outgroup included) get BioNJ, for run time (#150)
    "max_gap_cells": 0.10,     # alignment worse than this: k-mer distances instead
    "max_frame_breaking": 0.05,  # share of ingroup units with a frame-breaking gap above which the same holds
    "max_divergence": 0.30,    # largest ingroup p-distance above which the genus is flagged
    "kmer_k": 8,               # k of the k-mer route
}


# added to how a genus was aligned where its alignment was cut to the reference barcodes' columns (#221)
BARCODE_CUT = ", cut to the reference barcodes"
BARCODE_NOT_CUT = ", not cut: reference barcodes not placed"


def align_genus(items: list[tuple[str, str]], marker_cfg: dict, codes: Mapping[str, int] | None = None
                ) -> tuple[list[tuple[str, str]], str]:
    """Align a genus as the marker says, then trim the ends (#148). Returns the alignment and how it was made.

    ``align``: ``none`` (the input is aligned), ``mafft`` (MAFFT on nucleotides) or ``codon`` (MAFFT, then a
    codon-aware alignment whose frames follow it, :func:`timegraft.alignment.codon_align`, each unit read under
    its genetic code from ``codes`` where given; where that fails, the nucleotide alignment is kept, and the
    reason recorded: ``mafft (no open frame)`` or ``mafft (no phase evidence)``). ``trim``: leading and trailing
    columns covered by fewer than this share of the sequences are cut (0: none); ``trim_max_length``: that share
    is counted over the sequences of at most this many bases (0: all; #210); ``trim_reference``: where no
    sequence is that short, the alignment is cut to the columns these reference sequences take (``coi``, the
    shipped COI barcodes, or a FASTA path; #221), and ``how`` says so.
    """
    how = marker_cfg.get("align", "none")
    if how == "none":
        if len({len(seq) for _, seq in items}) > 1:
            raise ValueError("the sequences are not aligned; set the marker's align to mafft or codon")
        aligned = items
    elif how == "mafft":
        aligned = align_mafft(items)
    elif how == "codon":
        nt = align_mafft(items)
        unit_codes = [int(codes[n]) if codes and codes.get(n) else None for n, _ in items]
        codon, reason = alignment.codon_align(items, nt, unit_codes) if len(items) > 1 else (nt, "")
        aligned, how = (codon, "codon") if codon is not None else (nt, f"mafft ({reason})")
    else:
        raise ValueError(f"unknown align option {how!r}; none, mafft or codon")
    trimmed, cut = alignment.trim_with_reference(aligned, float(marker_cfg.get("trim", 0) or 0),
                                                 int(marker_cfg.get("trim_max_length", 0) or 0),
                                                 alignment.references(marker_cfg.get("trim_reference") or ""))
    if cut == "cut":
        how += BARCODE_CUT
    elif cut:  # needed, but the references were not placed well enough: flagged, the whole alignment kept
        how += f"{BARCODE_NOT_CUT} ({cut.removeprefix('not cut: ')})"
    return trimmed, how


SCREEN_COLUMNS = ("aln_columns", "min_pair_overlap", "aln_columns_initial", "min_pair_overlap_initial",
                  "overlap_rounds", "overlap_set_aside", "overlap_flagged", "overlap_action", "outgroup_set_aside")


def _pairs(reasons: dict[str, str]) -> str:
    return ";".join(f"{u}:{r}" for u, r in sorted(reasons.items()))


def _unpairs(text: str) -> dict[str, str]:
    return dict(item.rsplit(":", 1) for item in text.split(";")) if text else {}


def _screen_columns(built: dict) -> dict:
    """The provenance of the alignment screen (#210): ``overlap_set_aside`` the ingroup units left out, with
    their reason, ``overlap_flagged`` those only listed (``action: flag``), ``outgroup_set_aside`` outgroup
    units left out, and ``overlap_action`` set_aside where any unit was left out, flag where units were only
    listed, else empty."""
    failed, flagged = built.get("_set_aside") or {}, built.get("_flagged") or {}
    out_failed = built.get("_outgroup_set_aside") or {}
    action = "set_aside" if failed else ("flag" if flagged else "")
    return {"aln_columns": built.get("aln_columns", ""), "min_pair_overlap": built.get("min_pair_overlap", ""),
            "aln_columns_initial": built.get("aln_columns_initial", ""),
            "min_pair_overlap_initial": built.get("min_pair_overlap_initial", ""),
            "overlap_rounds": built.get("overlap_rounds", ""), "overlap_set_aside": _pairs(failed),
            "overlap_flagged": _pairs(flagged), "overlap_action": action, "outgroup_set_aside": _pairs(out_failed)}


def _carry_screen(provenance: dict, outer: dict) -> None:
    """After a rebuild without some units, the screen of the first build and of the rebuild together: units
    left out by either and the first alignment's initial figures; ``overlap_rounds`` and the final figures are
    those of the rebuild, whose alignment the tree is inferred from."""
    for key in ("overlap_set_aside", "overlap_flagged", "outgroup_set_aside"):
        provenance[key] = _pairs({**_unpairs(outer[key]), **_unpairs(provenance.get(key, ""))})
    for key in ("aln_columns_initial", "min_pair_overlap_initial"):
        if outer[key] != "":
            provenance[key] = outer[key]
    provenance["overlap_action"] = ("set_aside" if provenance["overlap_set_aside"]
                                    else "flag" if provenance["overlap_flagged"] else "")


def _single_unit(genus: str, few: TooFewRetained, stem_age: float, outgroup) -> tuple[dendropy.Tree, dict]:
    """A genus of which fewer than two ingroup units pass the alignment screen: a single tip, grafted as a
    single-unit genus is (``n_units`` 1, ``status`` single_unit), its other units set aside to be placed."""
    tree = dendropy.Tree.get(data=f"'{few.kept}';", schema="newick", preserve_underscores=True)
    screen = _screen_columns({**few.screen, "_set_aside": few.excluded})
    screen["overlap_action"] = "single: fewer than two units retained"
    from .graft import PROVENANCE_COLUMNS
    provenance = {col: "" for col in PROVENANCE_COLUMNS}
    provenance.update(genus=genus, n_units=1, stem_age=f"{stem_age:.4f}", crown_age="0", crown_source="single_unit",
                      tree_method="", tree_model="", tree_seconds="0.00", status="single_unit", **screen,
                      outgroup=";".join(n for n, _ in outgroup))
    return tree, provenance


def checked_alignment(items: list[tuple[str, str]], marker_cfg: dict, codes: Mapping[str, int] | None,
                      ingroup: set[str]) -> tuple[list[tuple[str, str]], str, dict]:
    """:func:`align_genus`, then the overlap check of ``alignment_check`` (#210), if the marker has one.

    A codon alignment longer than ``max_columns`` is made again on nucleotides alone, and kept if that is short
    enough. Returns the alignment, how it was made, and for the provenance ``aln_columns``,
    ``min_pair_overlap`` and ``_set_aside``: the ingroup units that fail the check, with their reason
    (``no_overlap`` or ``staggered``), for :func:`build_genus` to leave out of the subtree.
    """
    prepared, how = align_genus(items, marker_cfg, codes)
    cfg = marker_cfg.get("alignment_check") or {}
    if not cfg:
        return prepared, how, {}
    min_overlap, max_columns = int(cfg.get("min_overlap", 300)), cfg.get("max_columns")
    check = alignment.overlap_check(prepared, ingroup, min_overlap, max_columns)
    if check["too_long"] and how.split(",")[0] == "codon":
        again, again_how = align_genus(items, {**marker_cfg, "align": "mafft"}, codes)
        recheck = alignment.overlap_check(again, ingroup, min_overlap, max_columns)
        if not recheck["too_long"]:
            prepared, how, check = again, f"mafft (codon alignment of {check['columns']} columns)", recheck
    set_aside = {u: "no_overlap" for u in check["no_overlap"]}
    set_aside.update({u: "staggered" for u in check["staggered"]})
    return prepared, how, {"aln_columns": check["columns"],
                           "min_pair_overlap": "" if check["min_pair_overlap"] is None else check["min_pair_overlap"],
                           "_set_aside": set_aside}


class TooFewRetained(Exception):
    """Fewer than two ingroup units of a genus pass the alignment screen (#210 review): the genus is built as
    a single unit, ``kept``, and the others (``excluded``, unit and reason) are placed later."""

    def __init__(self, kept: str, excluded: dict[str, str], screen: dict):
        super().__init__(f"fewer than two units retained; kept {kept}")
        self.kept, self.excluded, self.screen = kept, excluded, screen


def screened_alignment(items: list[tuple[str, str]], marker_cfg: dict, codes: Mapping[str, int] | None,
                       ingroup: set[str]) -> tuple[list[tuple[str, str]], list[tuple[str, str]], str, dict]:
    """The alignment a genus tree is inferred from: aligned, checked, and screened before any distance or tree.

    With ``alignment_check.action: set_aside`` (the default), ingroup units that fail :func:`checked_alignment`
    are removed and the rest aligned and checked again, until none fails. Whatever the action, no pair of the
    final alignment is left without a site in common (:func:`alignment.without_common_sites`): an outgroup unit
    goes first, then the ingroup unit with fewer sites. ``flag`` only lists the units that fail the check
    (``_flagged``). Returns the alignment, the retained items unaligned, how it was aligned, and the check:
    ``aln_columns`` and ``min_pair_overlap`` of the final alignment and of the first (``_initial``), the
    ``overlap_rounds`` aligned, and ``_set_aside`` (ingroup) and ``_outgroup_set_aside`` (unit and reason).
    Raises :class:`TooFewRetained` where fewer than two ingroup units would be left.
    """
    cfg = marker_cfg.get("alignment_check") or {}
    prepared, how, checked = checked_alignment(items, marker_cfg, codes, ingroup)
    if not cfg:
        return prepared, items, how, checked
    action = cfg.get("action", "set_aside")
    if action not in ("flag", "set_aside"):
        raise ValueError(f"alignment_check.action must be flag or set_aside, not {action!r}")
    screen = {"aln_columns_initial": checked["aln_columns"], "min_pair_overlap_initial": checked["min_pair_overlap"],
              "_flagged": dict(checked["_set_aside"]) if action == "flag" else {}}
    retained, current_in = list(items), {n for n, _ in items if n in ingroup}
    excluded: dict[str, str] = {}
    rounds = 1
    while True:
        failed = {u: r for u, r in checked["_set_aside"].items() if u in current_in} if action == "set_aside" else {}
        if not failed:
            failed = alignment.without_common_sites(prepared, current_in)
        if not failed:
            break
        left = sorted(current_in - set(failed))
        if len(left) < 2:
            if not left:  # keep the ingroup unit with the most sites, ties by name
                sites = {n: sum(c in alignment.NUC for c in s) for n, s in prepared if n in current_in}
                left = [min(sites, key=lambda n: (-sites[n], n))]
            excluded.update({u: r for u, r in failed.items() if u in current_in and u != left[0]})
            screen.update(overlap_rounds=rounds)
            raise TooFewRetained(left[0], {u: r for u, r in excluded.items() if u in ingroup}, screen)
        excluded.update(failed)
        current_in = set(left)
        retained = [(n, s) for n, s in retained if n not in failed]
        prepared, how, checked = checked_alignment(retained, marker_cfg, codes, current_in)
        rounds += 1
    screen.update(aln_columns=checked["aln_columns"], min_pair_overlap=checked["min_pair_overlap"],
                  overlap_rounds=rounds,
                  _set_aside={u: r for u, r in excluded.items() if u in ingroup},
                  _outgroup_set_aside={u: r for u, r in excluded.items() if u not in ingroup})
    return prepared, retained, how, screen


def genus_tree(genus: str, items: list[tuple[str, str]], marker_cfg: dict, ingroup: set[str] | None = None,
               codes: Mapping[str, int] | None = None):
    """The unrooted tree of a genus and its outgroup units, built as the marker's ``tree`` says.

    ``bionj`` (the default): BioNJ on the marker's distances. ``ml`` (#149): IQ-TREE on the alignment, with
    ModelFinder and ultrafast bootstrap (:mod:`timegraft.mltree`); with fewer than four sequences, where there
    is no tree to search for, BioNJ. ``auto`` (#148): per genus, by the rule of :func:`route`. With
    ``ml.lengths: k2p`` (the default) the branch lengths of an ML tree and of its bootstrap trees are fitted
    again to the K2P distances of the alignment (:mod:`timegraft.edgefit`), so that crown ages are on the scale
    the crown age settings were set on. With ``ml.lengths: best`` (#220) BioNJ trees of ``ml`` and ``auto``
    get their lengths from IQ-TREE under the ModelFinder model as well, so that every genus tree is on the scale
    of the ML trees (:func:`_best_lengths`). Returns the prepared sequences, their names, the tree and what was
    built: ``method``, ``model``, ``seconds``, the ``bootstrap`` trees and, for ``auto``, the route and the
    measures it was decided on.
    """
    choice = marker_cfg.get("tree", "bionj")
    if choice not in ("bionj", "ml", "auto"):
        raise ValueError(f"the marker's tree must be bionj, ml or auto, not {choice!r}")
    method = marker_cfg["distance"]["method"]
    options = {k: v for k, v in marker_cfg["distance"].items() if k != "method"}
    extra: dict = {}
    start = time.perf_counter()  # alignment time, recorded apart from the tree's for #150
    ingroup = ingroup if ingroup is not None else {n for n, _ in items}
    if choice == "bionj":
        lengths = (marker_cfg.get("ml") or {}).get("lengths", mltree.DEFAULTS["lengths"])
        if distances.NEEDS_ALIGNMENT.get(method, False):
            prepared, _, _, checked = screened_alignment(items, marker_cfg, codes, ingroup)
            extra.update(checked)
        else:
            if lengths == "best":
                raise ValueError(f"ml.lengths: best needs aligned sequences; tree: bionj with distance {method!r} "
                                 "has none to fit lengths on")
            prepared = items
        extra["align_seconds"] = f"{time.perf_counter() - start:.2f}"
        built = _bionj(prepared, method, options, "bionj", extra)
        return _best_lengths(genus, built, mltree.settings(marker_cfg)) if lengths == "best" else built
    # screened before any tree is inferred: units the check sets aside never reach distances or IQ-TREE
    prepared, items, aligned_how, checked = screened_alignment(items, marker_cfg, codes, ingroup)
    ingroup = {n for n, _ in items if n in ingroup}
    extra.update(checked)
    extra["align_seconds"] = f"{time.perf_counter() - start:.2f}"
    if choice == "auto":
        rule = {**ROUTE_DEFAULTS, **(marker_cfg.get("route") or {})}
        measured = alignment.measures(prepared, ingroup)
        decision, reason = route(len(prepared), measured, rule)
        extra = {**extra, "route": decision, "route_reason": reason, "align": aligned_how,
                 "aln_gap_cells": f"{measured['gap_cells']:.4f}",
                 "aln_frame_breaking": f"{measured['frame_breaking']:.4f}",
                 "max_ingroup_p": f"{measured['max_p']:.4f}",
                 "divergence_flag": "yes" if measured["max_p"] > rule["max_divergence"] else ""}
        if decision == "kmer":  # alignment-free: no alignment to fit model lengths on, under any lengths
            built = _bionj(items, "kmer", {"k": int(rule["kmer_k"])}, "kmer", extra)
            built[3]["length_scale"] = "kmer: alignment-free, not refitted"
            return built
        if decision == "k2p":
            return _best_lengths(genus, _bionj(prepared, "k2p", {}, "bionj", extra), mltree.settings(marker_cfg))
    cfg = mltree.settings(marker_cfg)
    if len(prepared) < mltree.MIN_SEQUENCES:
        return _best_lengths(genus, _bionj(prepared, method if choice == "ml" else "k2p",
                                           options if choice == "ml" else {},
                                           f"bionj: fewer than {mltree.MIN_SEQUENCES} sequences", extra), cfg)
    result = mltree.ml_tree(genus, prepared, cfg)
    labels = [name for name, _ in prepared]
    method_name, model = "ml", result.model
    if result.lengths_model:  # IQ-TREE fitted the lengths of the fixed topologies under this model (#210)
        method_name = f"ml topology, {result.lengths_model} lengths"
        model = f"{result.model}; lengths {result.lengths_model}"
    if cfg["lengths"] == "k2p":
        dist = distances.matrix([seq for _, seq in prepared], method="k2p")
        try:
            edgefit.fit_lengths(result.tree, labels, dist)
            for boot in result.bootstrap:
                edgefit.fit_lengths(boot, labels, dist)
        except (np.linalg.LinAlgError, ValueError) as err:
            raise RuntimeError(f"{genus}: K2P branch lengths of the ML tree could not be fitted: {err}") from err
        method_name, model = "ml topology, k2p lengths", f"{result.model}; lengths k2p"
    scale = ("k2p" if cfg["lengths"] == "k2p" else f"{cfg['lengths']} {result.model}" if cfg["lengths"] in ("ml", "best")
             else f"model {result.lengths_model}")
    extra["length_scale"] = scale
    extra["tree_program"] = mltree.version(mltree.executable(cfg.get("executable")))
    return prepared, labels, result.tree, {"method": method_name, "model": model, "seconds": result.seconds,
                                           "bootstrap": result.bootstrap, **extra}


def route(n_sequences: int, measured: dict, rule: dict) -> tuple[str, str]:
    """The route of a genus under ``tree: auto`` (#148): ``ml``, ``k2p`` or ``kmer``, and why.

    A genus whose trimmed alignment has more gap cells than ``max_gap_cells``, or more ingroup units with a
    frame-breaking gap than ``max_frame_breaking``, takes alignment-free k-mer distances. Otherwise a genus of at
    most ``ml_max_sequences`` sequences (outgroup included) gets an ML tree, a larger one K2P and BioNJ. The
    divergence flag does not change the route; it is recorded.
    """
    if measured["gap_cells"] > rule["max_gap_cells"]:
        return "kmer", f"gap cells {measured['gap_cells']:.3f} above {rule['max_gap_cells']}"
    if measured["frame_breaking"] > rule["max_frame_breaking"]:
        return "kmer", f"frame-breaking units {measured['frame_breaking']:.3f} above {rule['max_frame_breaking']}"
    if n_sequences > rule["ml_max_sequences"]:
        return "k2p", f"{n_sequences} sequences above {rule['ml_max_sequences']}"
    return "ml", "alignment good and genus small enough"


def _bionj(prepared, method, options, how, extra):
    labels = [name for name, _ in prepared]
    start = time.perf_counter()  # the tree only, as for IQ-TREE: alignment is the same for both
    dist = distances.matrix([seq for _, seq in prepared], method=method, **options)
    unrooted = bionj(labels, dist)
    return prepared, labels, unrooted, {"method": how, "model": method, "seconds": time.perf_counter() - start,
                                        "bootstrap": [], "length_scale": method, **extra}


def _best_lengths(genus: str, built: tuple, cfg: dict) -> tuple:
    """With ``ml.lengths: best`` (#220), a BioNJ genus tree of an aligned genus with its branch lengths fitted by
    IQ-TREE on its own topology under the model of the ML search (:func:`mltree.fixed_lengths`), so that it is
    on the scale of the ML genus trees. Kept with its distance lengths otherwise; with ``best``, also with fewer
    than 3 sequences, which IQ-TREE cannot fit, and where the fit fails or does not keep the topology. Those
    are said in ``method`` and ``length_scale`` (``k2p: fewer than 3 sequences``, ``k2p: fit failed``), so that
    calibration can keep them apart (#220 review)."""
    prepared, labels, tree, info = built
    if cfg["lengths"] != "best":
        return built
    if len(prepared) < 3:
        why = f"{info['model']}: fewer than 3 sequences"
        return prepared, labels, tree, {**info, "method": f"{info['method']}; lengths {why}", "length_scale": why}
    try:
        fitted, model, seconds = mltree.fixed_lengths(genus, prepared, tree, cfg)
    except RuntimeError as err:
        log.warning("%s", err)
        why = f"{info['model']}: fit failed"
        return prepared, labels, tree, {**info, "method": f"{info['method']}; lengths {why}", "length_scale": why,
                                        "fit_error": str(err).splitlines()[0],
                                        "seconds": info["seconds"] + float(getattr(err, "seconds", 0.0))}
    return prepared, labels, fitted, {**info, "method": f"{info['method']}; best-fit lengths",
                                      "model": f"{info['model']} topology; lengths {model}",
                                      "length_scale": f"best {model}",
                                      "tree_program": mltree.version(mltree.executable(cfg.get("executable"))),
                                      "seconds": info["seconds"] + seconds}


def _seconds(built: dict, provenance: dict, key: str = "tree_seconds") -> str:
    """Time of a rebuilt genus, of the tree (``tree_seconds``) or the alignment (``align_seconds``): the first
    build and the rebuild together (#150)."""
    first = built["seconds"] if key == "tree_seconds" else float(built.get("align_seconds") or 0)
    return f"{first + float(provenance.get(key) or 0):.2f}"


def _topologies(trees, ingroup, outgroup, rooting, choose_crown, date) -> list[dict]:
    """The bootstrap trees of a genus, each rooted by the rule of the ML tree and dated at its own crown (#149).

    Each holds, as an alternative root does (``_root_trees``), its mean root-to-tip distance before dating, its
    crown age and its newick, for tree sets to draw topologies from (``genus_topologies``). Trees whose crown
    comes out at or below zero cannot be dated and are left out. Not a provenance column.
    """
    out = []
    for i, boot in enumerate(trees, start=1):
        rooted, _, _ = root_genus(boot, ingroup, outgroup, rule=rooting.get("rule", "tolerant"),
                                  fallback=rooting.get("fallback", "mad"))
        crown = choose_crown(rooted)
        if crown.age <= 0:
            continue
        distance = mean_root_to_tip(rooted)
        out.append({"tree": i, "distance": distance, "crown_age": crown.age,
                    "newick": tree_to_newick(date(rooted, crown.age))})
    return out


def rate_outliers(tree: dendropy.Tree, threshold: float = 3.5, min_units: int = 4,
                  labels: Iterable[str] | None = None) -> dict:
    """Units whose root-to-tip distance stands out within the genus (#55).

    A relative-rate check on the rooted genus tree, before dating: a unit
    much further from the root than its congeners evolves faster, or carries
    a poor sequence, a nuclear copy or a misidentification that screening did
    not catch, and stretches the crown age. The robust z-score is the distance
    from the median root-to-tip distance over 1.4826 times the median absolute
    deviation. Units above ``threshold`` (only on the long side) are listed;
    ``max_z`` is the largest score in the genus. What happens to them is up to
    the caller (``screening.rate_outlier_action`` in ``build_genus``). Genera
    with fewer than ``min_units`` units, or without spread, are not assessed.
    ``labels``, when given, restricts the check to those tips (the ingroup):
    ``root_genus`` returns the ingroup only, but the check should not depend on
    that.
    """
    keep = set(labels) if labels is not None else None
    distances = {}
    for leaf in tree.leaf_node_iter():
        if keep is not None and leaf.taxon.label not in keep:
            continue
        node, path = leaf, 0.0
        while node.parent_node is not None:
            path += node.edge.length or 0.0
            node = node.parent_node
        distances[leaf.taxon.label] = path
    if threshold <= 0 or len(distances) < min_units:
        return {"units": [], "max_z": ""}
    values = sorted(distances.values())
    median = statistics.median(values)
    mad = statistics.median(abs(v - median) for v in values) * 1.4826
    if mad <= 0:
        return {"units": [], "max_z": ""}
    z = {name: (d - median) / mad for name, d in distances.items()}
    return {"units": sorted(n for n, v in z.items() if v > threshold), "max_z": f"{max(z.values()):.2f}"}


def species_names(records: Iterable[Mapping[str, str]]) -> dict[str, set[str]]:
    """The species named among the records of each unit (``unit_id`` to names), for the barcode cap (#79).

    Only binomials count, reduced to genus and specific epithet (a subgenus in
    brackets is skipped), so that a subspecies or an author does not count as
    another species; a name whose
    second word is an open nomenclature marker (``sp.``, ``cf.``, ``aff.`` and
    the like) does not count.
    """
    out: dict[str, set[str]] = {}
    for record in records:
        words, unit = [w for w in (record.get("species") or "").split() if not w.startswith("(")], record.get("unit_id")
        if unit and len(words) >= 2 and words[1].rstrip(".").lower() not in _OPEN:
            out.setdefault(unit, set()).add(f"{words[0]} {words[1]}")
    return out


_OPEN = {"sp", "spp", "cf", "aff", "nr", "gr", "complex", "indet"}


def crown_decision(crown, basis: str = "") -> str:
    """How the crown age was decided, in words, for the provenance table (#54).

    Where the saturation factor of the plausibility test or the barcode cap
    was at its cap (#136), that is added: the genus is at or near the
    saturation plateau, and the allowance is the finite one of the cap.
    """
    text = _crown_decision(crown, basis)
    if getattr(crown, "saturation_capped", False):
        text += "; saturation factor at its cap"
    return text


def _crown_decision(crown, basis: str = "") -> str:
    tt = f"timetree[{basis}]" if basis else "timetree"
    upper = {"timetree": tt, "stem": "stem cap", "table": "table max",
             "barcodes": "barcode cap"}.get(crown.upper_source, crown.upper_source)
    if crown.source in ("table", "table_capped"):
        return "table" if crown.source == "table" else "table, capped by the stem"
    if crown.source == "timetree":
        return f"{tt} (plausible)" if crown.plausibility == "plausible" else tt
    if crown.source == "midpoint_timetree_demoted":
        return (f"{tt} implausible (ratio {crown.timetree_ratio:.1f} > {crown.ratio_allowed:.1f}): "
                f"midpoint of barcodes and {tt}")
    if crown.source == "midpoint" and crown.upper_source == "barcodes":
        how = "midpoint of barcodes and stem cap, below the barcode cap"
    elif crown.source == "midpoint":
        how = f"midpoint of barcodes and {upper}"
    elif crown.source == "midpoint_barcode_max":
        how = "midpoint of barcodes and stem cap, at the barcode cap"
    elif crown.source.endswith(("_capped", "_timetree_max", "_table_max")):
        how = f"{crown.source.split('_')[0]}, at the upper bound ({upper})"
    elif crown.source.endswith("_table_min"):
        how = f"{crown.source.split('_')[0]}, raised to the table minimum"
    else:
        how = crown.source
    if crown.plausibility == "implausible_young":
        return f"{tt} implausible, too young (ratio {crown.timetree_ratio:.2f}): not used; {how}"
    return how


def tree_length(tree: dendropy.Tree) -> float:
    """Sum of branch lengths below the root (the PD of all tips)."""
    return sum(e.length or 0.0 for e in tree.postorder_edge_iter() if e.tail_node is not None)


def _root_spread(unrooted, ingroup, outgroup, misplaced, dated, crown, chosen_split, choose_crown, date) -> dict:
    """Crown ages and within-genus PD over the other plausible roots (issue #34).

    Crown age ranges are given only for crown ages taken from the barcodes
    (``rate`` sources, including those moved to a bound); table and fraction
    ages do not depend on the root. The PD range is relative to the PD of the chosen subtree and covers
    the alternatives with all units, not the one without the misplaced units.
    Alternatives whose crown age comes out at or below zero are skipped.

    ``_root_trees`` holds the alternatives with all units, each dated at its own crown age: its mean
    root-to-tip distance before dating, its crown age and its newick, for tree sets to draw roots from (#144).
    It is not a provenance column.
    """
    info = root_uncertainty(unrooted, ingroup, outgroup, misplaced)
    crowns, pds = [crown.age], [tree_length(dated)]
    root_trees = []
    done = {chosen_split}
    for label, alt in info["trees"]:
        full = label != "without_misplaced"
        if full:
            split = _root_split(alt)
            if split in done:
                continue
            done.add(split)
        alt_crown = choose_crown(alt)
        if alt_crown.age <= 0:
            # negative BioNJ branch lengths near this root: it cannot be dated, so it is not a plausible root
            continue
        crowns.append(alt_crown.age)
        if full:
            distance = mean_root_to_tip(alt)
            alt_dated = date(alt, alt_crown.age)
            pds.append(tree_length(alt_dated))
            root_trees.append({"label": label, "distance": distance, "crown_age": alt_crown.age,
                               "newick": tree_to_newick(alt_dated)})
    rai = info["root_ambiguity"]
    by_rate = crown.source.startswith(("rate", "midpoint"))
    return {
        "root_ambiguity": "" if math.isnan(rai) else f"{rai:.4f}",
        "root_alternatives": "" if info["root_alternatives"] is None else info["root_alternatives"],
        "crown_age_min": f"{min(crowns):.4f}" if by_rate else "",
        "crown_age_max": f"{max(crowns):.4f}" if by_rate else "",
        "pd_rel_range": f"{(max(pds) - min(pds)) / pds[0]:.4f}" if pds[0] > 0 else "",
        "_root_trees": root_trees,
    }


def tree_to_newick(tree: dendropy.Tree) -> str:
    return tree.as_string(schema="newick", suppress_rooting=True, preserve_spaces=True).strip()
