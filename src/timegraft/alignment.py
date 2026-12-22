"""Genus alignments for coding markers: codon-aware alignment, end trimming and quality measures (#148).

MAFFT on nucleotides places gaps without regard to codons. On the Iberian reference run 12% of ingroup COI units
had an internal gap whose length is not a multiple of 3, although none has a stop codon in its best frame: the
gaps are the aligner's, not the sequences'. A codon-aware alignment translates every sequence in its best frame,
aligns the proteins and puts the codons back, so gaps fall between codons. Short fragments are added to the
alignment of the longer sequences afterwards (MAFFT ``--addfragments``), as aligning them all together can
spread a fragment over the alignment.

Records of the whole COI gene (about 1,540 bp) next to barcodes (658 bp) make alignments about twice as long as
the barcode and half gaps. :func:`trim` cuts off leading and trailing columns that fewer than half the sequences
cover. Where every sequence is longer than the barcode, the cover says nothing about where the barcode is: the
alignment is then cut to the columns that reference barcodes take when added to it (:func:`reference_span`,
#221).
"""

from __future__ import annotations

import functools
import re
import shutil
import statistics
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from .geneticcode import best_frame, translate
from .seqio import read_fasta, write_fasta

# COI-5P barcodes (BOLD, 658 or 652 bp) of three insect orders and a fish, from the records of the calibration
# groups of #83 (data/calibration/records_*.tsv.gz): the reference for the barcode region (#221)
COI_BARCODES = Path(__file__).parent / "data" / "coi_barcode_references.fasta"
REFERENCES = {"coi": COI_BARCODES}

# codes tried per sequence, the first with the fewest stops in its best frame wins: invertebrate,
# vertebrate and echinoderm mitochondrial; they differ in which codons are stops, not in the frame
CODES = (5, 2, 9)
GAP_RUN = re.compile(r"-+")
NUC = {"A": 0, "C": 1, "G": 2, "T": 3}


def trim(items: list[tuple[str, str]], min_cover: float = 0.5, max_length: int = 0,
         reference: list[tuple[str, str]] | None = None) -> list[tuple[str, str]]:
    """Cut leading and trailing columns that fewer than ``min_cover`` of the sequences cover.

    Columns are cut only at the ends, and in whole codons when the alignment's length is a multiple of 3, so a
    codon alignment stays in frame. ``min_cover`` 0 leaves the alignment as it is. With ``max_length``, the
    cover is counted over the sequences of at most that many bases only (where there are any), so that records
    of a longer region (whole-gene COI next to barcodes) are cut to the region of the others however many of
    them there are (#210). Where there are none, and ``reference`` sequences are given, the alignment is first
    cut to the columns they take (:func:`reference_span`) and the cover is then counted over all sequences
    within them (#221); without a reference, or where the reference cannot be placed, over all sequences.
    """
    return trim_with_reference(items, min_cover, max_length, reference)[0]


def trim_with_reference(items: list[tuple[str, str]], min_cover: float = 0.5, max_length: int = 0,
                        reference: list[tuple[str, str]] | None = None) -> tuple[list[tuple[str, str]], str]:
    """:func:`trim`, and what the reference did: ``cut`` (the alignment was cut to its columns), ``not cut:
    REASON`` (it was needed but not placed well enough, :func:`reference_span`; the cover is then counted over all
    sequences, as without a reference) or empty (not needed, or none given)."""
    if not items or min_cover <= 0:
        return items, ""
    cols = np.array([list(s) for _, s in items])
    present = cols != "-"
    cut = ""
    if max_length:
        short = present.sum(axis=1) <= max_length
        if short.any():
            present = present[short]
        elif reference:
            span, reason = reference_span(items, reference, max_length // 2)
            if span is None:
                cut = f"not cut: {reason}"
            else:
                items = [(name, seq[span[0]:span[1]]) for name, seq in items]
                cols, present, cut = cols[:, span[0]:span[1]], present[:, span[0]:span[1]], "cut"
    cover = present.mean(axis=0)
    ok = np.flatnonzero(cover >= min_cover)
    if ok.size == 0:
        return items, cut
    start, end = int(ok[0]), int(ok[-1]) + 1
    if cols.shape[1] % 3 == 0:
        start, end = start - start % 3, end + (-end) % 3
    return [(name, seq[start:end]) for name, seq in items], cut


# a reference counts as placed when MAFFT kept this share of its bases; at least this many placed references must
# agree on both ends, to within this many columns of their median, for the span to be used (#221 review)
MIN_REFERENCE_COVER = 0.8
MIN_AGREEING_REFERENCES = 3
MAX_REFERENCE_SPREAD = 30


def reference_span(items: list[tuple[str, str]], reference: list[tuple[str, str]], min_columns: int = 0
                   ) -> tuple[tuple[int, int] | None, str]:
    """The columns of an alignment that reference sequences (barcodes) take when added to it (#221), and why
    there are none if there are none.

    The references are added with MAFFT (``--add --keeplength``, so the alignment's columns stay as they are).
    A reference is placed if MAFFT kept at least ``MIN_REFERENCE_COVER`` of its bases. The placed references
    whose first and last columns both lie within ``MAX_REFERENCE_SPREAD`` columns of the medians over all placed
    ones agree; with at least ``MIN_AGREEING_REFERENCES`` of them (all of them, where fewer are given), the span
    runs from the median of their first columns to the median of their last, widened to whole codons when the
    alignment's length is a multiple of 3. A single, partial or discordant placement thus never sets the cut.
    Returns ``(None, reason)`` where MAFFT fails, too few references agree, or the span is shorter than
    ``min_columns`` (half the barcode, say): the caller then keeps the alignment and records the reason.
    """
    length = len(items[0][1])
    names = [f"tg_reference_{i}" for i in range(len(reference))]
    try:
        added = _mafft(["--keeplength"], items, list(zip(names, (s for _, s in reference))), add="--add")
    except (RuntimeError, subprocess.CalledProcessError):
        return None, "MAFFT failed"
    spans = []
    for name, (_, seq) in zip(names, reference):
        placed = added.get(name, "")
        covered = [i for i, c in enumerate(placed) if c != "-"]
        if covered and len(covered) >= MIN_REFERENCE_COVER * len(seq.replace("-", "")):
            spans.append((covered[0], covered[-1] + 1))
    needed = min(MIN_AGREEING_REFERENCES, len(reference))
    if len(spans) < needed:
        return None, f"{len(spans)} of {len(reference)} placed"
    mid_start = statistics.median(a for a, _ in spans)
    mid_end = statistics.median(b for _, b in spans)
    agree = [(a, b) for a, b in spans
             if abs(a - mid_start) <= MAX_REFERENCE_SPREAD and abs(b - mid_end) <= MAX_REFERENCE_SPREAD]
    if len(agree) < needed:
        return None, f"{len(agree)} of {len(reference)} agree"
    start = int(statistics.median_low(a for a, _ in agree))
    end = int(statistics.median_high(b for _, b in agree))
    if length % 3 == 0:
        start, end = start - start % 3, min(length, end + (-end) % 3)
    if end - start < max(min_columns, 1):
        return None, f"span of {end - start} columns"
    return (start, end), ""


@functools.lru_cache(maxsize=8)
def _read_references(path: str) -> tuple[tuple[str, str], ...]:
    return tuple(read_fasta(path))


def references(name: str) -> list[tuple[str, str]]:
    """The reference sequences named in a marker's ``trim_reference``: a shipped set (``coi``) or a FASTA path;
    none for an empty name."""
    if not name:
        return []
    return list(_read_references(str(REFERENCES.get(name, name))))


def _mafft(args: list[str], items: list[tuple[str, str]], extra: list[tuple[str, str]] | None = None,
           add: str = "--addfragments") -> dict[str, str]:
    """MAFFT on ``items``; ``extra`` sequences are added to their alignment with ``add`` (``--addfragments``,
    or ``--add`` for whole sequences)."""
    if shutil.which("mafft") is None:
        raise RuntimeError("mafft not found on PATH")
    with tempfile.TemporaryDirectory() as tmp:
        main = Path(tmp) / "main.fasta"
        write_fasta(main, items)
        command = ["mafft", *args, "--quiet"]
        if extra:
            frag = Path(tmp) / "fragments.fasta"
            write_fasta(frag, extra)
            command += [add, str(frag)]
        result = subprocess.run(command + [str(main)], check=True, capture_output=True, text=True)
        out = Path(tmp) / "out.fasta"
        out.write_text(result.stdout)
        return {name: seq.upper() for name, seq in read_fasta(out)}


def _open_frames(seq: str, code: int | None = None) -> list[int]:
    """Forward frames without a stop codon under ``code``, the unit's genetic code as the record filter resolved
    it, or, where it is not known, under at least one of :data:`CODES`."""
    codes = (code,) if code else CODES
    return [f for f in range(3) if any(best_frame(seq[f:], c)[0] == 0 and best_frame(seq[f:], c)[1] == 0
                                       for c in codes)]


def _phase_frames(items: list[tuple[str, str]], nt_aligned: list[tuple[str, str]],
                  codes: list[int | None]) -> tuple[list[int | None], str]:
    """The reading frame of each sequence, chosen to agree with the nucleotide alignment, and why it may fail.

    A mitochondrial code with few stops (TAA and TAG only) can leave two frames of a barcode open, so the open
    frame alone does not identify the frame. In the nucleotide alignment the first base of every codon should fall
    in the same column phase; the phase is taken from the sequences with a single open frame, and every sequence
    is then read in the open frame whose codon starts fall most often in that phase. Returns the frames and ``""``,
    or ``None`` frames and the reason: ``no open frame`` (a sequence has none under its code) or ``no phase
    evidence`` (no sequence has a single open frame, so the phase would be a guess).
    """
    columns = [[j for j, ch in enumerate(aligned) if ch != "-"] for _, aligned in nt_aligned]
    opens = [_open_frames(seq.replace("-", "").upper(), code) for (_, seq), code in zip(items, codes)]
    if any(not frames for frames in opens):
        return [None] * len(items), "no open frame"
    votes = np.zeros(3)
    for cols, frames in zip(columns, opens):
        if len(frames) == 1:
            for j in cols[frames[0]::3]:
                votes[j % 3] += 1
    if votes.sum() == 0:
        return [None] * len(items), "no phase evidence"
    phase = int(votes.argmax())
    return [max(frames, key=lambda f: sum(j % 3 == phase for j in cols[f::3]))
            for cols, frames in zip(columns, opens)], ""


def codon_align(items: list[tuple[str, str]], nt_aligned: list[tuple[str, str]],
                codes: list[int | None] | None = None,
                fragment_share: float = 0.8) -> tuple[list[tuple[str, str]] | None, str]:
    """A codon-aware alignment of ``items`` (name, nucleotide sequence), and ``""``; or ``None`` and the reason.

    ``nt_aligned`` is a nucleotide alignment of the same sequences in the same order; it decides each
    sequence's frame (:func:`_phase_frames`). ``codes`` are the sequences' genetic codes as the record filter
    resolved them (``None`` where unknown, and then any of :data:`CODES`); each sequence is read and translated
    under its own. Where a sequence has no open frame, or no sequence fixes the phase, the caller should keep the
    nucleotide alignment. Proteins of at least ``fragment_share`` of the median length are aligned together;
    shorter ones are added to that alignment as fragments. Codons are put back in place of the residues, ``---``
    in place of gaps; the bases before the frame and an incomplete last codon are dropped.
    """
    codes = list(codes) if codes is not None else [None] * len(items)
    frames, reason = _phase_frames(items, nt_aligned, codes)
    if reason:
        return None, reason
    prots, codons = [], []
    for i, ((_, seq), frame, code) in enumerate(zip(items, frames, codes)):
        seq = seq.replace("-", "").upper()
        cod = [seq[j:j + 3] for j in range(frame, len(seq) - 2, 3)]
        # without a known code, 5: its only stops, TAA and TAG, are absent from an open frame under any of CODES
        prots.append((f"s{i}", translate(seq, code or 5, frame).replace("*", "X")))
        codons.append(cod)
    if len(prots) == 1:
        return [(items[0][0], "".join(codons[0]))], ""
    median = statistics.median(len(p) for _, p in prots)
    long = [p for p in prots if len(p[1]) >= fragment_share * median]
    short = [p for p in prots if len(p[1]) < fragment_share * median]
    if len(long) < 2:  # nothing to add fragments to
        long, short = prots, []
    aligned = _mafft(["--auto", "--amino"], long)
    if short:  # --addfragments adds to an existing alignment
        aligned = _mafft(["--auto", "--amino"], [(n, aligned[n]) for n, _ in long], short)
    out = []
    for i, (name, _) in enumerate(items):
        it = iter(codons[i])
        out.append((name, "".join("---" if c == "-" else next(it) for c in aligned[f"s{i}"])))
    return out, ""


def measures(items: list[tuple[str, str]], ingroup: set[str] | frozenset[str]) -> dict[str, float]:
    """Quality of an alignment: ``gap_cells`` (share of gap cells), ``frame_breaking`` (share of ingroup
    sequences with an internal gap whose length is not a multiple of 3) and ``max_p`` (largest p-distance
    between two ingroup sequences over at least 100 shared sites)."""
    if not items:
        return {"gap_cells": 0.0, "frame_breaking": 0.0, "max_p": 0.0}
    length = len(items[0][1])
    gap_cells = sum(s.count("-") for _, s in items) / (len(items) * length) if length else 0.0
    ing = [s for n, s in items if n in ingroup]
    breaking = sum(any(len(r) % 3 for r in GAP_RUN.findall(s.strip("-"))) for s in ing)
    max_p = 0.0
    if len(ing) > 1:
        arr = np.full((len(ing), length), -1, dtype=np.int8)
        for i, s in enumerate(ing):
            for j, ch in enumerate(s):
                arr[i, j] = NUC.get(ch, -1)
        valid = arr >= 0
        for i in range(len(ing) - 1):
            both = valid[i] & valid[i + 1:]
            sites = both.sum(axis=1)
            diff = (both & (arr[i] != arr[i + 1:])).sum(axis=1)
            p = np.where(sites >= 100, diff / np.maximum(sites, 1), 0.0)
            max_p = max(max_p, float(p.max()))
    return {"gap_cells": gap_cells, "frame_breaking": breaking / len(ing) if ing else 0.0, "max_p": max_p}


def without_common_sites(items: list[tuple[str, str]], ingroup: set[str] | frozenset[str]) -> dict[str, str]:
    """The units to leave out so that no two sequences of ``items`` share zero sites (#210 review).

    K2P has no distance for a pair without a site that both have as A, C, G or T, and the likelihood of such a
    pair says nothing about how far apart they are. :func:`overlap_check` screens on the median overlap of
    each ingroup unit, which leaves such pairs possible. The policy, applied until no such pair is left: an
    outgroup unit sharing no site with some other sequence leaves first (``outgroup_no_common_site``); then,
    of an ingroup pair, the unit with fewer sites, ties broken by name (``no_common_site``). Returns unit and
    reason; empty when every pair shares a site.
    """
    names = [n for n, _ in items]
    m = np.array([[c in NUC for c in s] for _, s in items], dtype=np.int32).reshape(len(items), -1)
    shared = m @ m.T
    sites = m.sum(axis=1)
    alive = np.ones(len(items), dtype=bool)
    out: dict[str, str] = {}
    is_in = np.array([n in ingroup for n in names])
    while True:
        bad = (shared == 0) & alive[:, None] & alive[None, :]
        np.fill_diagonal(bad, False)
        counts = bad.sum(axis=1)
        if not counts.any():
            return out
        # outgroup first, then most zero pairs, then fewest sites, then name
        order = sorted((i for i in np.flatnonzero(counts)),
                       key=lambda i: (bool(is_in[i]), -int(counts[i]), int(sites[i]), names[i]))
        i = order[0]
        alive[i] = False
        out[names[i]] = "no_common_site" if is_in[i] else "outgroup_no_common_site"


def overlap_check(items: list[tuple[str, str]], ingroup: set[str] | frozenset[str], min_overlap: int = 300,
                  max_columns: int | None = None) -> dict:
    """Whether the ingroup sequences of a trimmed alignment overlap (#210).

    Two sequences of one marker region should share most of their sites. Mini-barcodes from opposite ends of
    the COI barcode region share none, and K2P has no distance for them. ``no_overlap`` lists the ingroup units
    whose median number of sites shared with the other ingroup units (both A, C, G or T) is below
    ``min_overlap``. An alignment longer than ``max_columns`` (``too_long``) points to fragments the aligner
    staggered instead of stacking them; ``staggered`` then lists the ingroup units with fewer than
    ``min_overlap`` sites in the main block, the columns that at least half of all sequences cover. Also
    returns ``columns`` and ``min_pair_overlap``, the fewest sites any two ingroup units share.
    """
    columns = len(items[0][1]) if items else 0
    ing = [(n, s) for n, s in items if n in ingroup]
    out = {"columns": columns, "min_pair_overlap": None, "no_overlap": [], "too_long": False, "staggered": []}
    if len(ing) < 2:
        return out
    m = np.array([[c in NUC for c in s] for _, s in ing], dtype=np.int32)
    shared = m @ m.T
    n = len(ing)
    upper = shared[np.triu_indices(n, 1)]
    out["min_pair_overlap"] = int(upper.min())
    off = ~np.eye(n, dtype=bool)
    medians = [float(np.median(shared[i][off[i]])) for i in range(n)]
    out["no_overlap"] = [name for (name, _), med in zip(ing, medians) if med < min_overlap]
    if max_columns and columns > max_columns:
        out["too_long"] = True
        cover = np.array([[c != "-" for c in s] for _, s in items]).mean(axis=0)
        core = cover >= 0.5
        out["staggered"] = [name for (name, _), row in zip(ing, m) if int(row[core].sum()) < min_overlap
                            and name not in out["no_overlap"]]
    return out
