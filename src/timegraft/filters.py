"""Record filters, the 'filter and extract' marker plug-in.

COI: length, ambiguity, and a reading frame free of stop codons under the
record's genetic code, which the caller resolves per record from its taxonomy
(see ``timegraft.geneticcode``). No profile HMM is used.

ITS: length and ambiguity. Extraction of ITS1/ITS2 with ITSx and chimera
checks are expected upstream, or as a separate rule.
"""

from __future__ import annotations

from timegraft import geneticcode

NUCLEOTIDES = frozenset("ACGT")

# Length within the barcode (#210): unambiguous bases, counted up to this many, so that a 658 bp barcode and a
# record of the whole COI gene (about 1,540 bp) count as equal and the whole-gene record does not win on bases
# that trimming removes anyway.
BARCODE_LENGTH_CAP = 700


def _degap(seq: str) -> str:
    return seq.replace("-", "").replace(".", "")


def ambiguous_fraction(seq: str) -> float:
    seq = _degap(seq)
    if not seq:
        return 1.0
    return sum(1 for c in seq if c not in NUCLEOTIDES) / len(seq)


def unambiguous_length(seq: str) -> int:
    """Bases that are A, C, G or T."""
    return sum(seq.upper().count(b) for b in "ACGT")


MIN_LENGTH = 500      # unambiguous bases of a barcode-compliant COI record (#210); markers.coi.filter.min_length
MAX_AMBIGUOUS = 0.01  # markers.coi.filter.max_ambiguous


def barcode_key(record_id: str, seq: str, cap: int = BARCODE_LENGTH_CAP, min_length: int = MIN_LENGTH,
                max_ambiguous: float = MAX_AMBIGUOUS) -> tuple[int, int, int, int, str]:
    """Sort key that puts the best record of a BIN first (#210): records that pass the length and ambiguity
    checks of the record filter (``min_length`` unambiguous bases, at most ``max_ambiguous`` ambiguous) before
    those that do not, so that a cap on records per BIN cannot displace a BIN's compliant records with longer
    noncompliant ones (#210 review); then the longest by unambiguous bases up to ``cap``, then the fewest
    ambiguous bases, then the fewest unambiguous bases beyond ``cap`` (a barcode before a whole-gene record,
    whose extra bases lie outside the barcode region), then the record id, so that the choice is
    deterministic. The reading-frame check is not in the key; ``data/compute/audit_cap.py`` measures what the
    cap can still lose to it."""
    bases = _degap(seq)
    n = unambiguous_length(bases)
    fails = n < min_length or not bases or (len(bases) - n) / len(bases) > max_ambiguous
    return (int(fails), -min(n, cap), len(bases) - n, max(n - cap, 0), record_id)


def has_open_frame(seq: str, genetic_code: int = 5) -> bool:
    """True if any of the three forward frames has no stop codon."""
    return geneticcode.has_open_frame(seq, genetic_code)


COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def check_coi(seq: str, min_length: int = 200, max_ambiguous: float = 0.01, genetic_code: int = 5, **_) -> str | None:
    """Return None if the record passes, otherwise the reason for rejection.

    ``min_length`` counts unambiguous bases (A, C, G, T), as the #210 audit and the cap's key do; the ambiguous
    bases are held to ``max_ambiguous`` apart. A record with no open frame on its forward strand but one on its reverse complement is
    ``reverse_complement`` rather than ``stop_codon`` (#210); the record filter can turn it round instead
    (``orient: flip``).
    """
    if unambiguous_length(_degap(seq)) < min_length:  # A, C, G and T, as the audit of #210 counted
        return "too_short"
    if ambiguous_fraction(seq) > max_ambiguous:
        return "too_ambiguous"
    if not has_open_frame(seq, genetic_code):
        if has_open_frame(reverse_complement(_degap(seq)), genetic_code):
            return "reverse_complement"
        return "stop_codon"
    return None


def check_its(seq: str, min_length: int = 100, max_ambiguous: float = 0.01, **_) -> str | None:
    if len(_degap(seq)) < min_length:
        return "too_short"
    if ambiguous_fraction(seq) > max_ambiguous:
        return "too_ambiguous"
    return None


CHECKS = {"coi": check_coi, "its": check_its}

# Markers whose check takes a genetic code, resolved per record.
USES_GENETIC_CODE = frozenset({"coi"})


def get_check(marker: str):
    try:
        return CHECKS[marker]
    except KeyError:
        raise ValueError(f"no filter for marker {marker!r}; choose from {sorted(CHECKS)}")
