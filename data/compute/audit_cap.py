"""What the cap per BIN can still lose to the record filter (#210 review).

``timegraft.bcdm --max-per-unit N`` keeps a BIN's best N records before the record filter runs. Records that fail
the length or ambiguity checks rank after every record that passes them, but the reading-frame check
(``stop_codon``, ``reverse_complement``) needs the genetic code and is not in the ranking. A BIN can therefore
lose all its records to the filter only if it had at least N records before the filter, all N were rejected,
and it held a compliant record beyond them. This counts the BINs that reached the cap and kept no record: an
upper bound on that loss.

    PYTHONPATH=src python data/compute/audit_cap.py RECORDS.tsv FILTERED.tsv REJECTED.tsv N OUT.tsv

RECORDS.tsv is the capped extraction, FILTERED.tsv and REJECTED.tsv the record filter's output for it
(``units/filtered.tsv``, ``units/rejected.tsv``). Writes per scope (all BINs, BINs at the cap) the BINs, those
with no record kept, and those again by the reasons of their rejected records.
"""

from __future__ import annotations

import sys
from collections import Counter, defaultdict

from timegraft.seqio import read_tsv, write_tsv


def audit(records, kept, rejected, cap: int) -> list[dict]:
    size = Counter(r["unit_id"] for r in records)
    kept_units = {r["unit_id"] for r in kept}
    reasons: dict[str, set[str]] = defaultdict(set)
    for r in rejected:
        reasons[r["unit_id"]].add(r["reason"])
    rows = []
    for scope, units in (("all", set(size)), ("at_cap", {u for u, n in size.items() if n >= cap})):
        lost = sorted(u for u in units if u not in kept_units)
        by_reason = Counter("+".join(sorted(reasons[u])) or "none" for u in lost)
        rows.append({"scope": scope, "cap": cap, "units": len(units), "units_without_kept_record": len(lost),
                     "reasons": ";".join(f"{k}:{v}" for k, v in sorted(by_reason.items()))})
    return rows


def main(argv=None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 5:
        sys.exit(__doc__)
    records, filtered, rejected, cap, out = args
    rows = audit(read_tsv(records), read_tsv(filtered), read_tsv(rejected), int(cap))
    write_tsv(out, rows, ["scope", "cap", "units", "units_without_kept_record", "reasons"])
    for row in rows:
        print("\t".join(str(row[k]) for k in ("scope", "cap", "units", "units_without_kept_record", "reasons")))


if __name__ == "__main__":
    main()
