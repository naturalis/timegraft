"""Gate 1, metric 1: the pass rule (#147).

    python compare_gate.py REFERENCE NEW

REFERENCE is ``results_108/gate/metrics.tsv``, NEW the ``metrics.tsv`` that ``evaluate.py --version 3`` wrote for
the frozen code. Every must metric that passed in REFERENCE must be in NEW, as a must metric, and pass again; none
may be missing, "not run" or reported only. A metric that is new in NEW is listed but does not decide. Exits 0 when
the rule holds, 1 when it does not, and 2 when a file is unreadable or has no metrics.
"""

import csv
import sys


def read(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or not {"metric", "status"} <= set(rows[0]):
        raise ValueError(f"{path}: no metric and status columns")
    out = {}
    for r in rows:
        if r["metric"] in out:
            raise ValueError(f"{path}: metric {r['metric']} twice")
        out[r["metric"]] = r
    return out


def main(argv):
    if len(argv) != 3:
        print(__doc__)
        return 2
    try:
        ref, new = read(argv[1]), read(argv[2])
    except (OSError, ValueError) as e:
        print(f"unreadable: {e}")
        return 2
    passed = [m for m, r in ref.items() if r["status"] == "pass"]
    if not passed:
        print(f"{argv[1]}: no must metric passed; nothing to compare")
        return 2
    bad = []
    for m in passed:
        status = new[m]["status"] if m in new else "missing"
        line = f"{m}\t{status}\t{new[m].get('default', '') if m in new else ''}"
        print(line)
        if status != "pass":
            bad.append(f"{m} ({status})")
    extra = sorted(set(new) - set(ref))
    if extra:
        print(f"new in this run, not deciding: {', '.join(extra)}")
    print(f"{len(passed) - len(bad)} of {len(passed)} must metrics that passed in the reference pass again")
    if bad:
        print(f"metric 1: FAIL ({', '.join(bad)})")
        return 1
    print("metric 1: pass")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
