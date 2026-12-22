"""Clean-arm parity of the Gate 1 harness with the workflow (#226): do downstream.py's outputs equal those of a
full workflow run on the same units and backbone?

    python parity.py WORKFLOW_OUT HARNESS_OUT [REPORT.tsv] [--shards N]

Byte for byte: grafted.tre, timegraft.tre, units_placed.tsv and, per shard, subtrees/roots_*, topologies_* and
set_aside_*. Row for row, apart from the run times (columns ending in _seconds): provenance.tsv and
subtrees/shard_*. Every one of these is required: a file missing on either side, or on both, fails. The shards
of the two sides (every kind of per-shard table) must be the same set, and with ``--shards N`` exactly 0 to N-1
(the run's n_shards). Prints one line per check and a verdict, writes them to REPORT.tsv if given, and exits 1
on any failure. For a table that differs, the first differing genera and columns are named.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

BYTES = ("grafted.tre", "timegraft.tre", "units_placed.tsv")
SHARD_BYTES = ("roots", "topologies", "set_aside")
SHARD_ROWS = ("shard",)
SHARD_FILE = re.compile(r"^(roots|topologies|set_aside|shard)_(\d+)\.tsv$")


def _rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _missing(a, b):
    sides = [side for side, path in (("workflow", a), ("harness", b)) if not path.exists()]
    return f"missing in {' and '.join(sides)}" if sides else None


def same_bytes(a, b):
    return _missing(a, b) or ("identical" if a.read_bytes() == b.read_bytes() else "differs")


def same_rows(a, b):
    missing = _missing(a, b)
    if missing:
        return missing
    with open(a) as fa, open(b) as fb:
        if fa.readline() != fb.readline():
            return "differs: header"
    rows_a, rows_b = _rows(a), _rows(b)
    if len(rows_a) != len(rows_b):
        return f"differs: {len(rows_a)} rows vs {len(rows_b)}"
    found = []
    for x, y in zip(rows_a, rows_b):
        cols = [k for k in x if not k.endswith("_seconds") and x[k] != y.get(k)]
        if cols:
            found.append(f"{x.get('genus', '?')}:{','.join(cols)}")
    if found:
        return f"differs: {len(found)} rows ({'; '.join(found[:5])})"
    return f"identical apart from run times ({len(rows_a)} rows)"


def shard_inventory(out):
    """{kind: set of shard numbers} of the per-shard tables in OUT/subtrees."""
    found = {kind: set() for kind in SHARD_BYTES + SHARD_ROWS}
    for path in (Path(out) / "subtrees").glob("*.tsv"):
        match = SHARD_FILE.match(path.name)
        if match:
            found[match.group(1)].add(int(match.group(2)))
    return found


def main(workflow, harness, report=None, shards=None):
    workflow, harness = Path(workflow), Path(harness)
    lines = [(name, same_bytes(workflow / name, harness / name)) for name in BYTES]
    lines.append(("provenance.tsv", same_rows(workflow / "provenance.tsv", harness / "provenance.tsv")))
    inv_w, inv_h = shard_inventory(workflow), shard_inventory(harness)
    every = set().union(*inv_w.values(), *inv_h.values())
    expected = set(range(shards)) if shards is not None else every
    problems = []
    if not every:
        problems.append("no per-shard tables on either side")
    if shards is not None and every != expected:
        problems.append(f"shards {sorted(every)} found, 0 to {shards - 1} expected")
    for kind in SHARD_BYTES + SHARD_ROWS:
        for side, inv in (("workflow", inv_w), ("harness", inv_h)):
            if inv[kind] != expected:
                problems.append(f"{side} {kind}_*: {sorted(inv[kind])}")
    lines.append(("shard inventory", "; ".join(problems) if problems else f"same on both sides ({len(expected)} shards)"))
    for i in sorted(expected | every):
        for kind in SHARD_BYTES:
            name = f"subtrees/{kind}_{i}.tsv"
            lines.append((name, same_bytes(workflow / name, harness / name)))
        name = f"subtrees/shard_{i}.tsv"
        lines.append((name, same_rows(workflow / name, harness / name)))
    ok = all(r.startswith("identical") or r.startswith("same on both sides") for _, r in lines)
    lines.append(("verdict", f"parity ({len(expected)} shards)" if ok else "NO parity"))
    text = "".join(f"{name}\t{result}\n" for name, result in lines)
    sys.stdout.write(text)
    if report:
        Path(report).write_text("file\tresult\n" + text)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("workflow")
    ap.add_argument("harness")
    ap.add_argument("report", nargs="?")
    ap.add_argument("--shards", type=int, help="the run's n_shards: shards 0 to N-1 must be there on both sides")
    args = ap.parse_args()
    sys.exit(main(args.workflow, args.harness, args.report, args.shards))
