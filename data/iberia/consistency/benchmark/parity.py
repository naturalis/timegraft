"""Clean-arm parity of the Gate 1 harness with the workflow (#226): do downstream.py's outputs equal those of a
full workflow run on the same units and backbone?

    python parity.py WORKFLOW_OUT HARNESS_OUT [REPORT.tsv]

Byte for byte: grafted.tre, timegraft.tre, units_placed.tsv and, per shard, subtrees/roots_*, topologies_* and
set_aside_*. Row for row, apart from the run times (columns ending in _seconds): provenance.tsv and
subtrees/shard_*. Prints one line per file and a verdict, writes them to REPORT.tsv if given, and exits 1 on any
difference. For a table that differs, the first differing genera and columns are named.
"""
import csv
import sys
from pathlib import Path

BYTES = ("grafted.tre", "timegraft.tre", "units_placed.tsv")
SHARD_BYTES = ("roots_{}.tsv", "topologies_{}.tsv", "set_aside_{}.tsv")


def _rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def same_bytes(a, b):
    if not a.exists() or not b.exists():
        return "missing" if a.exists() != b.exists() else "absent in both"
    return "identical" if a.read_bytes() == b.read_bytes() else "differs"


def same_rows(a, b):
    if not a.exists() or not b.exists():
        return "missing" if a.exists() != b.exists() else "absent in both"
    rows_a, rows_b = _rows(a), _rows(b)
    with open(a) as fa, open(b) as fb:
        if fa.readline() != fb.readline():
            return "differs: header"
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


def main(workflow, harness, report=None):
    workflow, harness = Path(workflow), Path(harness)
    lines = [(name, same_bytes(workflow / name, harness / name)) for name in BYTES]
    lines.append(("provenance.tsv", same_rows(workflow / "provenance.tsv", harness / "provenance.tsv")))
    shards = sorted(int(p.stem.split("_")[1]) for p in (workflow / "subtrees").glob("shard_*.tsv"))
    for i in shards:
        for pattern in SHARD_BYTES:
            name = "subtrees/" + pattern.format(i)
            lines.append((name, same_bytes(workflow / name, harness / name)))
        name = f"subtrees/shard_{i}.tsv"
        lines.append((name, same_rows(workflow / name, harness / name)))
    ok = bool(shards) and all(r.startswith("identical") or r == "absent in both" for _, r in lines)
    lines.append(("verdict", f"parity ({len(shards)} shards)" if ok else "NO parity"))
    text = "".join(f"{name}\t{result}\n" for name, result in lines)
    sys.stdout.write(text)
    if report:
        Path(report).write_text("file\tresult\n" + text)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
