"""Known-answer test of #199, step 1: take the resolution away from a random fifth of the supported backbone nodes.

    python collapse.py --backbone A0/backbone --synth labelled_supertree.tre --out WORK [--seeds 10] [--share 0.2]

Writes ``WORK/seed_<s>/labelled_supertree.tre``, the synthesis without the nodes drawn, and ``collapsed.tsv``, the
nodes drawn and the node each now falls to. The workflow's own script then builds the backbone from that synthesis,
without the option and with each value (``run_known_199.sh``), so that everything after the synthesis is as in a run.

A backbone node stands for a node of the synthesis, and the clade of its genera would survive in the nodes between it
and its parent in the backbone. These go with it. Eligible is every internal node below the root that at least one
published phylogeny supports, unless a genus of the run is itself a node to be removed.
"""

from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "src"))

from timegraft.otol_static import SynthTree  # noqa: E402
from timegraft.seqio import read_tsv, write_tsv  # noqa: E402

COLUMNS = ("node", "falls_to", "synth_node", "supported_by", "n_removed")


def eligible(rows: list[dict], genera: list[dict], synth: SynthTree) -> dict[str, list[int]]:
    """The nodes of the backbone that can be collapsed, with the nodes of the synthesis that go with each."""
    place = {r["node"]: synth.index[r["synth_node"]] for r in rows if r["synth_node"]}
    kept = {synth.index[r["anchor_node"]] for r in genera if r["status"] == "in_synthesis"}
    out = {}
    for r in rows:
        if r["node"] not in place or r["parent"] not in place or int(r["synth_supported_by"] or 0) < 1:
            continue
        path, node, top = [], place[r["node"]], place[r["parent"]]
        while node != top:
            if node < 0:
                raise ValueError(f"{r['node']}: its parent in the backbone is not above it in the synthesis")
            path.append(node)
            node = int(synth.parent[node])
        if path and not kept.intersection(path):
            out[r["node"]] = path
    return out


def without(text: str, removed: set[int]) -> str:
    """The Newick ``text`` with the internal nodes ``removed`` (numbered as in ``SynthTree``) replaced by
    their children."""
    out, stack, last_closed, number = [], [], -1, 0
    for match in SynthTree.TOKEN.finditer(text):
        token = match.group(0)
        if token == "(":
            stack.append(number)
            if number not in removed:
                out.append(token)
            number += 1
            last_closed = -1
        elif token == ")":
            last_closed = stack.pop()
            if last_closed not in removed:
                out.append(token)
        elif token in ",;":
            last_closed = -1
            out.append(token)
        elif last_closed >= 0:
            if last_closed not in removed:
                out.append(token)
            last_closed = -1
        else:
            number += 1
            out.append(token)
    return "".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--backbone", type=Path, required=True, help="folder backbone/ of A0")
    ap.add_argument("--synth", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--share", type=float, default=0.2)
    args = ap.parse_args()
    rows, synth = read_tsv(args.backbone / "node_ages.tsv"), SynthTree(args.synth)
    parent = {r["node"]: r for r in rows}
    nodes = eligible(rows, read_tsv(args.backbone / "genera.tsv"), synth)
    n = round(args.share * len(nodes))
    if n < 1:
        raise SystemExit(f"only {len(nodes)} nodes can be collapsed")
    text = args.synth.read_text().strip()
    for seed in range(1, args.seeds + 1):
        drawn = set(random.Random(seed).sample(sorted(nodes, key=lambda x: int(x[1:])), n))
        table = []
        for r in rows:
            if r["node"] in drawn:
                top = r["parent"]
                while top in drawn:
                    top = parent[top]["parent"]
                table.append({"node": r["node"], "falls_to": top, "synth_node": r["synth_node"],
                              "supported_by": r["synth_supported_by"], "n_removed": len(nodes[r["node"]])})
        folder = args.out / f"seed_{seed:02d}"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "labelled_supertree.tre").write_text(without(text, {m for d in drawn for m in nodes[d]}) + "\n")
        write_tsv(folder / "collapsed.tsv", table, COLUMNS)
    print(f"{len(nodes)} of {len(rows) - 1} nodes below the root can be collapsed; {n} drawn with each of "
          f"{args.seeds} seeds")


if __name__ == "__main__":
    main()
