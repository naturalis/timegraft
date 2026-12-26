"""Known-answer test of #199, step 2: are the backbones with the option closer to the uncollapsed one?

``run_known.py 199 judge`` calls :func:`score_all`, which judges rule 5 of ``GATE.md`` for each value and writes
``known_199_seeds.tsv`` and ``known_199.tsv``.

Four backbones are compared per seed and value: the true one and the one with the collapsed synthesis, each without
the option and with it. The true one with the option is the control. A node it has too resolves a polytomy that was
there before anything was collapsed, so the truth cannot tell whether it is right; it is counted as ``elsewhere``,
also where that polytomy is one that a collapsed clade fell to. Every other node the option adds is there because
something was collapsed. It is tested against all clades of the true backbone, whichever node it hangs from and
however little of a collapsed clade it holds.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from statistics import median

import dendropy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "src"))

from timegraft.backbone import names_in_table  # noqa: E402
from timegraft.otol_static import Taxonomy, lineage  # noqa: E402
from timegraft.polytomies import MODES, _usable  # noqa: E402
from timegraft.seqio import read_tsv, write_tsv  # noqa: E402

SEEDS, BETTER, COMPATIBLE = 10, 0.8, 0.9
ARMS = MODES  # off first
COUNTS = ("collapsed", "collapsed_taxa", "recovered", "recovered_taxa", "created", "compatible", "contradicted",
          "created_away", "created_elsewhere", "survived", "off_mismatches")
SEED_COLUMNS = ("mode", "seed", "affected_genera", "genera_new_parent", "error_off", "error_on", "better", *COUNTS)
COLUMNS = ("mode", "seeds", "seeds_better", "share_compatible", *COUNTS, "verdict")


class Backbone:
    """A built backbone: the clade of every node by its name in node_ages.tsv, and stem and parent per genus."""

    def __init__(self, folder: Path):
        tree = dendropy.Tree.get(path=folder / "backbone.tre", schema="newick", rooting="force-rooted",
                                 preserve_underscores=True)
        rows = {r["node"]: r for r in read_tsv(folder / "node_ages.tsv")}
        try:
            name = names_in_table(tree, rows)
        except ValueError as error:
            raise SystemExit(f"{folder}: {error}") from error
        self.clade = {name[n]: frozenset(t.taxon.label for t in n.leaf_iter())
                      for n in tree.preorder_internal_node_iter()}
        if {n: str(len(c)) for n, c in self.clade.items()} != {n: r["n_genera"] for n, r in rows.items()}:
            raise SystemExit(f"{folder}: node_ages.tsv is not of this backbone")
        self.parent = {r["node"]: r["parent"] for r in rows.values()}
        self.stem = {t.taxon.label: float(t.edge.length) for t in tree.leaf_node_iter()}
        self.above = {t.taxon.label: name[t.parent_node] for t in tree.leaf_node_iter()}
        self.clades = set(self.clade.values())
        self.added = {n: c for n, c in self.clade.items() if n.startswith("t")}

    def unresolved(self, node: str) -> str:
        """The node of the synthesis that an added node (``t<i>``) resolves."""
        while node.startswith("t"):
            node = self.parent[node]
        return node


def log_error(age: float, true: float, genus: str) -> float:
    """Absolute log error of a stem age; refuses an age that is no age."""
    if not all(math.isfinite(a) and a > 0 for a in (age, true)):
        raise SystemExit(f"the stem of {genus} has an age of {age}, and {true} in the true backbone")
    return abs(math.log(age / true))


def contradicts(clade: frozenset, others) -> bool:
    return any(clade & o and clade - o and o - clade for o in others)


def score(truth: Backbone, control: Backbone, off: Backbone, on: Backbone, collapsed: list[dict],
          taxa: set[frozenset]) -> dict:
    """The figures of one seed; ``control`` is the true backbone with the option (module docstring)."""
    if any(set(arm.stem) != set(truth.stem) for arm in (control, off, on)):
        raise SystemExit("a genus is missing from a backbone, or new in it")
    if truth.added or off.added or not truth.clades <= control.clades or not off.clades <= on.clades:
        raise SystemExit("the option is on in a backbone without it, or lost a clade")
    drawn = {truth.clade[r["node"]] for r in collapsed}
    # a genus that the synthesis does not hold can move with the node it was attached to, and another node then has
    # the genera of a drawn one: such a clade was not taken away and tests nothing
    lost = drawn - off.clades
    affected = sorted(g for g, node in truth.above.items() if truth.clade[node] in lost)

    def error(arm: Backbone) -> float:
        return median(log_error(arm.stem[g], truth.stem[g], g) for g in affected) if affected else math.nan

    before = set(control.added.values())
    tested = {n: c for n, c in on.added.items() if c not in before}
    fell_to = {truth.clade[r["falls_to"]] for r in collapsed}
    wrong = [n for n, c in tested.items() if contradicts(c, truth.clades)]
    recovered = lost & set(tested.values())
    off_error, on_error = error(off), error(on)
    return {"collapsed": len(lost), "affected_genera": len(affected),
            "genera_new_parent": sum(on.clade[on.above[g]] != off.clade[off.above[g]] for g in affected),
            "error_off": off_error, "error_on": on_error, "better": int(on_error < off_error),
            "survived": len(drawn & off.clades),
            "created": len(tested), "compatible": len(tested) - len(wrong), "contradicted": len(wrong),
            "created_away": sum(on.clade[on.unresolved(n)] not in fell_to for n in tested),
            "created_elsewhere": len(on.added) - len(tested), "collapsed_taxa": len(lost & taxa),
            "recovered": len(recovered), "recovered_taxa": len(recovered & taxa),
            "off_mismatches": len((truth.clades - drawn) ^ (off.clades - drawn))}


def judge(rows: list[dict]) -> dict:
    """The verdict of rule 5 on one value, over all seeds."""
    total = {k: sum(r[k] for r in rows) for k in ("better", *COUNTS)}
    share = total["compatible"] / total["created"] if total["created"] else 0.0
    passed = total["better"] >= math.ceil(BETTER * SEEDS) and share >= COMPATIBLE
    # nothing created, or no genus whose stem can be compared, is nothing tested, which is no pass (review of #258)
    enough = len(rows) == SEEDS and total["created"] and all(r["affected_genera"] for r in rows)
    return {**{k: total[k] for k in COUNTS}, "seeds": len(rows), "seeds_better": total["better"],
            "share_compatible": round(share, 4), "verdict": "inconclusive" if not enough else
            "pass" if passed else "fail"}


def taxa_of(taxonomy: Taxonomy, genera, mode: str) -> set[frozenset]:
    """The genera of the run in every taxon the value ``mode`` may group by."""
    held: dict[int, set[str]] = {}
    for genus in genera:
        for uid, _ in lineage(taxonomy, genus):
            if uid in taxonomy.rank_name and _usable(taxonomy.rank_name[uid][0], mode):
                held.setdefault(uid, set()).add(genus)
    return {frozenset(g) for g in held.values()}


def score_all(a0: Path, cases: Path, built: Path, out: Path, seeds, taxonomy: Path, trial: bool = False) -> dict:
    """Judge the backbones in ``built`` on the ``cases``, which were drawn from the backbone ``a0``."""
    truth = Backbone(built / "true/off")
    drawn_from = Backbone(a0)
    if (truth.clade, truth.stem) != (drawn_from.clade, drawn_from.stem):
        raise SystemExit(f"the true backbone built from the locked cache is not {a0}, from which the nodes were drawn")
    context = json.loads((a0 / "metadata.json").read_text()).get("context")
    names = Taxonomy(taxonomy, set(truth.stem), context=context)
    off = {s: Backbone(built / f"seed_{s:02d}/off") for s in seeds}
    collapsed = {s: read_tsv(cases / f"seed_{s:02d}/collapsed.tsv") for s in seeds}
    per_seed, values = [], {}
    for mode in ARMS[1:]:
        taxa, control = taxa_of(names, truth.stem, mode), Backbone(built / "true" / mode)
        found = [{"mode": mode, "seed": s, **score(
            truth, control, off[s], Backbone(built / f"seed_{s:02d}/{mode}"), collapsed[s], taxa)} for s in seeds]
        values[mode] = judge(found)
        if trial:
            values[mode]["verdict"] = f"trial, not judged: {values[mode]['verdict']}"
        per_seed += [{**r, "error_off": f"{r['error_off']:.4f}", "error_on": f"{r['error_on']:.4f}"} for r in found]
    write_tsv(out / "known_199_seeds.tsv", per_seed, SEED_COLUMNS)
    write_tsv(out / "known_199.tsv", [{**v, "mode": m} for m, v in values.items()], COLUMNS)
    verdicts = {v["verdict"].removeprefix("trial, not judged: ") for v in values.values()}
    return {"verdict": next(v for v in ("pass", "inconclusive", "fail") if v in verdicts), "values": values}
