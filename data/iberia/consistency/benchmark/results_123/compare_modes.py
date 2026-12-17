"""Compare the modes of ages.node_check on the Iberian backbone (#123).

    python compare_modes.py EXP OUT_DIR [MODE ...]

EXP holds one folder per mode, each with the clean build (``clean``), the builds with half the genera
(``s1`` to ``s5``; other seeds with ``SEEDS="1 2 ..."`` in the environment) and the five with perturbed
TimeTree ages (``n1`` to ``n5``; left out where absent), as made by ``run_modes.sh``.
Writes ``modes.tsv`` (one column per mode) and ``switches.tsv`` to OUT_DIR.

The metrics are those of the backbone part of the gate (version 3), computed as ``evaluate.py`` does, but
for each mode against its own clean build:

- 2a, 2b: ``metadata.json``, ``ages.final``: calibrations off from the final age by more than 1.5, and the RMS
  of the residuals over their sigma. Only answers used as calibrations count, so a mode that leaves answers
  out is measured on fewer (see ``calibrations``);
- 5a, 5b: node ages of each perturbed build against the clean build (90% quantile of the factor, share over
  1.5);
- 5c, 5d: clade ages and genus stems of each build with half the genera against the clean build
  (``results_108/gate_reject/subsample_by_step.py``);
- the use of each TimeTree answer, from ``timetree_check_use`` and the sources in ``node_ages.tsv``;
- the mechanism: of the clades a subsampled build shares with the clean one (the youngest clean node with
  the same genera of the subsample), those whose answer the mode's check flags (``wider`` or ``narrower``; on
  whole clades for ``basis: clade``) in one build only, and how far their ages move, against the other
  shared clades (``switches.tsv`` lists them).
"""
import csv
import json
import os
import statistics
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "results_108" / "gate_reject"))
from benchlib import Backbone, factor, quantile  # noqa: E402
from subsample_by_step import subsample_metrics  # noqa: E402

csv.field_size_limit(10**9)
SEEDS = tuple(int(s) for s in os.environ.get("SEEDS", "1 2 3 4 5").split())
NOISE_SEEDS = (1, 2, 3, 4, 5)


def rows(folder):
    return list(csv.DictReader(open(Path(folder) / "node_ages.tsv"), delimiter="\t"))


def use_of(row):
    """How the node's own answer is used: as is, not at all, as a bound, downweighted, or moved elsewhere."""
    if not row["timetree_age"]:
        return "no answer" if not row["calibration_from"] else "attached here"
    use = row.get("timetree_check_use") or ""
    if use:
        return use.split(":")[0] + (":used" if use.endswith(":used") else "")
    if row["source"].startswith("interpolated_unresolved") or row["source"] == "timetree_same_as_ancestor":
        return "same as ancestor"
    return "kept"


def node_genera(folder):
    """Genera per internal node of node_ages.tsv, from backbone.tre: nodes are named by their place in the
    preorder of the tree, leaves included (``backbone_build.date_topology``)."""
    import dendropy
    tree = dendropy.Tree.get(path=str(Path(folder) / "backbone.tre"), schema="newick", preserve_underscores=True)
    out = {}
    for i, node in enumerate(tree.preorder_node_iter()):
        if not node.is_leaf():
            out[f"n{i}"] = frozenset(l.taxon.label for l in node.leaf_iter())
    return out


def evaluate(folder):
    folder = Path(folder)
    clean = folder / "clean"
    meta = json.load(open(clean / "metadata.json"))["ages"]["final"]
    r = rows(clean)
    uses = Counter(use_of(x) for x in r)
    answers = sum(1 for x in r if x["timetree_age"])
    calibrations = sum(1 for x in r if x["calibration_sigma"])
    out = {
        "answers": answers,
        "calibrations (with sigma)": calibrations,
        "answers kept as they are": uses.get("kept", 0),
        "answers the same as an ancestor's": uses.get("same as ancestor", 0),
        "answers rejected": uses.get("rejected", 0),
        "answers downweighted": uses.get("downweighted", 0),
        "upper bounds (used)": f"{uses.get('upper_bound', 0) + uses.get('upper_bound:used', 0)} "
                               f"({uses.get('upper_bound:used', 0)})",
        "lower bounds (used)": f"{uses.get('lower_bound', 0) + uses.get('lower_bound:used', 0)} "
                               f"({uses.get('lower_bound:used', 0)})",
        "answers attached to another node": uses.get("attached_to", 0),
        "2a calibrations off by more than 1.5": f"{meta['severe']} of {meta['n']}",
        "2b weighted RMS of residuals": meta["weighted_rms"],
    }
    cbb = Backbone(clean / "backbone.tre")
    moves = []
    for s in NOISE_SEEDS if (folder / "n1").exists() else ():
        bb = Backbone(folder / f"n{s}" / "backbone.tre")
        ages, ref = bb.node_ages(), cbb.node_ages()
        moves += [factor(ages[k], ref[k]) for k in ages if k in ref and ref[k] > 0 and ages[k] > 0]
    out["5a noise, 90% quantile of node moves"] = round(quantile(moves, 0.9), 3) if moves else ""
    out["5b noise, share of nodes moving more than 1.5"] = round(sum(x > 1.5 for x in moves) / len(moves), 3) \
        if moves else ""
    q, share, stem = subsample_metrics(clean, [folder / f"s{s}" for s in SEEDS])
    out["5c half the genera, 90% quantile of clade moves"] = round(q, 3)
    out["5c share of clades moving more than 1.5"] = round(share, 3)
    out["5d half the genera, 90% quantile of stem moves"] = round(stem, 3)
    # the mechanism of #123: shared clades whose answer the check flags in one build and not in the other,
    # and how far their ages move against the rest
    cg = node_genera(clean)
    crow = {cg[x["node"]]: x for x in r}
    moved = {"switch": [], "rest": []}
    switch_rows = []
    for s in SEEDS:
        sg = node_genera(folder / f"s{s}")
        keep = set().union(*sg.values())
        # a clade both builds have: the youngest clean node whose genera in the subsample are the same
        same = {}
        for genera in sorted(crow, key=len):
            same.setdefault(genera & keep, genera)
        for x in rows(folder / f"s{s}"):
            genera = sg[x["node"]]
            if genera not in same or len(genera) < 2:
                continue
            c = crow[same[genera]]
            f = factor(float(x["age"]), float(c["age"]))
            a, b = flagged(c), flagged(x)
            if a is None or b is None:  # no answer in one of the two
                continue
            moved["switch" if a != b else "rest"].append(f)
            if a != b:
                switch_rows.append({"seed": s, "node": x["node"], "n_genera": len(genera),
                                    "example_genera": x["example_genera"], "clean_check": outcome(c),
                                    "subsample_check": outcome(x), "clean_use": use_of(c),
                                    "subsample_use": use_of(x), "factor": f"{f:.3f}"})
    sw, rest = moved["switch"], moved["rest"]
    out["shared clades with an answer in both builds"] = len(sw) + len(rest)
    out["of which the mode's check flags in one build only"] = len(sw)
    out["those: 90% quantile of the age factor"] = round(quantile(sw, 0.9), 3)
    out["those: share moving more than 1.5"] = round(sum(x > 1.5 for x in sw) / len(sw), 3)
    out["the others: 90% quantile of the age factor"] = round(quantile(rest, 0.9), 3)
    return out, switch_rows


def outcome(row):
    """The outcome of the check the mode decides by: on whole clades where the build has that check
    (``basis: clade``), otherwise on the genera of the run; empty without an answer."""
    return (row.get("timetree_clade_check") or "").split(";")[0] or row["timetree_node_check"]


def flagged(row):
    """Whether the check the mode decides by says the node's answer dates another node; None without an answer."""
    result = outcome(row)
    if not result:
        return None
    return result in ("wider", "narrower")


if __name__ == "__main__":
    exp, out_dir, *modes = sys.argv[1:]
    modes = modes or ["report", "reject", "downweight", "bound", "attach", "attach_bound"]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    table, switches = {}, []
    for mode in modes:
        table[mode], sw = evaluate(Path(exp) / mode)
        switches += [{"mode": mode, **x} for x in sw]
    metrics = list(next(iter(table.values())))
    with open(out_dir / "modes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["metric", *modes])
        for m in metrics:
            w.writerow([m, *(table[mode][m] for mode in modes)])
    with open(out_dir / "switches.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, ["mode", "seed", "node", "n_genera", "example_genera", "clean_check", "subsample_check",
                               "clean_use", "subsample_use", "factor"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(switches)
    print(open(out_dir / "modes.tsv").read())
