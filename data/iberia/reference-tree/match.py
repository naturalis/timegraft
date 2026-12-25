"""Match the Iberian reference backbone against a dated reference tree, without rebuilding it (#118).

    PYTHONPATH=src python data/iberia/reference-tree/match.py BACKBONE_DIR RAW.nwk [ADJUSTED.nwk] OUT_DIR

BACKBONE_DIR holds ``backbone.tre`` and ``node_ages.tsv`` of a run (the reference run: ``backbone/`` in
``data/iberia/iberia-reference.tar.gz``). Every internal node of the backbone is matched as
``backbone_build.reference`` would (``timegraft.ttmatch``), and set against how the run dated it: its source,
TimeTree's answer and the calibration it used, and the node check of #108. Writes:

- ``nodes.tsv``: per node, the run's dating and the match (outcome, reference times, the ratio of the
  reference time to the run's calibration);
- ``summary.md``: the coverage of the reference, the nodes by outcome, how the reference times agree with the
  calibrations of step 2, how the node check's outcomes fare, and the test cases of #118.

Nodes are named as in ``node_ages.tsv`` (``timegraft.backbone.names_in_table``), which the script checks by the
number of genera per node.
"""
import csv
import math
import statistics
import sys
from collections import Counter
from pathlib import Path

import dendropy

from timegraft.backbone import names_in_table
from timegraft.ttmatch import Reference

CASES = {
    "shrimp stem (#78)": {"Deosergestes", "Eusergestes", "Sergia"},
    "annelid node": {"Galathowenia", "Magelona", "Owenia"},
}


def main(backbone_dir, raw, adjusted, out):
    backbone_dir, out = Path(backbone_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tree = dendropy.Tree.get(path=str(backbone_dir / "backbone.tre"), schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    with open(backbone_dir / "node_ages.tsv") as fh:
        rows = {r["node"]: r for r in csv.DictReader(fh, delimiter="\t")}
    genera = [leaf.taxon.label for leaf in tree.leaf_node_iter()]
    ref = Reference.from_files(genera, raw, adjusted)
    misplaced = ref.screen(tree)
    table = []
    for node, name in names_in_table(tree, rows).items():
        if node.is_leaf():
            continue
        row = rows[name]
        clade = {l.taxon.label for l in node.leaf_iter()}
        assert int(row["n_genera"]) == len(clade), f"{name}: the tree and node_ages.tsv disagree"
        m = ref.date([{l.taxon.label for l in c.leaf_iter()} for c in node.child_node_iter()])
        cal = float(row["calibration_age"]) if row.get("calibration_age") else None
        table.append({
            "node": name, "n_genera": len(clade), "example_genera": row["example_genera"],
            "source": row["source"], "age": row["age"], "calibration_age": row.get("calibration_age", ""),
            "timetree_node_check": row.get("timetree_node_check", ""),
            "reference_match": m["outcome"], "covered": m["covered"], "reference_genera": m["reference_genera"],
            "reference_time": f"{m['time']:.4f}" if m["time"] is not None else "",
            "reference_adjusted_time": f"{m['adjusted_time']:.4f}" if m.get("adjusted_time") else "",
            "ratio_to_calibration": f"{m['time'] / cal:.4f}" if m["time"] and cal else "",
            "genera": ";".join(sorted(clade)) if len(clade) <= 40 else "",
        })
    with open(out / "nodes.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(table[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)

    lines = [f"# The Iberian backbone matched against {Path(raw).name}", ""]
    usable, scattered = ref.usable(), ref.scattered()
    lines.append(f"Genera of the run: {len(genera):,}; used for matching: {len(usable):,} "
                 f"({len(usable) / len(genera):.0%}). Left out: {len(scattered):,} scattered over the reference "
                 f"({', '.join(sorted(scattered))}); {len(misplaced):,} misplaced, far from where the backbone "
                 f"puts them ({', '.join(sorted(misplaced))}).")
    lines += ["", "## Nodes by outcome", "", "| Outcome | Nodes |", "| --- | --- |"]
    by = Counter(r["reference_match"] for r in table)
    lines += [f"| {k} | {by.get(k, 0)} |" for k in ("matched", "unresolved", "conflict", "untestable")]
    ratios = [float(r["ratio_to_calibration"]) for r in table if r["ratio_to_calibration"]]
    if ratios:
        logs = sorted(abs(math.log(x)) for x in ratios)
        lines += ["", "## Matched nodes against the calibrations of step 2", "",
                  f"{len(ratios)} matched nodes have a calibration in the run. Reference time over calibration: "
                  f"median {statistics.median(ratios):.3f}; median factor either way "
                  f"{math.exp(statistics.median(logs)):.3f}; more than 1.5 apart: "
                  f"{sum(1 for x in logs if x > math.log(1.5))}."]
    lines += ["", "## The node check of step 2 against the match", "",
              "| Node check | " + " | ".join(("matched", "unresolved", "conflict", "untestable")) + " |",
              "| --- | --- | --- | --- | --- |"]
    for check in ("match", "probed_outside", "wider", "narrower", "unchecked"):
        c = Counter(r["reference_match"] for r in table if r["timetree_node_check"] == check)
        lines.append(f"| {check} | " + " | ".join(str(c.get(k, 0)) for k in ("matched", "unresolved", "conflict",
                                                                         "untestable")) + " |")
    lines += ["", "## Test cases of #118", ""]
    for name, want in CASES.items():
        hits = [r for r in table if r["genera"] and set(r["genera"].split(";")) == want]
        for r in hits or [None]:
            lines.append(f"- **{name}**: " + ("not a node of this backbone" if r is None else
                         f"{r['node']}, run {float(r['age']):.1f} Ma ({r['source']}); reference "
                         f"{r['reference_match']}" + (f", {float(r['reference_time']):.1f} Ma" if r['reference_time']
                                                      else "")))
    # the nested grenadier and cod nodes (Gadiformes) whose answers date a wider or narrower node
    gadiform = [r for r in table if r["timetree_node_check"] in ("wider", "narrower")
                and "Coelorinchus" in r["genera"].split(";") and r["n_genera"] <= 20]
    lines.append("- **the nested gadiform nodes**: " + "; ".join(
        f"{r['node']} ({r['n_genera']} genera, {r['timetree_node_check']}): {r['reference_match']}"
        + (f" {float(r['reference_time']):.1f} Ma" if r["reference_time"] else "") for r in gadiform))
    unchecked = [r for r in table if r["timetree_node_check"] == "unchecked"]
    c = Counter(r["reference_match"] for r in unchecked)
    lines.append(f"- **the {len(unchecked)} unchecked answers**: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    args = sys.argv[1:]
    if len(args) == 3:
        main(args[0], args[1], None, args[2])
    elif len(args) == 4:
        main(*args)
    else:
        sys.exit(__doc__)
