"""The rule of #148 against the current method on the reference genera.

    PYTHONPATH=src python data/iberia/method-rule/compare.py OUT

OUT is the folder ``run.py`` wrote. Reports how many genera take each route and why, how many are flagged as
divergent, and for the genera built both ways the change in crown age, in crown source, in within-genus PD
(length of the dated subtree) and in topology (normalised Robinson-Foulds between the two trees), overall and by
route. Writes ``OUT/genera.tsv`` and ``OUT/summary.txt``.
"""
import csv
import gzip
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import dendropy
from dendropy.calculate import treecompare

out = Path(sys.argv[1])


def rows(name):
    with gzip.open(out / f"{name}.tsv.gz", "rt") as f:
        return {r["genus"]: r for r in csv.DictReader(f, delimiter="\t")}


cur, rule = rows("current"), rows("rule")
genera = sorted(set(cur) & set(rule))


def length(t):
    return sum(e.length or 0.0 for e in t.postorder_edge_iter() if e.tail_node is not None)


def rf(a, b):
    n = len(a.leaf_nodes())
    if n < 4:
        return 0.0
    for t in (a, b):
        t.is_rooted = False
        t.update_bipartitions(suppress_unifurcations=True)
    return treecompare.symmetric_difference(a, b) / (2 * n - 6)


table = []
for g in genera:
    a, b = cur[g], rule[g]
    row = {"genus": g, "n_units": int(b["n_units"]), "route": b.get("route", ""),
           "route_reason": b.get("route_reason", ""), "align": b.get("align", ""),
           "aln_gap_cells": b.get("aln_gap_cells", ""), "max_ingroup_p": b.get("max_ingroup_p", ""),
           "divergence_flag": b.get("divergence_flag", ""), "status": b["status"],
           "crown_current": float(a["crown_age"]), "crown_rule": float(b["crown_age"]),
           "source_current": a["crown_source"], "source_rule": b["crown_source"],
           "seconds_rule": float(b["tree_seconds"] or 0)}
    if a["status"] == "subtree" and b["status"] == "subtree" and a["newick"] and b["newick"]:
        ns = dendropy.TaxonNamespace()
        ta = dendropy.Tree.get(data=a["newick"], schema="newick", taxon_namespace=ns, preserve_underscores=True)
        tb = dendropy.Tree.get(data=b["newick"], schema="newick", taxon_namespace=ns, preserve_underscores=True)
        row["pd_current"], row["pd_rule"] = length(ta), length(tb)
        shared = {x.taxon.label for x in ta.leaf_node_iter()} & {x.taxon.label for x in tb.leaf_node_iter()}
        row["rf"] = rf(ta.extract_tree_with_taxa_labels(shared), tb.extract_tree_with_taxa_labels(shared))
    table.append(row)

cols = list(dict.fromkeys(k for r in table for k in r))
with open(out / "genera.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in table:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def q(v, p):
    v = sorted(v)
    return v[int(p * (len(v) - 1))]


lines = [f"genera built both ways: {len(table)}"]
lines.append("routes: " + ", ".join(f"{k or 'none'} {v}" for k, v in Counter(r["route"] for r in table).most_common()))
reasons = Counter((r["route"], r["route_reason"].split(" above")[0].rstrip("0123456789. ")) for r in table)
lines.append("  reasons: " + "; ".join(f"{a}: {b} ({n})" for (a, b), n in reasons.most_common()))
lines.append("alignment: " + ", ".join(f"{k} {v}" for k, v in Counter(r["align"] for r in table).most_common()))
lines.append(f"divergence flags: {sum(r['divergence_flag'] == 'yes' for r in table)}")
by = defaultdict(list)
for r in table:
    by["all"].append(r)
    by[r["route"]].append(r)
for name, rs in by.items():
    ratios = [r["crown_rule"] / r["crown_current"] for r in rs if r["crown_current"] > 0]
    moved = sum(abs(x - 1) > 0.01 for x in ratios)
    pd = [r["pd_rule"] / r["pd_current"] for r in rs if r.get("pd_current")]
    rfs = [r["rf"] for r in rs if "rf" in r and r["n_units"] >= 4]
    src = sum(r["source_current"] != r["source_rule"] for r in rs)
    line = (f"{name} ({len(rs)} genera): crown rule/current median {statistics.median(ratios):.3f} "
            f"({q(ratios, .1):.3f} to {q(ratios, .9):.3f}), moved more than 1% in {moved}; crown source changed in {src}")
    if pd:
        line += f"; within-genus PD median {statistics.median(pd):.3f} ({q(pd, .1):.3f} to {q(pd, .9):.3f})"
    if rfs:
        line += f"; RF to the current tree median {statistics.median(rfs):.2f}, identical {sum(x == 0 for x in rfs)} of {len(rfs)}"
    lines.append(line)
secs = [r["seconds_rule"] for r in table if r["route"] == "ml"]
if secs:
    lines.append(f"ML route: IQ-TREE time {sum(secs) / 3600:.2f} h in all, median {statistics.median(secs):.1f} s per genus")
text = "\n".join(lines)
(out / "summary.txt").write_text(text + "\n")
print(text)
