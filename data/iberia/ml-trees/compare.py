"""BioNJ (K2P) against maximum-likelihood genus trees on the reference run (#149).

    PYTHONPATH=src python data/iberia/ml-trees/compare.py OUT

OUT is the folder ``run.py`` wrote. Compares, over the genera built both ways:

1. saturation: median root-to-tip distance by TimeTree crown age, and the slope of log distance on log age;
2. distances, barcode ages, crown ages and their sources;
3. within-genus PD (length of the dated subtree) and topology (normalised Robinson-Foulds between the trees);
4. the bootstrap trees: how far they lie from the ML tree, and how much their crown ages vary;
5. run time of IQ-TREE against the number of sequences, with a power-law fit.

Writes ``OUT/genera.tsv`` (one row per genus) and ``OUT/summary.txt``, and prints the summary.
"""
import csv
import gzip
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import dendropy
from dendropy.calculate import treecompare

out = Path(sys.argv[1])


def rows(name):
    with gzip.open(out / name, "rt") as f:
        return {r["genus"]: r for r in csv.DictReader(f, delimiter="\t")}


nj, ml = rows("bionj.tsv.gz"), rows("ml.tsv.gz")
genera = sorted(set(nj) & set(ml))
topologies = defaultdict(list)
if (out / "topologies.tsv.gz").exists():
    with gzip.open(out / "topologies.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            topologies[r["genus"]].append(r)


def tree(text, ns):
    return dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True, taxon_namespace=ns,
                             rooting="force-rooted")


def length(t):
    return sum(e.length or 0.0 for e in t.postorder_edge_iter() if e.tail_node is not None)


def rf(a, b):
    """Robinson-Foulds between two trees on the same tips, unrooted, over the most it can be (2n - 6)."""
    n = len(a.leaf_nodes())
    if n < 4:
        return 0.0
    for t in (a, b):
        t.is_rooted = False
        t.update_bipartitions(suppress_unifurcations=True)
    return treecompare.symmetric_difference(a, b) / (2 * n - 6)


def f(x, d=3):
    return "" if x is None else f"{x:.{d}f}"


def slope(xs, ys):
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def spearman(xs, ys):
    def ranks(v):
        order = sorted(range(len(v)), key=v.__getitem__)
        r = [0.0] * len(v)
        for i, j in enumerate(order):
            r[j] = i
        return r
    rx, ry = ranks(xs), ranks(ys)
    return slope(rx, ry) * statistics.pstdev(rx) / statistics.pstdev(ry)


table = []
for g in genera:
    a, b = nj[g], ml[g]
    if a["n_units"] != b["n_units"]:  # a different rebuild (long branches set aside): compared all the same
        pass
    ns = dendropy.TaxonNamespace()
    ta, tb = tree(a["newick"], ns), tree(b["newick"], ns)
    shared = {x.taxon.label for x in ta.leaf_node_iter()} & {x.taxon.label for x in tb.leaf_node_iter()}
    ra, rb = ta.extract_tree_with_taxa_labels(shared), tb.extract_tree_with_taxa_labels(shared)
    boots = topologies.get(g, [])
    boot_rf, boot_crowns = [], []
    for t in boots:
        bt = tree(t["newick"], ns)
        common = shared & {x.taxon.label for x in bt.leaf_node_iter()}
        boot_rf.append(rf(tb.extract_tree_with_taxa_labels(common), bt.extract_tree_with_taxa_labels(common)))
        boot_crowns.append(float(t["crown_age"]))
    n_out = len(b["outgroup"].split(";")) if b["outgroup"] else 0
    table.append({
        "genus": g, "n_units": int(b["n_units"]), "n_sequences": int(b["n_units"]) + n_out,
        "stem_age": float(b["stem_age"]),
        "timetree_crown": float(b["timetree_crown"]) if b["timetree_crown"] else None,
        "rtt_bionj": float(a["root_to_tip"]), "rtt_ml": float(b["root_to_tip"]),
        "barcode_bionj": float(a["barcode_age"]) if a["barcode_age"] else None,
        "barcode_ml": float(b["barcode_age"]) if b["barcode_age"] else None,
        "crown_bionj": float(a["crown_age"]), "crown_ml": float(b["crown_age"]),
        "source_bionj": a["crown_source"], "source_ml": b["crown_source"],
        "plausibility_bionj": a["crown_plausibility"], "plausibility_ml": b["crown_plausibility"],
        "pd_bionj": length(ta), "pd_ml": length(tb),
        "rf": rf(ra, rb), "model": b["tree_model"], "method_ml": b["tree_method"],
        "seconds_ml": float(b["tree_seconds"]), "seconds_bionj": float(a["tree_seconds"]),
        "bootstrap_trees": len(boots),
        "bootstrap_rf": statistics.fmean(boot_rf) if boot_rf else None,
        "bootstrap_crown_cv": (statistics.pstdev(boot_crowns) / statistics.fmean(boot_crowns)
                               if len(boot_crowns) > 1 else None),
        "bootstrap_crown_spread": (sorted(boot_crowns)[int(0.975 * (len(boot_crowns) - 1))]
                                   / sorted(boot_crowns)[int(0.025 * (len(boot_crowns) - 1))]
                                   if len(boot_crowns) > 1 else None),
    })

with open(out / "genera.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(table[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in table:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else ("" if v is None else v)) for k, v in r.items()})

lines = []
say = lines.append
say(f"genera built both ways: {len(table)}")
ml_built = [r for r in table if r["method_ml"] == "ml"]
say(f"  with an ML tree: {len(ml_built)}; BioNJ fallback (fewer than 4 sequences): {len(table) - len(ml_built)}")
models = defaultdict(int)
for r in ml_built:
    models[r["model"].split("+")[0]] += 1
say("  base models chosen: " + ", ".join(f"{k} {v}" for k, v in sorted(models.items(), key=lambda kv: -kv[1])))
rate_het = sum(("+G" in r["model"]) or ("+R" in r["model"]) for r in ml_built)
say(f"  with rate variation among sites (+G or +R): {rate_het} of {len(ml_built)}")

say("\n1. Saturation: median root-to-tip distance by TimeTree crown age (genera with TimeTree below 0.9 of stem)")
sat = [r for r in ml_built if r["timetree_crown"] and r["timetree_crown"] < 0.9 * r["stem_age"]]
bins = [(0, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 1e9)]
say("| TimeTree crown age (Ma) | Genera | K2P, BioNJ | ML | ML / K2P | Implied rate, K2P | Implied rate, ML |")
say("| --- | --- | --- | --- | --- | --- | --- |")
for lo, hi in bins:
    sub = [r for r in sat if lo <= r["timetree_crown"] < hi]
    if not sub:
        continue
    a = statistics.median(r["rtt_bionj"] for r in sub)
    b = statistics.median(r["rtt_ml"] for r in sub)
    age = statistics.median(r["timetree_crown"] for r in sub)
    label = f"below {hi}" if lo == 0 else (f"above {lo}" if hi > 1e8 else f"{lo} to {hi}")
    say(f"| {label} | {len(sub)} | {a:.3f} | {b:.3f} | {statistics.median(r['rtt_ml'] / r['rtt_bionj'] for r in sub):.2f} "
        f"| {a / age:.4f} | {b / age:.4f} |")
lx = [math.log(r["timetree_crown"]) for r in sat]
for key, name in (("rtt_bionj", "K2P, BioNJ"), ("rtt_ml", "ML")):
    ly = [math.log(r[key]) for r in sat if r[key] > 0]
    xs = [math.log(r["timetree_crown"]) for r in sat if r[key] > 0]
    say(f"  {name}: slope of log distance on log age {slope(xs, ly):.3f} (1 = clock-like, 0 = no relation); "
        f"Spearman {spearman(xs, ly):.3f}; over {len(ly)} genera")
say(f"  ratio of oldest to youngest bin: see table; a twenty-fold range in age")

say("\n2. Distances and ages, ML over K2P/BioNJ (median, with 10th and 90th percentiles)")


def q(v, p):
    v = sorted(v)
    return v[int(p * (len(v) - 1))]


for key, name in (("rtt", "root-to-tip distance"), ("barcode", "barcode age"), ("crown", "crown age"),
                  ("pd", "within-genus PD")):
    ratios = [r[f"{key}_ml"] / r[f"{key}_bionj"] for r in ml_built
              if r.get(f"{key}_ml") and r.get(f"{key}_bionj")]
    say(f"  {name}: {statistics.median(ratios):.2f} ({q(ratios, 0.1):.2f} to {q(ratios, 0.9):.2f}), n = {len(ratios)}")
changed = [r for r in ml_built if r["source_bionj"] != r["source_ml"]]
say(f"  crown source changed in {len(changed)} genera: " +
    ", ".join(f"{a} -> {b} {n}" for (a, b), n in sorted(
        {(r['source_bionj'], r['source_ml']): sum(1 for x in changed if (x['source_bionj'], x['source_ml']) ==
                                                  (r['source_bionj'], r['source_ml'])) for r in changed}.items())))
moved = [r for r in ml_built if abs(r["crown_ml"] / r["crown_bionj"] - 1) > 0.01]
say(f"  crown age moved by more than 1%: {len(moved)} genera")

say("\n3. Topology: normalised Robinson-Foulds between the BioNJ and ML genus trees")
rfs = [r["rf"] for r in ml_built if r["n_units"] >= 4]
say(f"  genera with at least 4 units: {len(rfs)}; median {statistics.median(rfs):.2f}, mean {statistics.fmean(rfs):.2f}; "
    f"identical {sum(x == 0 for x in rfs)}")

boot = [r for r in ml_built if r["bootstrap_rf"] is not None and r["n_units"] >= 4]
if boot:
    say("\n4. Bootstrap trees (100 kept per genus), genera with at least 4 units")
    say(f"  normalised RF of a bootstrap tree to the ML tree: median over genera {statistics.median(r['bootstrap_rf'] for r in boot):.2f}")
    cv = [r["bootstrap_crown_cv"] for r in boot if r["bootstrap_crown_cv"] is not None]
    spread = [r["bootstrap_crown_spread"] for r in boot if r["bootstrap_crown_spread"] is not None]
    by_rate = [r for r in boot if r["source_ml"] != "timetree" and r["bootstrap_crown_cv"] is not None]
    say(f"  crown age across bootstrap trees: cv median {statistics.median(cv):.3f}; ratio of the 97.5th to the "
        f"2.5th percentile median {statistics.median(spread):.2f}; genera whose crown is not TimeTree's: {len(by_rate)}"
        + (f", cv median {statistics.median(r['bootstrap_crown_cv'] for r in by_rate):.3f}" if by_rate else ""))

say("\n5. Run time of IQ-TREE (ModelFinder, 1,000 UFBoot), one thread")
xs = [math.log(r["n_sequences"]) for r in ml_built]
ys = [math.log(r["seconds_ml"]) for r in ml_built]
b = slope(xs, ys)
a = statistics.fmean(ys) - b * statistics.fmean(xs)
say(f"  seconds = {math.exp(a):.3f} * sequences ^ {b:.2f} over {len(ml_built)} genera "
    f"({min(r['n_sequences'] for r in ml_built)} to {max(r['n_sequences'] for r in ml_built)} sequences)")
for n in (20, 50, 100, 200, 500, 1000):
    say(f"    {n} sequences: {math.exp(a) * n ** b:.0f} s predicted")
say(f"  total: ML {sum(r['seconds_ml'] for r in ml_built) / 3600:.2f} h, BioNJ {sum(r['seconds_bionj'] for r in table):.1f} s")
for lo, hi in ((0, 20), (20, 40), (40, 80), (80, 200)):
    sub = [r["seconds_ml"] for r in ml_built if lo < r["n_sequences"] <= hi]
    if sub:
        say(f"    {lo + 1} to {hi} sequences: {len(sub)} genera, median {statistics.median(sub):.1f} s, "
            f"max {max(sub):.1f} s")

text = "\n".join(lines)
(out / "summary.txt").write_text(text + "\n")
print(text)
