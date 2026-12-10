"""Which k-mer length tracks alignment-based distances within genera? (#113, part 2)

    PYTHONPATH=src python data/boletales/kmer/compare_k.py results/boletales data/boletales/kmer [6,7,8,10,12,14]

Reads the screened representatives of a run (``units/screened_representatives.tsv``: one ITS sequence per
unit, with its genus). For every genus with at least 4 units it aligns the units with MAFFT and takes the K2P
distance on that alignment, with its BioNJ tree, as the reference: within a genus ITS can still be aligned, so
this is the distance k-mers stand in for. For each k (by default 6, 7, 8, 10, 12 and 14) it computes the k-mer distance and its BioNJ
tree and compares them with the reference:

- ``spearman``: rank correlation of the pairwise distances with K2P (does the k-mer distance order pairs as
  the alignment does?);
- ``slope``: least-squares slope of k-mer on K2P distance through the origin (scale; 1 would be the same scale);
- ``rf``: normalised Robinson-Foulds distance between the two BioNJ trees (unrooted);
- ``capped``: share of pairs at the distance cap (2.0), where the k-mer distance carries no information.

Genera are put in strata by the median K2P distance within them (below 0.05, 0.05 to 0.15, above 0.15) and
by size (4 to 9, 10 to 29, 30 or more units). Writes ``genera.tsv`` (one row per genus and k) and
``summary.tsv`` (medians per stratum and k), and prints the summary.
"""
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import dendropy
import numpy as np
from dendropy.calculate import treecompare

from timegraft import distances
from timegraft.bionj import bionj
from timegraft.build import align_mafft

KS = tuple(int(k) for k in sys.argv[3].split(",")) if len(sys.argv) > 3 else (6, 7, 8, 10, 12, 14)
CAP = distances.DEFAULT_MAX_DISTANCE

run, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
by_genus = defaultdict(list)
for r in csv.DictReader(open(run / "units" / "screened_representatives.tsv"), delimiter="\t"):
    if r.get("genus"):
        by_genus[r["genus"]].append((r["unit_id"], r["sequence"].replace("-", "").upper()))


def tree(labels, dist, ns):
    t = bionj(labels, dist)
    t = dendropy.Tree.get(data=t.as_string(schema="newick"), schema="newick", taxon_namespace=ns,
                          preserve_underscores=True, rooting="force-unrooted")
    t.update_bipartitions(suppress_unifurcations=True)
    return t


def rf(a, b):
    n = len(a.leaf_nodes())
    return treecompare.symmetric_difference(a, b) / (2 * n - 6) if n > 3 else 0.0


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    if rx.std() == 0 or ry.std() == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def stratum_div(d):
    return "below 0.05" if d < 0.05 else ("0.05 to 0.15" if d <= 0.15 else "above 0.15")


def stratum_size(n):
    return "4 to 9" if n < 10 else ("10 to 29" if n < 30 else "30 or more")


rows = []
for genus in sorted(by_genus):
    items = by_genus[genus]
    if len(items) < 4:
        continue
    aligned = align_mafft(items)
    labels = [n for n, _ in aligned]
    ref = distances.matrix([s for _, s in aligned], method="k2p")
    iu = np.triu_indices(len(labels), 1)
    ns = dendropy.TaxonNamespace()
    ref_tree = tree(labels, ref, ns)
    median_k2p = float(np.median(ref[iu]))
    for k in KS:
        d = distances.matrix([s for _, s in items], method="kmer", k=k)
        rows.append({
            "genus": genus, "n_units": len(items), "median_k2p": round(median_k2p, 4),
            "ref_capped": round(float(np.mean(ref[iu] >= CAP)), 4),
            "stratum_divergence": stratum_div(median_k2p), "stratum_size": stratum_size(len(items)), "k": k,
            "spearman": round(spearman(d[iu], ref[iu]), 4),
            "slope": round(float(np.sum(d[iu] * ref[iu]) / np.sum(ref[iu] ** 2)), 4) if np.any(ref[iu]) else "",
            "rf": round(rf(tree(labels, d, ns), ref_tree), 4),
            "capped": round(float(np.mean(d[iu] >= CAP)), 4),
        })
    print(genus, len(items), file=sys.stderr, flush=True)

with open(out / "genera.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)


def med(v):
    v = [x for x in v if x == x]
    return round(statistics.median(v), 3) if v else ""


summary = []
for name, key in (("all", None), ("divergence", "stratum_divergence"), ("size", "stratum_size")):
    groups = defaultdict(list)
    for r in rows:
        groups[(r[key] if key else "all", r["k"])].append(r)
    for (stratum, k), rs in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        summary.append({"by": name, "stratum": stratum, "k": k, "genera": len(rs),
                        "spearman": med([r["spearman"] for r in rs]), "rf": med([r["rf"] for r in rs]),
                        "capped": med([r["capped"] for r in rs]),
                        "mean_capped": round(statistics.fmean(r["capped"] for r in rs), 3)})
with open(out / "summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(summary[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(summary)
print("by\tstratum\tk\tgenera\tspearman\trf\tcapped (median)\tcapped (mean)")
for s in summary:
    print("\t".join(str(s[c]) for c in ("by", "stratum", "k", "genera", "spearman", "rf", "capped", "mean_capped")))
