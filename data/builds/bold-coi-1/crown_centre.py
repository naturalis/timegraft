"""Why replicate crowns are younger than the point crowns: a read-only look at a finished run, all genera together.

    python crown_centre.py OUTDIR OUT.tsv [PROCESSES]

Per genus subtree: the median over the replicates of its crown and of its stem, each over the point value. Quartiles by
kind of point crown, apart for stems that hang from an unresolved node of the point backbone (more than two children)
and other stems. Prints no genus names, and not how many stems hang from an unresolved node.
"""
import csv, gzip, statistics, sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

from timegraft.backbone import read_backbone

csv.field_size_limit(sys.maxsize)


def stems(path):
    return {leaf.taxon.label: (leaf.edge.length, len(leaf.parent_node.child_nodes()) > 2)
            for leaf in read_backbone(Path(path)).leaf_node_iter()}


def replicate_stems(path):
    return {genus: length for genus, (length, _) in stems(path).items()}


def crowns(path):
    out = defaultdict(list)
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            out[row["genus"]].append(float(row["crown_age"]))
    return dict(out)


def quartiles(values):
    return [f"{q:.3f}" for q in (statistics.quantiles(values, n=4) if len(values) > 1 else values * 3)]


def outside(point, drawn):
    drawn = sorted(drawn)
    k = int(0.025 * len(drawn))
    return point < drawn[k], point > drawn[-1 - k]


def main(out, target, processes=8):
    point_stem = stems(out / "backbone/backbone.tre")
    point = {}
    for path in sorted((out / "subtrees").glob("shard_*.tsv")):
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
                if row["newick"] and float(row["crown_age"]) > 0 and row["genus"] in point_stem:
                    point[row["genus"]] = float(row["crown_age"])
    with open(out / "provenance.tsv", newline="") as handle:
        source = {r["genus"]: r["crown_source"] for r in csv.DictReader(handle, delimiter="\t")}
    drawn_crown, drawn_stem = {}, defaultdict(list)
    with Pool(processes) as pool:
        for found in pool.imap_unordered(crowns, sorted(map(str, (out / "replicates/genus").glob("shard_*.tsv.gz")))):
            drawn_crown.update(found)
        for found in pool.imap_unordered(replicate_stems, sorted(map(str, (out / "replicates/backbone").glob("*.tre")))):
            for genus in point:
                drawn_stem[genus].append(found[genus])
    groups = defaultdict(list)
    for genus, crown in point.items():
        stem, unresolved = point_stem[genus]
        c = statistics.median(drawn_crown[genus]) / crown
        s = statistics.median(drawn_stem[genus]) / stem
        kind = "midpoint" if source[genus].startswith("midpoint") else "timetree" if "timetree" in source[genus] else "other"
        row = c, s, c / s ** 0.5, *outside(crown, drawn_crown[genus]), *outside(stem, drawn_stem[genus])
        for a in ("all", kind):
            for b in ("all stems", "stem at unresolved node" if unresolved else "stem at resolved node"):
                groups[a, b].append(row)
    with open(target, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["crowns", "stems", *(f"{x}_{q}" for x in ("crown_ratio", "stem_ratio", "crown_over_sqrt_stem")
                                              for q in ("q1", "median", "q3")),
                         "crown_below_95", "crown_above_95", "stem_below_95", "stem_above_95"])
        for key in sorted(groups):
            rows = groups[key]
            writer.writerow([*key, *(q for i in range(3) for q in quartiles([r[i] for r in rows])),
                             *(f"{sum(r[i] for r in rows) / len(rows):.3f}" for i in range(3, 7))])


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 8)
