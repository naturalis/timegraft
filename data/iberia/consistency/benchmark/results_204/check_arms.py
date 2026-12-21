"""Check that the scored arms of run204.sh differ only in how they treat the evidence (#204 review).

    python check_arms.py EXP SAMPLE [SAMPLE ...]

For each sample (``clean``, ``s1``, ...), every mode folder under EXP that holds it must have the same backbone
topology and, node by node, the same evidence: the ids asked (``query_ids``), the picks, what TimeTree found and
named, and its age. For the noise builds (``n1``...), the same topology and questions as the clean build of the
same mode (their ages are perturbed on purpose). Exits 1 listing the first differences; prints a summary.
"""
import csv
import sys
from pathlib import Path

import dendropy

csv.field_size_limit(10**9)
EVIDENCE = ("query_ids", "timetree_picks", "timetree_found_ids", "timetree_mrca_ncbi", "timetree_age",
            "timetree_unfound", "timetree_attempt")
QUESTIONS = ("query_ids", "timetree_picks", "timetree_attempt")


def topology(folder):
    tree = dendropy.Tree.get(path=str(folder / "backbone.tre"), schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    return frozenset(frozenset(l.taxon.label for l in n.leaf_iter()) for n in tree.preorder_internal_node_iter())


def table(folder, columns):
    rows = csv.DictReader(open(folder / "node_ages.tsv"), delimiter="\t")
    return {r["node"]: tuple(r.get(c, "") for c in columns) for r in rows}


def main():
    exp, samples = Path(sys.argv[1]), sys.argv[2:]
    modes = sorted(p for p in exp.iterdir() if p.is_dir())
    problems, checked = [], 0
    for sample in samples:
        have = [m for m in modes if (m / sample / "node_ages.tsv").exists()]
        if not have:
            continue
        ref = have[0]
        columns = QUESTIONS if sample.startswith("n") else EVIDENCE
        base_dir = (lambda m: m / "clean") if sample.startswith("n") else (lambda m: ref / sample)
        for mode in have:
            base = base_dir(mode)
            if topology(mode / sample) != topology(base):
                problems.append(f"{mode.name}/{sample}: topology differs from {base.parent.name}/{base.name}")
                continue
            a, b = table(mode / sample, columns), table(base, columns)
            diff = [n for n in a if a[n] != b.get(n)]
            if diff:
                n = diff[0]
                problems.append(f"{mode.name}/{sample}: {len(diff)} nodes differ from {base.parent.name}/{base.name}"
                                f" in their evidence, e.g. {n}: {a[n]} against {b.get(n)}")
            checked += 1
    print(f"check_arms: {checked} builds checked, {len(problems)} differ")
    for p in problems[:20]:
        print("  " + p)
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
