"""Genera for the scaling slice of #150: whole genera of BOLD, drawn at random, up to a target number of BINs.

    python data/compute/slice_genera.py bold_genus_sizes.tsv genera.txt [--target 200000] [--seed 150]

The node run of #150 measured placement (``place_units``) and the tree set's diversity (``treeset_diversity``)
on the Iberian reference data only (23,143 units) and scaled them linearly to a release. The slice measures them
again at a size close to a release, so that their exponents come from two sizes rather than being assumed.

Genera are drawn uniformly at random from ``bold_genus_sizes.tsv`` (``genus_sizes.py``), in a seeded order, and
taken whole until their BINs reach ``--target``, so the slice has BOLD's own mix of genus sizes and taxa, and the
genus step builds every genus as a release would. Writes one genus per line, for
``python -m timegraft.bcdm ... --taxon genus=@genera.txt``. The counts are an upper bound on the units the run
builds (``genus_sizes.py`` explains why), so the run's own ``provenance.tsv`` gives the size that is used.
"""
import argparse
import csv
import random


def draw(sizes: dict[str, int], target: int, seed: int) -> list[str]:
    """Whole genera in a seeded random order until their units reach ``target``; sorted by name."""
    order = sorted(sizes)
    random.Random(seed).shuffle(order)
    chosen, total = [], 0
    for genus in order:
        if total >= target:
            break
        chosen.append(genus)
        total += sizes[genus]
    return sorted(chosen)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sizes", help="bold_genus_sizes.tsv from genus_sizes.py")
    ap.add_argument("out")
    ap.add_argument("--target", type=int, default=200000, help="BINs to reach (default 200,000)")
    ap.add_argument("--seed", type=int, default=150)
    a = ap.parse_args()
    with open(a.sizes) as fh:
        sizes = {r["genus"]: int(r["n_units"]) for r in csv.DictReader(fh, delimiter="\t")}
    genera = draw(sizes, a.target, a.seed)
    with open(a.out, "w") as fh:
        fh.writelines(g + "\n" for g in genera)
    units = sum(sizes[g] for g in genera)
    print(f"{len(genera):,} genera of {len(sizes):,}, {units:,} BINs of {sum(sizes.values()):,}; "
          f"largest {max(genera, key=sizes.get)} with {max(sizes[g] for g in genera):,}")


if __name__ == "__main__":
    main()
