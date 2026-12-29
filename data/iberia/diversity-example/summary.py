"""One table of all measures of the example (#65): ``python summary.py FOLDER REPRESENTATIVES > summary.tsv``.

FOLDER holds what ``timegraft.sample_pd`` and ``examples/sample_diversity.R`` wrote. Per measure and sample, or pair of
samples: the value on the point tree, and the median and 95% interval over the replicates, to four figures. ``bins`` and
``genera`` are of the sample's BINs in the tree, with the genus that ``units/representatives.tsv`` of the run has for them.
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def short(text):
    return f"{float(text):.4g}" if text not in ("", "NA", "nan") else ""


def main():
    folder, records = Path(sys.argv[1]), Path(sys.argv[2])
    genus = {r["unit_id"]: r["genus"] for r in read(records)}
    units = defaultdict(set)
    for r in read(folder / "sample_tips.tsv"):
        units[r["sample"]].add(r["unit_id"])
    print("measure", "sample", "sample_b", "point", "median", "lower", "upper", "replicates", sep="\t")
    for sample, found in units.items():
        print("bins", sample, "", len(found), "", "", "", "", sep="\t")
        print("genera", sample, "", len({genus.get(u) for u in found} - {None, ""}), "", "", "", "", sep="\t")
    for name in ("diversity.tsv", "diversity_r.tsv"):
        for r in read(folder / name):
            print(r["metric"], r["sample"], r["sample_b"], *(short(r[c]) for c in ("point", "median", "lower", "upper")),
                  r["replicates"], sep="\t")


if __name__ == "__main__":
    main()
