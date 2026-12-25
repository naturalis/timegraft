"""List the genera of the calibration groups (#83) and the phylum to filter BOLD records by.

    python3 -I data/calibration/genera.py data/validation data/calibration

Reads ``split.tsv`` (the calibration set of #24, fixed in the Gate 0 file) and the tip mappings of each
calibration tree with a COI test marker, a mapping and a status other than ``dropped``. A genus belongs to a
group when at least one mapped ingroup tip of the tree is a species of it (COL XR name). Writes
``genera.tsv`` (group, tree class, phylum, genus, mapped tips) and one name list per phylum
(``genera_<Phylum>.txt``) for ``python -m timegraft.bcdm --taxon genus=@file``.

No test tree is read: Gate 1 metric 6 requires that #83 chooses settings on the calibration set only.
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

validation, out = Path(sys.argv[1]), Path(sys.argv[2])
split = list(csv.DictReader(open(validation / "split.tsv"), delimiter="\t"))
groups = [r for r in split if r["set"] == "calibration" and r["marker_test"] == "COI" and r["status"] != "dropped"
          and (validation / "mappings" / f"{r['id']}.tsv").exists()]
assert not any(r["set"] == "test" for r in groups)
rows, per_phylum = [], defaultdict(set)
for g in groups:
    tips = defaultdict(int)
    for t in csv.DictReader(open(validation / "mappings" / f"{g['id']}.tsv"), delimiter="\t"):
        if t["ingroup"] == "yes" and t["mapped"] == "yes" and t["col_name"]:
            tips[t["col_name"].split()[0]] += 1
    for genus, n in sorted(tips.items()):
        rows.append({"group": g["id"], "class": g["class"], "phylum": g["phylum"], "genus": genus, "mapped_tips": n})
        per_phylum[g["phylum"]].add(genus)
out.mkdir(parents=True, exist_ok=True)
with open(out / "genera.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for phylum, names in per_phylum.items():
    (out / f"genera_{phylum}.txt").write_text("\n".join(sorted(names)) + "\n")
print(f"{len(groups)} groups: " + ", ".join(f"{g['id']} ({g['class']})" for g in groups))
print(", ".join(f"{p}: {len(n)} genera" for p, n in sorted(per_phylum.items())))
