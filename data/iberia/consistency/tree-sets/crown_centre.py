"""Is the point crown the median of the replicate crowns, for every genus of the reference run? (#144)

Usage, from the repository root, with the reference archive unpacked:

    python data/iberia/consistency/tree-sets/crown_centre.py <provenance.tsv> [replicates]

For each genus whose crown is drawn (genus_crowns, under the point stem, rate and root), the share of draws
below the point crown should be one half, up to sampling error; a genus whose draws are clipped at the barcode
cap (#79) passes if the point crown lies within its clipped mass. Prints, per crown distribution, the number of
genera whose share lies more than 3 and 4 sampling sd from one half, and the sd of those scores (1 if the
point crown is the median everywhere). Tolerance 1e-3 relative: the shard rounds the ages it records.
"""
import csv, math, statistics, sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "src"))
from timegraft import replicates as R
from timegraft.calibrate import read_crown_table

def merge(a, b):
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a

cfg = merge(yaml.safe_load(open(ROOT / "config/config.yaml")), yaml.safe_load(open(ROOT / "config/iberia.yaml")))
cc = cfg["markers"][cfg["marker"]]["crown_age"]
ctx = R.GenusContext(cc, read_crown_table(ROOT / cfg["crown_ages"]))
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["status"] == "subtree"]
N = int(sys.argv[2]) if len(sys.argv) > 2 else 4000
for distribution in R.CROWN_DISTRIBUTIONS:
    s = R.Settings.from_config({"n": N, "seed": 1, "crown_distribution": distribution, "sources": {"genus_crowns": True}})
    drawn, z_values, worst = 0, [], (0, None)
    for row in rows:
        point = float(row["crown_age"])
        crown = ctx.crown(row, float(row["stem_age"]), 1.0, float(row["root_to_tip"]))
        crown.age = point
        values = sorted(R.draw_crown(s, R.Draws(s, r, f"genus:{row['genus']}"), crown, float(row["stem_age"]),
                                     cc.get("cap_fraction", 0.9)) for r in s.replicates())
        if values[0] == values[-1]:
            continue
        drawn += 1
        # the share of draws below the point crown; one half if the point crown is the median. Its sampling sd
        # is 0.5 / sqrt(N), except where the cap clips half or more of the draws to the point crown itself
        below = sum(v < point * (1 - 1e-3) for v in values) / N
        at = sum(abs(v - point) <= point * 1e-3 for v in values) / N
        if at > 0.01:  # clipped: the point crown is the median if at least half the draws lie at or below it
            ok_z = 0.0 if below <= 0.5 <= below + at else (0.5 - below) / (0.5 / math.sqrt(N))
        else:
            ok_z = (below - 0.5) / (0.5 / math.sqrt(N))
        z_values.append(ok_z)
        if abs(ok_z) > abs(worst[0]):
            worst = (ok_z, row["genus"], row["crown_source"], round(below, 4), round(at, 4))
    z = z_values
    print(distribution, "genera drawn", drawn, "of", len(rows),
          "| |z| > 3:", sum(abs(x) > 3 for x in z), "| |z| > 4:", sum(abs(x) > 4 for x in z),
          "| sd of z", round(statistics.pstdev(z), 3), "| worst", worst, flush=True)
