"""A finite saturation factor on the reference run (#136).

    PYTHONPATH=src python data/iberia/consistency/saturation/compare.py RESULTS OUT

RESULTS is the output folder of the reference run (``iberia-reference.tar.gz`` unpacked); OUT the folder to
write to. The crown age decision of every genus subtree is recomputed from its provenance (root-to-tip, rate,
stem age, TimeTree crown, units and species), which is all the decision depends on, with the configuration of
``config/config.yaml`` and the literature table of ``config/iberia.yaml``. The recomputation with the
infinite factor of the run is checked against the run first.

Candidate forms, each against the infinite factor of the run:

- ``cap<q>``: the factor stays at its value at q times the plateau from there on (the form adopted, q = 0.9);
- ``smooth<M>``: a hyperbolic blend f * M / (f + M - 1) that is 1 at zero distance and approaches M at the
  plateau, so it changes the factor below the plateau too.

Writes ``forms.tsv`` (per form: genera whose crown age or source changes, and whose upper bound changes),
``genera.tsv`` (every genus at or above 0.9 of the plateau, with the allowance before and after, the
decision, and the smallest factor at which its decision would change) and prints a summary.
"""

import csv
import glob
import math
import sys
from pathlib import Path
from unittest import mock

import dendropy
import yaml

import timegraft.dating as dating
from timegraft.build import crown_decision
from timegraft.calibrate import read_crown_table

ROOT = Path(__file__).resolve().parents[4]
results, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
crown_cfg = yaml.safe_load(open(ROOT / "config/config.yaml"))["markers"]["coi"]["crown_age"]
known = read_crown_table(ROOT / yaml.safe_load(open(ROOT / "config/iberia.yaml"))["crown_ages"])
plaus = crown_cfg["plausibility"]
PLATEAU, RATE_FACTOR, CAP = float(plaus["saturation"]), float(plaus["rate_factor"]), float(plaus["saturation_cap"])
FINITE = dating.saturation_factor  # the form of #136, before any patching
rows = [r for p in sorted(glob.glob(str(results / "subtrees/shard_*.tsv")))
        for r in csv.DictReader(open(p), delimiter="\t")]


def infinite(distance, plateau, cap=None):
    """The factor of the reference run, before #136."""
    if distance <= 0:
        return 1.0
    if distance >= plateau:
        return math.inf
    return -plateau * math.log(1 - distance / plateau) / distance


def capped(q):
    return lambda distance, plateau, cap=None: FINITE(distance, plateau, q)


def smooth(m):
    def factor(distance, plateau, cap=None):
        f = infinite(distance, plateau)
        return m if math.isinf(f) else f * m / (f + m - 1)
    return factor


def decide(factor):
    with mock.patch.object(dating, "saturation_factor", factor):
        got = {}
        for r in rows:
            d, rate, stem = float(r["root_to_tip"]), float(r["rate"]), float(r["stem_age"])
            tree = dendropy.Tree.get(data=f"(A:{d},B:{d});", schema="newick", rooting="force-rooted")
            got[r["genus"]] = dating.crown_age(
                r["genus"], stem, tree, known, method=crown_cfg["method"], rate=rate,
                cap_fraction=crown_cfg["cap_fraction"],
                suggested={r["genus"]: float(r["timetree_crown"])} if r["timetree_crown"] else {},
                timetree_bound=crown_cfg["timetree_bound"], estimate=crown_cfg["estimate"], plausibility=plaus,
                n_units=int(r["n_units"]), n_species=int(r["n_species"]) if r["n_species"] else None)
        return got


before = decide(infinite)
mismatch = [r["genus"] for r in rows if abs(before[r["genus"]].age - float(r["crown_age"])) > 1e-3
            or before[r["genus"]].source != r["crown_source"]]
print(f"{len(rows)} genus subtrees; recomputed with the infinite factor differs from the run for {len(mismatch)}")
if mismatch:
    sys.exit(f"recomputation does not reproduce the run: {mismatch[:5]}")

forms = {f"cap{q}": capped(q) for q in (0.8, 0.9, 0.95, 0.99)}
forms.update({f"smooth{m:.2f}": smooth(m) for m in (infinite(0.9 * PLATEAU, PLATEAU), infinite(0.99 * PLATEAU, PLATEAU))})
summary = []
for name, factor in forms.items():
    after = decide(factor)
    decision = [g for g in before if after[g].source != before[g].source or abs(after[g].age - before[g].age) > 1e-6]
    bound = [g for g in before if (after[g].upper_source, round(after[g].upper, 6))
             != (before[g].upper_source, round(before[g].upper, 6))]
    summary.append({"form": name, "factor_beyond_plateau": f"{factor(2 * PLATEAU, PLATEAU):.3f}",
                    "crown_changes": len(decision), "upper_bound_changes": len(bound),
                    "changed_genera": ";".join(decision)})
    print(f"{name:>12}: factor beyond the plateau {factor(2 * PLATEAU, PLATEAU):.2f}; crown age or source changes "
          f"for {len(decision)}, upper bound for {len(bound)}")

after = decide(capped(CAP))
detail = []
for r in rows:
    d = float(r["root_to_tip"])
    if d < CAP * PLATEAU:
        continue
    g, b, a = r["genus"], before[r["genus"]], after[r["genus"]]
    own, stem = d / float(r["rate"]), float(r["stem_age"])
    # the factor below which the decision would change: the TimeTree test flips where rate_factor * F falls below
    # the ratio; the barcode cap starts to move a stem midpoint where own * rate_factor * F falls below it
    if b.timetree_ratio is not None and b.plausibility != "implausible_young":
        critical, what = b.timetree_ratio / RATE_FACTOR, "timetree test"
    elif b.upper_source == "stem" and b.source == "midpoint":
        critical, what = math.sqrt(own * crown_cfg["cap_fraction"] * stem) / own / RATE_FACTOR, "barcode cap"
    else:
        critical, what = None, ""
    detail.append({
        "genus": g, "root_to_tip": f"{d:.4f}", "stem_age": f"{stem:.2f}", "barcode_age": f"{own:.2f}",
        "timetree_crown": r["timetree_crown"], "n_units": r["n_units"], "n_species": r["n_species"],
        "allowed_before": f"{RATE_FACTOR * infinite(d, PLATEAU):.2f}",
        "allowed_after": f"{RATE_FACTOR * FINITE(d, PLATEAU, CAP):.2f}",
        "crown_before": f"{b.age:.4f}", "crown_after": f"{a.age:.4f}",
        "source_before": b.source, "source_after": a.source,
        "upper_before": f"{b.upper:.2f} ({b.upper_source})", "upper_after": f"{a.upper:.2f} ({a.upper_source})",
        "decision_after": crown_decision(a, r["crown_basis"]),
        "factor_below_which_it_changes": "" if critical is None else f"{critical:.2f}", "check": what,
    })
detail.sort(key=lambda x: -float(x["root_to_tip"]))
for name, table in (("forms.tsv", summary), ("genera.tsv", detail)):
    with open(out / name, "w", newline="") as h:
        w = csv.DictWriter(h, list(table[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)
crit = [(float(x["factor_below_which_it_changes"]), x["genus"]) for x in detail if x["factor_below_which_it_changes"]]
print(f"{len(detail)} genera at or above {CAP} of the plateau ({sum(float(x['root_to_tip']) >= PLATEAU for x in detail)}"
      f" at or above it); with the cap at {CAP} the factor is {FINITE(1, PLATEAU, CAP):.3f}; "
      f"crown changes: {sum(x['crown_before'] != x['crown_after'] for x in detail)}; "
      f"upper bound changes: {sum(x['upper_before'] != x['upper_after'] for x in detail)}; the factor would have to "
      f"fall below {max(crit)[0]:.2f} ({max(crit)[1]}) to change a decision ({len(crit)} genera with a check that could)")
