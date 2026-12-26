"""Evaluate the release gate of the consistency layer (#56): every metric of GATE.md, with its status.

    python evaluate.py BENCH OUT [--version 3]

``--version 1`` evaluates the gate as declared for #56 (and as rerun for #89 and #73); ``--version 2`` the second
version of #74; ``--version 3`` (the default) the third of #104, which measures the PD metrics 1o, 6e and 6f on
paired samples (sections "Version 2" and "Version 3" of GATE.md).

BENCH holds ``main/results/iberia`` and ``branch/results/iberia`` (the two full runs), ``main_run.json`` and
``branch_run.json`` (time and memory), ``tests.txt`` (the last line of pytest) and ``exp/`` as
``run_experiments.sh`` leaves it. OUT gets ``metrics.tsv`` (the gate) and a table per experiment.

Where the default arm divides genera into graft units (#151), every metric about genera counts all of their parts
(``graft_pairs.py``; the rule per metric is in ``data/gates/gate-1b/GATE.md``). OUT then also gets
``graft_unit_pairs.tsv``, with every part against the whole genus of legacy, and ``graft_unit_bins.tsv``, with its BINs.

Every result has to be made from the files it is compared with (``provenance.py``). An arm of Gate 1b, whose default
arm has a configuration on top of the defaults, is judged only on a run opened with ``run_experiments.sh ... judged``.
On any other run, and on one of arm A0 made with ``collect``, the metrics go to ``metrics_not_judged.tsv``.
``judged.json`` is written last. What an earlier call left of the four files with the verdict is removed first.
"""

import argparse
import csv
import filecmp
import json
import random
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from benchlib import Backbone, PDTree, factor, fit_departs, paired_pd, quantile, read, rows_by_node, spearman, write
from graft_pairs import MARK, CrownPairs, Units, company, genus_name, pairs, worst_stem
from provenance import COLLECTING, RECORD, drawn, dump, read_record, verify

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("bench")
ap.add_argument("out")
ap.add_argument("--version", type=int, choices=(1, 2, 3), default=3)
ARGS = ap.parse_args()
BENCH, OUT, VERSION = Path(ARGS.bench), Path(ARGS.out), ARGS.version
MAIN, BRANCH, EXP = BENCH / "main/results/iberia", BENCH / "branch/results/iberia", BENCH / "exp"
SEEDS = [1, 2, 3, 4, 5]
HERE = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)
for name in ("judged.json", "decision.txt", "metrics.tsv", "metrics_not_judged.tsv"):
    (OUT / name).unlink(missing_ok=True)  # a verdict of an earlier call does not outlive one that is refused below
metrics = []

# refuse to evaluate incomplete experiments: a build is complete when backbone.py wrote seconds.txt
if (EXP / "failed.txt").exists():
    sys.exit(f"builds failed (see {EXP / 'failed.txt'}); rerun run_experiments.sh first")
for run in ("main", "branch"):
    meta = json.load(open(BENCH / f"{run}_run.json"))
    if meta.get("returncode") != 0:
        sys.exit(f"the full run of {run} failed (return code {meta.get('returncode')})")
REQUIRED = ["legacy_clean", "default_clean", "default_norequery", "repro/again", "repro/offline"] + [
    f"{kind}/s{seed}/{arm}" for kind in ("inject", "noise", "sub") for seed in SEEDS for arm in ("legacy", "default")]
if VERSION >= 2:  # the two injection variants are metrics from version 2 on (run_experiments.sh builds them)
    REQUIRED += [f"{kind}/s{seed}/{arm}" for kind in ("inject_own", "inject_name") for seed in SEEDS
                 for arm in ("legacy", "default")]
missing = [name for name in REQUIRED if not (EXP / name / "seconds.txt").exists()]
if missing:
    sys.exit(f"{len(missing)} builds are missing or incomplete, e.g. {missing[:3]}; rerun run_experiments.sh first")

# What the runs were made from. Benchmarks from before #262 have no records, and only ever had whole genera
RECORDED = (EXP / "default_clean" / RECORD).exists()
SPLITS = (BRANCH / "units/graft_units.tsv").exists()  # the option is on, whether or not it divided any genus
JUDGED = verify(BENCH) if RECORDED or SPLITS or (EXP / "judged.json").exists() else None
ARM = RECORDED and "overlay" in read_record(EXP / "default_clean" / RECORD)["inputs"]
GATE_1B = bool(ARM or SPLITS or JUDGED) or (EXP / COLLECTING).exists()
NOT_JUDGED = GATE_1B and not (JUDGED and not JUDGED["trial"])
if GATE_1B and VERSION != 3:
    sys.exit("Gate 1b is judged by version 3 of the release gate only")
if SPLITS or JUDGED:  # the metrics on the full run have to be about the same trees as the experiments
    parts = [(EXP / "default_clean" / f, BRANCH / "backbone" / f) for f in ("backbone.tre", "genera.tsv")]
    if (EXP / "downstream/clean/default").exists():
        parts += [(EXP / "downstream/clean/default" / f, BRANCH / f) for f in ("grafted.tre", "timegraft.tre")]
    for harness, workflow in parts:
        if not filecmp.cmp(harness, workflow, False):
            sys.exit(f"{workflow} is not {harness}: the full run was not made from the units of the experiments")

# The graft units of every run. Only the default arm may divide genera, and an injected error can change how
units_of = {"main": Units(MAIN / "units"), "legacy": Units(EXP / "legacy_units"), "default": Units(BRANCH / "units")}
units_of["main"].require_whole("the full run of legacy")
units_of["legacy"].require_whole("the legacy arm")
DIVIDED = units_of["default"].divided
INJECTIONS = [k for k in ("inject", "inject_own", "inject_name") if (EXP / k / "s5/default/seconds.txt").exists()]
for name in (f"{kind}/s{seed}" for kind in INJECTIONS for seed in SEEDS):
    own = EXP / name / "units"
    if SPLITS and not own.exists():
        sys.exit(f"{own} is missing: with divided genera, the units have to be divided again with the injected "
                 f"taxonomy")
    units_of[name] = Units(own) if own.exists() else units_of["default"]
if SPLITS or RECORDED:
    joined = {g: {g: frozenset().union(*p.values())} for g, p in units_of["default"].parts.items()}
    if units_of["legacy"].parts != joined:
        sys.exit(f"{EXP / 'legacy_units'} does not have the BINs of {BRANCH / 'units'} in whole genera")
    units_of["sub"] = [Units(EXP / f"sub/s{seed}/units") for seed in SEEDS]
    for seed, units in zip(SEEDS, units_of["sub"]):
        keep = drawn(units_of["default"].parts, seed)
        if units.parts != {g: p for g, p in units_of["default"].parts.items() if g in keep}:
            sys.exit(f"{units.folder} does not hold the genera drawn with seed {seed} as the full run has them")
    for name in ("default_clean", "default_norequery", "repro/again", "repro/offline",
                 *(f"noise/s{seed}/default" for seed in SEEDS)):
        units_of["default"].check_backbone(EXP / name)
    units_of["default"].check_backbone(BRANCH / "backbone")
    for seed, units in zip(SEEDS, units_of["sub"]):
        units.check_backbone(EXP / f"sub/s{seed}/default")
    for name in (f"{kind}/s{seed}" for kind in INJECTIONS for seed in SEEDS):
        units_of[name].check_backbone(EXP / name / "default")


def gate(number, name, legacy, default, threshold, passed, note=""):
    """Record a metric. passed: True or False for a must metric, None for a report, "not run" for a must
    metric whose experiment has not been run (version 2; see the decision rule in GATE.md)."""
    status = "report" if passed is None else ("not run" if passed == "not run" else ("pass" if passed else "FAIL"))
    metrics.append({"metric": number, "name": name, "legacy": legacy, "default": default, "threshold": threshold,
                    "status": status, "note": note})
    print(f"{number:>3} {status:6} {name}: legacy {legacy}; default {default}; threshold {threshold} {note}")


def fmt(x, digits=3):
    return "" if x is None else f"{x:.{digits}f}"


# 0. Soundness: the legacy settings on consistency-layer against the run from main ----------------------
main_bb, legacy_bb = Backbone(MAIN / "backbone/backbone.tre"), Backbone(EXP / "legacy_clean/backbone.tre")
a, b = main_bb.node_ages(), legacy_bb.node_ages()
same_tree = set(a) == set(b)
age_diff = max((abs(a[k] - b[k]) for k in a if k in b), default=0.0)
main_dec = {r["unit_id"]: r["decision"] for r in read(MAIN / "units/screened.tsv")}
legacy_dec = {r["unit_id"]: r["decision"] for r in read(EXP / "legacy_units/screened.tsv")}
main_crowns = {r["genus"]: r["crown_age"] for r in read(MAIN / "backbone/crown_ages.tsv") if r["crown_age"]}
legacy_crowns = {r["genus"]: r["crown_age"] for r in read(EXP / "legacy_clean/crown_ages.tsv") if r["crown_age"]}
crown_diff = sum(1 for g in set(main_crowns) | set(legacy_crowns)
                 if g not in main_crowns or g not in legacy_crowns
                 or abs(float(main_crowns[g]) - float(legacy_crowns[g])) > 1e-3)
gate("0", "legacy settings reproduce main", "",
     f"clades {'same' if same_tree else 'differ'}; largest age difference {age_diff:.4f} Ma; "
     f"{sum(main_dec.get(u) != d for u, d in legacy_dec.items())} of {len(legacy_dec)} screening decisions differ; "
     f"{crown_diff} of {len(main_crowns)} TimeTree crowns differ",
     "identical", same_tree and age_diff < 1e-3 and main_dec == legacy_dec and crown_diff == 0,
     f"backbone.tre byte-identical: {filecmp.cmp(MAIN / 'backbone/backbone.tre', EXP / 'legacy_clean/backbone.tre', False)}")

# the harness against the workflow: the default backbone of the full run and of backbone.py
default_bb, e2e_bb = Backbone(EXP / "default_clean/backbone.tre"), Backbone(BRANCH / "backbone/backbone.tre")
for name, bb in (("the full run of legacy", main_bb), ("the legacy arm", legacy_bb)):
    if any(MARK in g for g in bb.leaf):
        sys.exit(f"the backbone of {name} has graft units; it has to be run with whole genera")
harness_same = filecmp.cmp(EXP / "default_clean/backbone.tre", BRANCH / "backbone/backbone.tre", False)

genera = {r["genus"]: r for r in read(EXP / "default_clean/genera.tsv")}
klass = {genus_name(g): r["records_class"] for g, r in genera.items()}
phylum = {genus_name(g): r["records_phylum"] for g, r in genera.items()}

if DIVIDED:
    pair_rows = []
    for g in sorted(DIVIDED):
        for whole, part in pairs(units_of["legacy"], units_of["default"], g):
            x = legacy_bb.stem_age(whole) if whole in legacy_bb.leaf else None
            y = default_bb.stem_age(part) if part in default_bb.leaf else None
            pair_rows.append({"genus": g, "graft_unit": part, "n_bins": len(units_of["default"].parts[g][part]),
                              "in_legacy_backbone": x is not None, "in_default_backbone": y is not None,
                              "stem_legacy": fmt(x, 2), "stem_default": fmt(y, 2),
                              "factor": fmt(factor(x, y)) if x and y else ""})
    write(OUT / "graft_unit_pairs.tsv", pair_rows)
    write(OUT / "graft_unit_bins.tsv", [
        {"unit_id": u, "genus": g, "graft_unit": name, "genus_legacy": units_of["legacy"].leaf.get(u, "")}
        for g in sorted(DIVIDED) for name, own in units_of["default"].parts[g].items() for u in sorted(own)])
    print(f"    {len(DIVIDED)} genera divided into {len(pair_rows)} graft units, of which "
          f"{sum(not r['in_default_backbone'] for r in pair_rows)} have no place in the default backbone")

# 1a. Onchidella ------------------------------------------------------------------------------------------


def company_phyla(bb, genus):
    """The phyla next to a genus in the backbone; next to all of its parts if it is divided."""
    tips = [t for t in bb.leaf if genus_name(t) == genus]
    return Counter(phylum.get(g, "?") for g in {genus_name(o) for t in tips for o in company(bb, t)})


SET_ASIDE = ("other_genus", "isolated", "numt_like")


def unit_company(root, genus, all_units=False):
    """Where the units of a genus sit in the final tree of a run.

    Returns the phyla of the other genera in the smallest clade that holds every unit of the genus and at
    least one unit of another genus, whether the genus's units form a clade of their own, and how many
    units were taken. Every unit is taken, not one, so a genus whose units are split over the tree
    cannot pass on one of them. By default "the units of a genus" are those of its subtree, and the
    company is counted among units of other genera's subtrees: units set aside by screening are, by
    definition, not taken to belong to their genus, and are placed by nearest neighbour. The same holds for
    units set aside from their genus subtree in the genus stage (``subtrees/set_aside_*.tsv``: long branches,
    or units the root puts among the outgroup), which are placed the same way; they were left out from #73
    on, when ``rate_outlier_action: set_aside`` became the default (see "Changes after review" in REPORT.md).
    With ``all_units``, set-aside units count too.
    """
    import dendropy

    unit_genus = {r["unit_id"]: genus_name(r["genus"]) for r in read(root / "units/representatives.tsv")}
    decision = {r["unit_id"]: r["decision"] for r in read(root / "units/screened.tsv")}
    if not all_units:
        later = {r["unit_id"] for f in sorted((root / "subtrees").glob("set_aside_*.tsv")) for r in read(f)}
        unit_genus = {u: g for u, g in unit_genus.items() if decision.get(u) not in SET_ASIDE and u not in later}
    tree = dendropy.Tree.get(path=str(root / "timegraft.tre"), schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    present = {leaf.taxon.label for leaf in tree.leaf_node_iter() if unit_genus.get(leaf.taxon.label) == genus}
    if not present:
        return Counter(), None, 0
    node = tree.mrca(taxon_labels=sorted(present)) if len(present) > 1 else \
        tree.find_node_with_taxon_label(next(iter(present)))
    clade_of_own = {leaf.taxon.label for leaf in node.leaf_iter()} <= present
    while node is not None:
        others = {unit_genus.get(leaf.taxon.label, "") for leaf in node.leaf_iter()} - {genus, ""}
        if others:
            return Counter(phylum.get(g, "?") for g in others), clade_of_own, len(present)
        node = node.parent_node
    return Counter(), clade_of_own, len(present)


def describe(company, own, n):
    return f"{dict(company)} ({n} units, {'a clade' if own else 'not a clade'})"


legacy_on, default_on = unit_company(MAIN, "Onchidella"), unit_company(BRANCH, "Onchidella")
legacy_all, default_all = (unit_company(MAIN, "Onchidella", all_units=True),
                           unit_company(BRANCH, "Onchidella", all_units=True))
gate("1a", "Onchidella: genera next to the clade of all units of its subtree, in the final tree",
     describe(*legacy_on), describe(*default_on), "all Mollusca",
     bool(default_on[0]) and set(default_on[0]) == {"Mollusca"},
     f"with the units set aside by screening too: legacy {describe(*legacy_all)}, default {describe(*default_all)}; "
     f"backbone: legacy {dict(company_phyla(main_bb, 'Onchidella'))}, default {dict(company_phyla(e2e_bb, 'Onchidella'))}")

# 1b-1g. Injected misplacements -----------------------------------------------------------------------------
def injection(name):
    """Every injected genus of the replicates under EXP/name, and the side effects per replicate."""
    rows, collateral = [], []
    for seed in SEEDS:
        folder = EXP / f"{name}/s{seed}"
        units = {"default": units_of[f"{name}/s{seed}"], "legacy": units_of["legacy"]}
        clean_units = {"default": units_of["default"], "legacy": units_of["legacy"]}
        manifest = read(folder / "manifest.tsv")
        injected = {m["genus"] for m in manifest}
        conc = {r["genus"]: r for r in read(folder / "default/concordance.tsv")}
        gen = {r["genus"]: r for r in read(folder / "default/genera.tsv")}
        d_bb, l_bb = Backbone(folder / "default/backbone.tre"), Backbone(folder / "legacy/backbone.tre")
        for m in manifest:
            g = m["genus"]
            # a divided genus is as its worst part: flagged, or back in its class, only if every part is
            tested = [conc.get(p, {}) for p in units["default"].parts.get(g, {g: ()})]
            c = min(tested, key=lambda r: {"flag": 2, "review": 1}.get(r.get("concordance_flag"), 0))
            evaluable = max((r.get("n_evaluable") or "" for r in tested), key=lambda n: int(n or 0))

            def own_class(bb, arm):
                parts = units[arm].parts.get(g, {g: ()})
                if not any(p in bb.leaf for p in parts):
                    return None
                others = [company(bb, p) if p in bb.leaf else set() for p in parts]
                return all(near and all(klass.get(genus_name(o)) == klass[g] for o in near) for near in others)

            def stem_factor(bb, clean, arm):
                return worst_stem(bb, clean, pairs(units[arm], clean_units[arm], g))

            rows.append({
                **m, "n_evaluable": evaluable, "n_flags": c.get("n_flags", ""),
                "lineage_flag": c.get("lineage_flag", ""), "merged_flag": c.get("merged_flag", ""),
                "neighbour_flag": c.get("neighbour_flag", ""), "neighbour_hits": c.get("neighbour_hits", ""),
                "concordance_flag": c.get("concordance_flag", ""), "placement_action": c.get("placement_action", ""),
                "reanchor_target": gen.get(c.get("genus", g), {}).get("reanchor_target", ""),
                "default_in_backbone": all(p in d_bb.leaf for p in units["default"].parts.get(g, {g: ()})),
                "default_own_class": own_class(d_bb, "default"),
                "legacy_in_backbone": g in l_bb.leaf, "legacy_own_class": own_class(l_bb, "legacy"),
                "default_stem_factor": fmt(stem_factor(d_bb, default_bb, "default")),
                "legacy_stem_factor": fmt(stem_factor(l_bb, legacy_bb, "legacy")),
            })
        false_flags = list(dict.fromkeys(genus_name(g) for g, c in conc.items() if c["concordance_flag"] == "flag"
                                         and genus_name(g) not in injected and genus_name(g) != "Onchidella"))
        moved = {}
        for arm, bb, clean in (("legacy", l_bb, legacy_bb), ("default", d_bb, default_bb)):
            moves = [worst_stem(bb, clean, pairs(units[arm], clean_units[arm], g))
                     for g in units[arm].parts if g not in injected]
            moves = [f for f in moves if f is not None]  # None: a genus that is not in both backbones
            moved[arm] = sum(1 for f in moves if f > 1.10)
            moved[arm + "_n"] = len(moves)
        collateral.append({"seed": seed, "injected": len(manifest), "false_flags": len(false_flags),
                           "false_flag_genera": ";".join(false_flags),
                           "legacy_other_stems_moved": moved["legacy"], "legacy_other_genera": moved["legacy_n"],
                           "default_other_stems_moved": moved["default"], "default_other_genera": moved["default_n"]})
    return rows, collateral


def injection_summary(rows, collateral):
    flagged = [r for r in rows if r["concordance_flag"] == "flag"]
    corrected = [r for r in flagged if r["default_own_class"]]
    near = [r for r in corrected if r["default_stem_factor"] and float(r["default_stem_factor"]) <= 1.5]
    return {
        "injected": len(rows),
        "two_checks_evaluable": sum(1 for r in rows if r["n_evaluable"] and int(r["n_evaluable"]) >= 2),
        "flagged": len(flagged), "review": sum(1 for r in rows if r["concordance_flag"] == "review"),
        "back_in_own_class": len(corrected), "stem_within_1.5": len(near),
        "legacy_in_own_class": sum(1 for r in rows if r["legacy_own_class"]),
        "legacy_stem_within_1.5": sum(1 for r in rows if r["legacy_stem_factor"] and float(r["legacy_stem_factor"]) <= 1.5),
        "false_flags": sum(c["false_flags"] for c in collateral),
        "other_stems_moved_default": sum(c["default_other_stems_moved"] for c in collateral),
        "other_stems_moved_legacy": sum(c["legacy_other_stems_moved"] for c in collateral),
    }


rows, collateral = injection("inject")
write(OUT / "injection_genera.tsv", rows)
write(OUT / "injection_replicates.tsv", collateral)
flagged = [r for r in rows if r["concordance_flag"] == "flag"]
evaluable = [r for r in rows if r["n_evaluable"] and int(r["n_evaluable"]) >= 2]
corrected = [r for r in flagged if r["default_own_class"]]
for kind in ("phylum", "class"):
    sub = [r for r in rows if r["kind"] == kind]
    print(f"    injected to another {kind}: {len(sub)}; flagged {sum(r['concordance_flag'] == 'flag' for r in sub)}; "
          f"with two checks {sum(1 for r in sub if r in evaluable)}; "
          f"back in own class {sum(1 for r in sub if r['default_own_class'])}; "
          f"legacy in own class {sum(1 for r in sub if r['legacy_own_class'])}")
share = len([r for r in evaluable if r["concordance_flag"] == "flag"]) / len(evaluable) if evaluable else 0.0
gate("1b", "injected misplacements with two checks: flagged", "0 (no check)",
     f"{share:.3f} ({sum(r['concordance_flag'] == 'flag' for r in evaluable)} of {len(evaluable)})", ">= 0.90",
     share >= 0.90)
gate("1c", "injected misplacements, all: flagged", "0 (no check)",
     f"{len(flagged) / len(rows):.3f} ({len(flagged)} of {len(rows)})", ">= 0.50", len(flagged) / len(rows) >= 0.50)
share = len(corrected) / len(flagged) if flagged else 0.0
gate("1d", "flagged injected genera back in their own class",
     f"{sum(1 for r in rows if r['legacy_own_class'])} of {len(rows)} in own class",
     f"{share:.3f} ({len(corrected)} of {len(flagged)})", ">= 0.90", share >= 0.90)
mean_false = statistics.mean(c["false_flags"] for c in collateral)
gate("1e", "genera without an injected error flagged, per replicate", "",
     f"{mean_false:.1f} ({[c['false_flags'] for c in collateral]})", "<= 1", mean_false <= 1)
near = [r for r in corrected if r["default_stem_factor"] and float(r["default_stem_factor"]) <= 1.5]
share = len(near) / len(corrected) if corrected else 0.0
legacy_far = [r for r in rows if r["legacy_stem_factor"] and float(r["legacy_stem_factor"]) > 1.5]
gate("1f", "corrected genera with a stem age within 1.5 of the one without the error",
     f"{len(rows) - len(legacy_far)} of {len(rows)} injected within 1.5",
     f"{share:.3f} ({len(near)} of {len(corrected)})", ">= 0.80", share >= 0.80)
lm, dm = sum(c["legacy_other_stems_moved"] for c in collateral), sum(c["default_other_stems_moved"] for c in collateral)
gate("1g", "other genera whose stem age moves by more than 10%, five replicates together", lm, dm,
     "<= half of legacy", dm <= 0.5 * lm)

# The two variants added after the first results (not part of the gate): see run_posthoc.sh
variants = [{"injection": "merge (the gate)", **injection_summary(rows, collateral)}]
for name, label in (("inject_own", "merge, the host's own species left out of the merged taxon"),
                    ("inject_name", "name only: no merged NCBI ids, no species moved")):
    if (EXP / name / "s5/default/metadata.json").exists():
        v_rows, v_collateral = injection(name)
        write(OUT / f"{name}_genera.tsv", v_rows)
        variants.append({"injection": label, **injection_summary(v_rows, v_collateral)})
write(OUT / "injection_variants.tsv", variants)
for v in variants:
    print("   ", v)

if VERSION >= 2:
    # 1h-1m: the two variants as metrics (GATE.md, version 2). Same definitions as 1b/1c, 1d and 1f.
    summary = {v["injection"]: v for v in variants}

    def ratio(a, b):
        return (a / b if b else 0.0), f"{a / b if b else 0.0:.3f} ({a} of {b})"

    for (flag_no, back_no, stem_no), label, short, flag_min, stem_kind in (
            (("1h", "1i", "1j"), "merge, the host's own species left out of the merged taxon", "inject_own", 0.90, "must"),
            (("1k", "1l", "1m"), "name only: no merged NCBI ids, no species moved", "inject_name", 0.50, "report")):
        v = summary[label]
        share, text = ratio(v["flagged"], v["injected"])
        gate(flag_no, f"{short}: injected misplacements flagged", "0 (no check)", text, f">= {flag_min:.2f}", share >= flag_min, f"{v['two_checks_evaluable']} with two checks that can be evaluated")
        share, text = ratio(v["back_in_own_class"], v["flagged"])
        gate(back_no, f"{short}: flagged genera back in their own class",
             f"{v['legacy_in_own_class']} of {v['injected']} in own class", text, ">= 0.90", share >= 0.90)
        share, text = ratio(v["stem_within_1.5"], v["back_in_own_class"])
        gate(stem_no, f"{short}: corrected genera with a stem age within 1.5 of the one without the error",
             f"{v['legacy_stem_within_1.5']} of {v['injected']} injected within 1.5", text,
             ">= 0.80" if stem_kind == "must" else "none", share >= 0.80 if stem_kind == "must" else None,
             f"other stems moved: legacy {v['other_stems_moved_legacy']}, default {v['other_stems_moved_default']}")

# 2. Backbone conflicts ----------------------------------------------------------------------------------
lmeta = json.load(open(EXP / "legacy_clean/metadata.json"))["ages"]
dmeta = json.load(open(EXP / "default_clean/metadata.json"))["ages"]
lf, df = lmeta["final"], dmeta["final"]
gate("2a", "TimeTree calibrations off from the final age by more than 1.5", f"{lf['severe']} of {lf['n']}",
     f"{df['severe']} of {df['n']}", "<= half of legacy", df["severe"] <= 0.5 * lf["severe"],
     f"largest factor: legacy {lf['max_factor']}, default {df['max_factor']}; 90%: {lf['p90_factor']}, {df['p90_factor']}")
gate("2b", "RMS of calibration residuals over their uncertainty", lf["weighted_rms"], df["weighted_rms"],
     "lower than legacy", df["weighted_rms"] < lf["weighted_rms"])
final_tree = Backbone(BRANCH / "timegraft.tre")
gate("2c", "nodes older than their parent", f"backbone {main_bb.negative}",
     f"backbone {e2e_bb.negative}, final tree {final_tree.negative}", "0",
     e2e_bb.negative == 0 and final_tree.negative == 0)

# 3. Crown tails -----------------------------------------------------------------------------------------


def crown_tails(path):
    """How many genera have each kind of odd crown; a divided genus counts once, if any of its parts has it."""
    out = defaultdict(set)
    for r in read(path):
        if r.get("status", "subtree") != "subtree" or not r["crown_age"]:
            continue
        crown, genus = float(r["crown_age"]), genus_name(r["genus"])
        out["genera"].add(genus)
        if r.get("barcode_age"):
            ratio = crown / float(r["barcode_age"])
            for kind, odd in (("over20", ratio > 20), ("over10", ratio > 10),
                              ("young", r["crown_source"].startswith("timetree") and ratio < 1 / 3)):
                if odd:
                    out[kind].add(genus)
        if r.get("root_to_tip") and float(r["root_to_tip"]) < 0.02 and crown > 20:
            out["shallow_old"].add(genus)
    return Counter({kind: len(found) for kind, found in out.items()})


lt, dt = crown_tails(MAIN / "provenance.tsv"), crown_tails(BRANCH / "provenance.tsv")
gate("3a", "crown age more than 20 times the barcode age", lt["over20"], dt["over20"], "0", dt["over20"] == 0,
     f"of {lt['genera']} and {dt['genera']} genera with a subtree")
gate("3b", "crown age more than 10 times the barcode age", lt["over10"], dt["over10"], "fewer than legacy",
     dt["over10"] < lt["over10"])
gate("3c", "TimeTree crown used that is less than a third of the barcode age", lt["young"], dt["young"], "0",
     dt["young"] == 0)
gate("3d", "root-to-tip below 0.02 and crown above 20 Ma", lt["shallow_old"], dt["shallow_old"], "none", None)

# 4. Hold-out --------------------------------------------------------------------------------------------
holdout = OUT / "holdout.tsv"  # kept gzipped in the repository
subprocess.run([sys.executable, str(HERE.parent / "agefit/holdout.py"), str(EXP / "default_clean"), "50", str(holdout)],
               check=True, stdout=subprocess.DEVNULL)
errors = defaultdict(list)
for r in read(holdout):
    errors[r["method"]].append(factor(float(r["age"]), float(r["timetree_age"])))
lmed, dmed = statistics.median(errors["precedence"]), statistics.median(errors["fit"])
l90, d90 = quantile(errors["precedence"], 0.9), quantile(errors["fit"], 0.9)
gate("4a", "held-out TimeTree ages: median error factor", fmt(lmed), fmt(dmed), "<= legacy x 1.02", dmed <= lmed * 1.02,
     f"{len(errors['fit'])} held-out ages")
gate("4b", "held-out TimeTree ages: 90% quantile of the error factor", fmt(l90), fmt(d90), "<= legacy x 1.02",
     d90 <= l90 * 1.02)

# 5. Perturbations ----------------------------------------------------------------------------------------
norequery = Backbone(EXP / "default_norequery/backbone.tre")
nr = norequery.node_ages()
nr_diff = max(abs(nr[k] - v) for k, v in default_bb.node_ages().items())
moves = {arm: [] for arm in ("legacy", "default")}
stems = {arm: [] for arm in ("legacy", "default")}
noise_rows, pd_rho = [], {arm: [] for arm in ("legacy", "default")}
rng = random.Random(56)
genus_samples = None
for seed in SEEDS:
    for arm, clean in (("legacy", legacy_bb), ("default", norequery)):
        bb = Backbone(EXP / f"noise/s{seed}/{arm}/backbone.tre")
        ages, ref = bb.node_ages(), clean.node_ages()
        f = [factor(ages[k], ref[k]) for k in ages if k in ref and ref[k] > 0 and ages[k] > 0]
        moves[arm] += f
        s = [factor(bb.stem_age(g), clean.stem_age(g)) for g in bb.leaf if g in clean.leaf]
        stems[arm] += s
        # PD of genus samples on the backbone: is the ranking of samples the same with and without the noise?
        if genus_samples is None:
            tips_of = {arm: defaultdict(list) for arm in ("legacy", "default")}  # all parts of a divided genus
            for name, tree in (("legacy", legacy_bb), ("default", default_bb)):
                for tip in sorted(tree.leaf):
                    tips_of[name][genus_name(tip)].append(tip)
            pool = sorted(set(tips_of["legacy"]) & set(tips_of["default"]))
            genus_samples = [rng.sample(pool, 100) for _ in range(200)]
        t0, t1 = PDTree(EXP / ("legacy_clean" if arm == "legacy" else "default_norequery") / "backbone.tre"), \
            PDTree(EXP / f"noise/s{seed}/{arm}/backbone.tre")
        samples = [[tip for g in s_ for tip in tips_of[arm][g]] for s_ in genus_samples]
        rho = spearman([t0.pd(s_) for s_ in samples], [t1.pd(s_) for s_ in samples])
        pd_rho[arm].append(rho)
        noise_rows.append({"seed": seed, "arm": arm, "nodes": len(f), "same_clades": len(f) == len(ages),
                           "median_factor": fmt(statistics.median(f)), "p90_factor": fmt(quantile(f, 0.9)),
                           "share_over_1.5": fmt(sum(x > 1.5 for x in f) / len(f)),
                           "stem_p90_factor": fmt(quantile(s, 0.9)), "pd_rank_correlation": fmt(rho, 4)})
write(OUT / "noise.tsv", noise_rows)
l, d = quantile(moves["legacy"], 0.9), quantile(moves["default"], 0.9)
gate("5a", "ages perturbed: 90% quantile of the factor by which node ages move", fmt(l), fmt(d), "<= legacy x 1.05",
     d <= l * 1.05, f"medians {fmt(statistics.median(moves['legacy']))}, {fmt(statistics.median(moves['default']))}; "
                    f"default without re-queries differs from the default by at most {nr_diff:.4f} Ma")
l, d = (sum(x > 1.5 for x in moves[arm]) / len(moves[arm]) for arm in ("legacy", "default"))
gate("5b", "ages perturbed: share of node ages that move by more than 1.5", fmt(l), fmt(d), "<= legacy + 0.01",
     d <= l + 0.01, f"stems, 90% quantile: {fmt(quantile(stems['legacy'], 0.9))}, {fmt(quantile(stems['default'], 0.9))}")

moves = {arm: [] for arm in ("legacy", "default")}
stems = {arm: [] for arm in ("legacy", "default")}
sub_rows = []
for seed in SEEDS:
    for arm, clean in (("legacy", legacy_bb), ("default", default_bb)):
        bb = Backbone(EXP / f"sub/s{seed}/{arm}/backbone.tre")
        f = [factor(age, clean.mrca_age(tips)) for tips, age in bb.node_ages().items()
             if tips <= set(clean.leaf) and age > 0]
        s = []
        for g in bb.leaf:
            node = bb.parent[bb.leaf[g]]
            if bb.tips[node] <= set(clean.leaf) and bb.age[node] > 0:
                s.append(factor(bb.age[node], clean.mrca_age(bb.tips[node])))
        moves[arm] += f
        stems[arm] += s
        sub_rows.append({"seed": seed, "arm": arm, "genera": len(bb.leaf), "nodes": len(f),
                         "median_factor": fmt(statistics.median(f)), "p90_factor": fmt(quantile(f, 0.9)),
                         "share_over_1.5": fmt(sum(x > 1.5 for x in f) / len(f)),
                         "stem_p90_factor": fmt(quantile(s, 0.9)),
                         "stem_share_over_1.5": fmt(sum(x > 1.5 for x in s) / len(s))})
write(OUT / "subsample.tsv", sub_rows)
l, d = quantile(moves["legacy"], 0.9), quantile(moves["default"], 0.9)
gate("5c", "half the genera dropped: 90% quantile of the factor by which clade ages move", fmt(l), fmt(d),
     "<= legacy x 1.05", d <= l * 1.05,
     f"share over 1.5: {fmt(sum(x > 1.5 for x in moves['legacy']) / len(moves['legacy']))}, "
     f"{fmt(sum(x > 1.5 for x in moves['default']) / len(moves['default']))}")
l, d = quantile(stems["legacy"], 0.9), quantile(stems["default"], 0.9)
gate("5d", "half the genera dropped: the same for genus stem ages", fmt(l), fmt(d), "<= legacy x 1.05", d <= l * 1.05)

# 6. Diversity ---------------------------------------------------------------------------------------------
old, new = PDTree(MAIN / "timegraft.tre"), PDTree(BRANCH / "timegraft.tre")
unit_genus = {r["unit_id"]: genus_name(r["genus"]) for r in read(BRANCH / "units/representatives.tsv")}
shared = sorted(set(old.tip) & set(new.tip))
by_genus = defaultdict(list)
for u in shared:
    if u in unit_genus:
        by_genus[unit_genus[u]].append(u)
rng = random.Random(6)
all_genera, rich = sorted(by_genus), sorted(g for g, us in by_genus.items() if len(us) >= 5)
designs = {
    "150 units at random": [rng.sample(shared, 150) for _ in range(200)],
    "100 genera, one unit each": [[rng.choice(by_genus[g]) for g in rng.sample(all_genera, 100)] for _ in range(200)],
    "100 genera, five units each": [[u for g in rng.sample(rich, 100) for u in rng.sample(by_genus[g], 5)]
                                    for _ in range(200)],
}
pd_rows, rhos = [], []
for name, samples in designs.items():
    x, y = [old.pd(s) for s in samples], [new.pd(s) for s in samples]
    rho = spearman(x, y)
    rhos.append(rho)
    pd_rows.append({"design": name, "samples": len(samples), "rank_correlation": fmt(rho, 4),
                    "median_pd_legacy": fmt(statistics.median(x), 1), "median_pd_default": fmt(statistics.median(y), 1),
                    "median_ratio": fmt(statistics.median(b / a for a, b in zip(x, y)), 4),
                    "ratio_p05": fmt(quantile([b / a for a, b in zip(x, y)], 0.05), 4),
                    "ratio_p95": fmt(quantile([b / a for a, b in zip(x, y)], 0.95), 4)})
write(OUT / "pd.tsv", pd_rows)
gate("6a", "PD of the same samples on the two final trees: rank correlation", "",
     "; ".join(f"{r['design']}: {r['rank_correlation']}" for r in pd_rows), ">= 0.90 in each design", min(rhos) >= 0.90,
     f"{len(shared)} units in both trees; {len(old.tip)} and {len(new.tip)} tips")

# 6b. stem ages that differ between the runs, and whether the outputs say why
main_gen = {r["genus"]: r for r in read(MAIN / "backbone/genera.tsv")}
e2e_gen = {r["genus"]: r for r in read(BRANCH / "backbone/genera.tsv")}
row_of = rows_by_node(e2e_bb.tree, read(BRANCH / "backbone/node_ages.tsv"))
legacy_anchor = {r["genus"]: r.get("anchor_node", "") for r in read(EXP / "legacy_clean/genera.tsv")}
cause_rows = []
for g in sorted(e2e_bb.leaf):
    whole = genus_name(g)  # legacy has every genus whole, so each part of a divided one is compared with that
    if whole not in main_bb.leaf:
        continue
    f = factor(e2e_bb.stem_age(g), main_bb.stem_age(whole))
    if f <= 1.10:
        continue
    r = e2e_gen[g]
    causes = ["divided"] if whole in DIVIDED else []
    if r.get("placement_action") in ("reanchored",):
        causes.append("reanchored")
    if r.get("anchor_node", "") != legacy_anchor.get(whole, ""):
        causes.append("anchor")
    if r.get("join_ncbi_source") == "col" and r.get("join_ncbi_id") != main_gen.get(whole, {}).get("ncbi_id"):
        causes.append("identifier")
    fitted, nearest = fit_departs(e2e_bb, row_of, g)
    if fitted:
        causes.append("fit_on_path")
    cause_rows.append({"genus": g, "stem_legacy": fmt(main_bb.stem_age(whole), 2), "stem_default": fmt(e2e_bb.stem_age(g), 2),
                       "factor": fmt(f), "causes": ";".join(causes), "fit_at_nearest_dated_ancestor": nearest})
for g in sorted(DIVIDED):  # a part that only one of the two backbones has is a changed stem without a cause
    for whole, part in pairs(units_of["main"], units_of["default"], g):
        if (whole in main_bb.leaf) != (part in e2e_bb.leaf):
            cause_rows.append({"genus": part, "factor": "inf", "causes": "", "fit_at_nearest_dated_ancestor": False,
                               "stem_legacy": fmt(main_bb.stem_age(whole), 2) if whole in main_bb.leaf else "",
                               "stem_default": fmt(e2e_bb.stem_age(part), 2) if part in e2e_bb.leaf else ""})
write(OUT / "stem_changes.tsv", cause_rows)
n_changed = len(cause_rows)
with_cause = sum(1 for r in cause_rows if r["causes"])
strict = sum(1 for r in cause_rows if r["causes"].replace("fit_on_path", "").strip(";") or r["fit_at_nearest_dated_ancestor"])
share = with_cause / n_changed if n_changed else 1.0
if VERSION == 1:
    gate("6b", "stem ages that differ by more than 10%: share with a recorded cause", "",
         f"{share:.3f} ({with_cause} of {n_changed})", ">= 0.90", share >= 0.90,
         f"counting a fitted age only at the nearest dated ancestor: {strict} of {n_changed}; "
         f"causes: {dict(Counter(c for r in cause_rows for c in r['causes'].split(';') if c))}")
else:
    # version 2: each changed stem followed to the nodes that moved it (#84), on the two clean backbones of the
    # harness (the full run of legacy predates the columns this needs; metric 0 and 7c tie the clean backbones
    # to the full runs)
    import compare_backbones as cb

    traced_rows = cb.compare(cb.Backbone(EXP / "legacy_clean"), cb.Backbone(EXP / "default_clean"), 1.10)
    write(OUT / "stem_causes.tsv", traced_rows)
    n_traced = sum(1 for r in traced_rows if r["traced"] == "yes")
    share = n_traced / len(traced_rows) if traced_rows else 1.0
    gate("6b", "stem ages that differ by more than 10% (clean backbones): share traced to a cause", "",
         f"{share:.3f} ({n_traced} of {len(traced_rows)})", ">= 0.95", share >= 0.95,
         f"causes: {dict(Counter(c for r in traced_rows for c in r['causes'].split(';') if c))}; "
         f"untraced: {';'.join(r['genus'] for r in traced_rows if r['traced'] != 'yes') or 'none'}")
l, d = statistics.mean(pd_rho["legacy"]), statistics.mean(pd_rho["default"])
gate("6c", "backbone PD of genus samples: rank correlation with and without perturbed ages", fmt(l, 4), fmt(d, 4),
     ">= legacy - 0.01", d >= l - 0.01)
gate("6d", "PD ratio default over legacy, and total tree length", fmt(old.total, 0),
     f"{fmt(new.total, 0)} ({new.total / old.total - 1:+.1%}); "
     + "; ".join(f"{r['design']}: {r['median_ratio']}" for r in pd_rows), "none", None)

# The two full runs side by side (report only)
prov = {arm: {r["genus"]: r for r in read(root / "provenance.tsv")} for arm, root in (("legacy", MAIN), ("default", BRANCH))}
placed = {arm: Counter(r["status"] for r in read(root / "units_placed.tsv")) for arm, root in (("legacy", MAIN), ("default", BRANCH))}
decisions = {"legacy": Counter(main_dec.values()),
             "default": Counter(r["decision"] for r in read(BRANCH / "units/screened.tsv"))}
in_both = CrownPairs(MAIN, units_of["main"], BRANCH, units_of["default"])
crown_pairs = [pair for g in units_of["main"].parts for pair in in_both.of(g)]
crown_factor = [factor(x, y) for x, y in crown_pairs]
side = []


def add(quantity, legacy, default):
    side.append({"quantity": quantity, "legacy": legacy, "default": default})


add("genera in the backbone", len(main_bb.leaf), len(e2e_bb.leaf))
add("backbone nodes", len(main_bb.by_tips), len(e2e_bb.by_tips))
for arm_stat in ("subtree", "single_unit"):
    add(f"genera: {arm_stat}", *(sum(1 for r in prov[arm].values() if r["status"] == arm_stat) for arm in ("legacy", "default")))
add("units set aside by screening", *(decisions[arm]["other_genus"] + decisions[arm]["isolated"] for arm in ("legacy", "default")))
add("units in genus subtrees", *(sum(int(r["n_units"]) for r in prov[arm].values() if r["status"] == "subtree")
                                 for arm in ("legacy", "default")))
add("genera with units on the wrong side of the root",
    *(sum(1 for r in prov[arm].values() if r.get("violations") and int(r["violations"]) > 0) for arm in ("legacy", "default")))
add("units of a genus among its outgroup",
    *(sum(len(r["misplaced"].split(";")) for r in prov[arm].values() if r.get("misplaced")) for arm in ("legacy", "default")))
add("crown age from TimeTree", *(sum(1 for r in prov[arm].values() if r.get("crown_source") == "timetree") for arm in ("legacy", "default")))
add("TimeTree crown demoted to a bound", "", sum(1 for r in prov["default"].values() if r.get("crown_source") == "midpoint_timetree_demoted"))
add("sum of crown ages, genera with a subtree in both (Ma)", *(fmt(sum(pair[i] for pair in crown_pairs), 0) for i in (0, 1)))
add("median crown age (Ma)", *(fmt(statistics.median(pair[i] for pair in crown_pairs), 2) for i in (0, 1)))
add("crown ages that differ by more than 10%", "", sum(f > 1.10 for f in crown_factor))
add("crown ages that differ by more than a factor 1.5", "", sum(f > 1.5 for f in crown_factor))
add("genus stems that differ by more than 10%", "", len(cause_rows))
add("genus stems that differ by more than a factor 1.5", "", sum(float(r["factor"]) > 1.5 for r in cause_rows))
add("units placed next to their nearest unit", placed["legacy"]["placed"], placed["default"]["placed"])
add("units on the stem of their genus", placed["legacy"]["genus_stem"], placed["default"]["genus_stem"])
add("units not placed", placed["legacy"]["unplaced"], placed["default"]["unplaced"])
add("tips of the final tree", len(old.tip), len(new.tip))
add("total branch length of the final tree (Ma)", fmt(old.total, 0), fmt(new.total, 0))
add("units flagged numt_like", "", sum(1 for r in read(BRANCH / "units/screened.tsv") if r.get("translation") == "numt_like"))
add("units listed as long branches", "", sum(len(r["rate_outliers"].split(";")) for r in prov["default"].values() if r.get("rate_outliers")))
if DIVIDED:  # the counts of genera and stems above are then of graft units
    add("genera divided into graft units", 0, len(DIVIDED))
    add("graft units of divided genera", 0, sum(len(units_of["default"].parts[g]) for g in DIVIDED))
write(OUT / "end_to_end.tsv", side)

# Ablation: one feature switched back at a time, against the default backbone (report only)
ablation = []
d_crowns = {r["genus"]: r["crown_age"] for r in read(EXP / "default_clean/crown_ages.tsv")}
for name in ("identifiers_from_ott", "no_reanchoring", "mrca_anchoring", "precedence_ages", "global_crowns"):
    folder = EXP / "ablate" / name
    if not (folder / "metadata.json").exists():
        continue
    bb = Backbone(folder / "backbone.tre")
    shared_genera = [g for g in bb.leaf if g in default_bb.leaf]
    f = [factor(bb.stem_age(g), default_bb.stem_age(g)) for g in shared_genera]
    crowns = {r["genus"]: r["crown_age"] for r in read(folder / "crown_ages.tsv")}
    meta = json.load(open(folder / "metadata.json"))["ages"]["final"]
    ablation.append({"switched_back": name, "genera": len(bb.leaf),
                     "clades_not_in_default": len(set(bb.node_ages()) - set(default_bb.node_ages())),
                     "stems_moved_over_10pct": sum(x > 1.10 for x in f), "stems_moved_over_1.5": sum(x > 1.5 for x in f),
                     "calibrations_off_by_1.5": meta["severe"], "weighted_rms": meta["weighted_rms"],
                     "timetree_crowns_changed": sum(1 for g in set(crowns) | set(d_crowns)
                                                    if crowns.get(g, "") != d_crowns.get(g, ""))})
write(OUT / "ablation.tsv", ablation)

# 7. Operations ------------------------------------------------------------------------------------------
lrun, drun = json.load(open(BENCH / "main_run.json")), json.load(open(BENCH / "branch_run.json"))


def rule_seconds(root):
    out = {}
    for path in (root / ".snakemake/metadata").iterdir():
        try:
            meta = json.load(open(path))
        except (OSError, ValueError):
            continue
        if meta.get("rule") and meta.get("endtime"):
            out.setdefault(meta["rule"], set()).add(round(meta["endtime"] - meta["starttime"], 1))
    return {rule: round(sum(times), 1) for rule, times in out.items()}


lsec, dsec = rule_seconds(BENCH / "main"), rule_seconds(BENCH / "branch")
write(OUT / "runtime.tsv", [{"rule": rule, "legacy_seconds": lsec.get(rule, ""), "default_seconds": dsec.get(rule, "")}
                            for rule in sorted(set(lsec) | set(dsec))]
      + [{"rule": "whole run (wall)", "legacy_seconds": lrun["seconds"], "default_seconds": drun["seconds"]},
         {"rule": "peak memory (MB)", "legacy_seconds": lrun["peak_rss_mb"], "default_seconds": drun["peak_rss_mb"]},
         {"rule": "peak memory of the process tree, sampled every 0.2 s (MB)",
          "legacy_seconds": lrun.get("peak_tree_rss_mb", ""), "default_seconds": drun.get("peak_tree_rss_mb", "")},
         {"rule": "peak memory of the largest single process, exact (MB)",
          "legacy_seconds": lrun.get("max_single_process_mb", ""), "default_seconds": drun.get("max_single_process_mb", "")}])
ratio = drun["seconds"] / lrun["seconds"]
gate("7a", "wall time of the full run (minutes)", fmt(lrun["seconds"] / 60, 1), fmt(drun["seconds"] / 60, 1),
     "<= 1.5 x legacy", ratio <= 1.5 and drun["returncode"] == 0 and lrun["returncode"] == 0, f"ratio {ratio:.2f}")
memory_note = (f"largest single process {lrun.get('max_single_process_mb')} and {drun.get('max_single_process_mb')}; "
               f"process tree sampled every 0.2 s {lrun.get('peak_tree_rss_mb')} and {drun.get('peak_tree_rss_mb')}")
if VERSION == 1:
    gate("7b", "peak memory of the full run (MB)", lrun["peak_rss_mb"], drun["peak_rss_mb"], "<= 1.5 x legacy and < 7000",
         drun["peak_rss_mb"] <= 1.5 * lrun["peak_rss_mb"] and drun["peak_rss_mb"] < 7000, memory_note)
else:
    gate("7b", "peak memory of the full run (MB)", lrun["peak_rss_mb"], drun["peak_rss_mb"], "< 2000",
         drun["peak_rss_mb"] < 2000, memory_note)
FILES = ("backbone.tre", "node_ages.tsv", "genera.tsv", "crown_ages.tsv", "concordance.tsv")
again = {f: filecmp.cmp(EXP / "default_clean" / f, EXP / "repro/again" / f, False) for f in FILES}
workflow = {f: filecmp.cmp(EXP / "default_clean" / f, BRANCH / "backbone" / f, False) for f in FILES}
screen_same = filecmp.cmp(EXP / "default_units_again/screened.tsv", BRANCH / "units/screened.tsv", False)
gate("7c", "backbone and screening rebuilt: byte-identical", "",
     f"backbone again: {sum(again.values())} of {len(FILES)} files; harness against workflow: "
     f"{sum(workflow.values())} of {len(FILES)}; screening: {'identical' if screen_same else 'differs'}", "identical",
     all(again.values()) and all(workflow.values()) and screen_same,
     "; ".join(f for f, same in {**again, **{k + ' (workflow)': v for k, v in workflow.items()}}.items() if not same))
offline_ok = (EXP / "repro/offline/metadata.json").exists()
offline = {f: offline_ok and filecmp.cmp(EXP / "default_clean" / f, EXP / "repro/offline" / f, False) for f in FILES}
gate("7d", "backbone rebuilt with the network blocked", "",
     f"{'built' if offline_ok else 'failed'}; {sum(offline.values())} of {len(FILES)} files identical",
     "succeeds, identical", offline_ok and all(offline.values()))
tests = (BENCH / "tests.txt").read_text().strip() if (BENCH / "tests.txt").exists() else "not run"
gate("7e", "test suite", "", tests, "passes", "passed" in tests and "failed" not in tests and "error" not in tests)
if VERSION >= 2:
    gate("7f", "peak memory of the full run, default over legacy", "", f"{drun['peak_rss_mb'] / lrun['peak_rss_mb']:.2f}",
         "none", None)

if VERSION >= 2:
    # 8. Rooting (version 2) -----------------------------------------------------------------------------
    def rooting(rows):
        # genera are counted once, whether divided or not
        wrong = len({genus_name(g) for g, r in rows.items() if r.get("violations") and int(r["violations"]) > 0})
        outgroup = sum(len(r["misplaced"].split(";")) for r in rows.values() if r.get("misplaced"))
        strong = set()
        for g, r in rows.items():
            lo, hi = r.get("crown_age_min", ""), r.get("crown_age_max", "")
            if lo and hi and float(lo) > 0 and float(hi) / float(lo) >= 1.25:
                strong.add(genus_name(g))
        return wrong, outgroup, len(strong)

    lr, dr = rooting(prov["legacy"]), rooting(prov["default"])
    gate("8a", "genera with units on the wrong side of the root", lr[0], dr[0], "<= legacy x 1.05", dr[0] <= lr[0] * 1.05)
    gate("8b", "units of a genus among its outgroup", lr[1], dr[1], "<= legacy x 1.05", dr[1] <= lr[1] * 1.05)
    gate("8c", "crowns that depend strongly on the root (range of 1.25 or more)", lr[2], dr[2], "none", None)

    # Downstream: the experiments carried through the genus stage (#81; version 2) ---------------------------
    DOWN, DOWN_SEEDS = EXP / "downstream", [1, 2]
    needed = [DOWN / "clean" / arm for arm in ("legacy", "default")] + [
        DOWN / kind / f"s{seed}" / arm for kind in ("inject", "noise", "sub") for seed in DOWN_SEEDS
        for arm in ("legacy", "default")]
    DOWN_FILES = ("provenance.tsv", "timegraft.tre", "units/representatives.tsv")  # per run, as GATE.md lays out
    ready = all((d / f).exists() for d in needed for f in DOWN_FILES)
    if DOWN.exists() and not ready:  # begun but not finished: refuse, as for the backbone experiments
        sys.exit(f"the downstream runs in {DOWN} are incomplete; finish them first")
    DOWN_METRICS = [
        ("1n", "injection carried through: corrected genera with a crown age within 1.5 of the clean run", ">= 0.80"),
        ("1o", "injection carried through: PD rank correlation with the clean final tree", ">= legacy - 0.01 per design"),
        ("5e", "ages perturbed, carried through: 90% quantile of the factor by which crown ages move", "<= legacy x 1.05"),
        ("5f", "half the genera dropped, carried through: the same", "<= legacy x 1.05"),
        ("6e", "ages perturbed, carried through: PD rank correlation with the clean final tree",
         ">= legacy - 0.01 per design"),
        ("6f", "half the genera dropped, carried through: the same", ">= legacy - 0.01 per design"),
    ]
    if not ready:
        for number, name, threshold in DOWN_METRICS:
            # GATE.md: once the harness exists (downstream.py, #81), a downstream metric that was not run fails
            if (HERE / "downstream.py").exists():
                gate(number, name, "", "", threshold, False, f"not run: {DOWN} is absent; run run_downstream.sh")
            else:
                gate(number, name, "", "", threshold, "not run", f"needs the downstream harness of #81 ({DOWN} is absent)")
    else:
        down_units = {}
        for arm in ("legacy", "default"):
            down_units.update({r["unit_id"]: genus_name(r["genus"])
                               for r in read(DOWN / "clean" / arm / "units/representatives.tsv")})

        if SPLITS or RECORDED:  # each run on the units of its experiment
            for folder in needed:
                kind, arm = folder.relative_to(DOWN).parts[0], folder.name
                units = units_of["legacy" if arm == "legacy" else "default"]
                keep = drawn(units.parts, folder.parent.name[1:]) if kind == "sub" else None
                if arm == "default" and kind == "inject":
                    units = units_of[f"inject/{folder.parent.name}"]
                used = {r["unit_id"]: r["genus"] for r in read(folder / "units/representatives.tsv")}
                if used != {u: g for u, g in units.leaf.items() if keep is None or genus_name(g) in keep}:
                    sys.exit(f"{folder} was not made from the units in {units.folder}")

        def pd_designs(path_a, path_b):
            """Rank correlation of PD on two final trees for the three designs of 6a, drawn as 6a draws them
            from the units in both trees (seed 6)."""
            ta, tb = PDTree(path_a), PDTree(path_b)
            both = sorted(set(ta.tip) & set(tb.tip))
            genus_units = defaultdict(list)
            for u in both:
                if u in down_units:
                    genus_units[down_units[u]].append(u)
            r = random.Random(6)
            names, many = sorted(genus_units), sorted(g for g, us in genus_units.items() if len(us) >= 5)
            draws = {
                "150 units at random": [r.sample(both, 150) for _ in range(200)],
                "100 genera, one unit each": [[r.choice(genus_units[g]) for g in r.sample(names, 100)]
                                              for _ in range(200)],
                "100 genera, five units each": [[u for g in r.sample(many, 100) for u in r.sample(genus_units[g], 5)]
                                                for _ in range(200)],
            }
            return {name: spearman([ta.pd(x) for x in samples], [tb.pd(x) for x in samples])
                    for name, samples in draws.items()}

        down_rows = []
        crown_moves = {kind: {arm: [] for arm in ("legacy", "default")} for kind in ("inject", "noise", "sub")}
        pd_by = {kind: {arm: defaultdict(list) for arm in ("legacy", "default")} for kind in ("inject", "noise", "sub")}
        corrected_crowns = []
        for kind in ("inject", "noise", "sub"):
            for seed in DOWN_SEEDS:
                for arm in ("legacy", "default"):
                    run, clean = DOWN / kind / f"s{seed}" / arm, DOWN / "clean" / arm
                    own = units_of["legacy"] if arm == "legacy" else units_of["default"]
                    other = units_of[f"inject/s{seed}"] if (kind, arm) == ("inject", "default") else own
                    both = CrownPairs(clean, own, run, other)
                    f = [factor(y, x) for g in own.parts for x, y in both.of(g) if x > 0 and y > 0]
                    crown_moves[kind][arm] += f
                    rhos = pd_designs(clean / "timegraft.tre", run / "timegraft.tre")
                    for design, rho in rhos.items():
                        pd_by[kind][arm][design].append(rho)
                    if kind == "inject" and arm == "default":
                        for r in rows:
                            if str(r["seed"]) == str(seed) and r["concordance_flag"] == "flag" and r["default_own_class"]:
                                corrected_crowns.append(both.factor(r["genus"]))
                    down_rows.append({"experiment": kind, "seed": seed, "arm": arm, "genera_compared": len(f),
                                      "crown_median_factor": fmt(statistics.median(f)) if f else "",
                                      "crown_p90_factor": fmt(quantile(f, 0.9)) if f else "",
                                      **{f"pd_{d}": fmt(rho, 4) for d, rho in rhos.items()}})
        write(OUT / "downstream.tsv", down_rows)
        known = [x for x in corrected_crowns if x is not None]
        near = sum(1 for x in known if x <= 1.5)
        share = near / len(known) if known else 0.0
        gate("1n", DOWN_METRICS[0][1], "", f"{share:.3f} ({near} of {len(known)})", ">= 0.80", share >= 0.80,
             f"{len(corrected_crowns) - len(known)} corrected genera without a crown age in both runs")

        PAIRED_DRAWS = 1000  # GATE.md, version 3

        def pd_gate(number, name, kind):
            if VERSION >= 3:
                # the same samples for both settings, from the units in all four trees (#104)
                clean_trees = {arm: PDTree(DOWN / "clean" / arm / "timegraft.tre") for arm in ("legacy", "default")}
                replicates = [{arm: PDTree(DOWN / kind / f"s{seed}" / arm / "timegraft.tre")
                               for arm in ("legacy", "default")} for seed in DOWN_SEEDS]
                means = paired_pd(clean_trees, replicates, down_units, 6, PAIRED_DRAWS)
                name = f"{name} (paired samples, {PAIRED_DRAWS} per design)"
            else:
                means = {arm: {d: statistics.mean(v) for d, v in pd_by[kind][arm].items()}
                         for arm in ("legacy", "default")}
            gate(number, name, "; ".join(f"{d}: {fmt(v, 4)}" for d, v in means["legacy"].items()),
                 "; ".join(f"{d}: {fmt(v, 4)}" for d, v in means["default"].items()), ">= legacy - 0.01 per design",
                 all(means["default"][d] >= means["legacy"][d] - 0.01 for d in means["legacy"]))

        def crown_gate(number, name, kind):
            l, d = quantile(crown_moves[kind]["legacy"], 0.9), quantile(crown_moves[kind]["default"], 0.9)
            gate(number, name, fmt(l), fmt(d), "<= legacy x 1.05", d <= l * 1.05)

        pd_gate("1o", DOWN_METRICS[1][1], "inject")
        crown_gate("5e", DOWN_METRICS[2][1], "noise")
        crown_gate("5f", DOWN_METRICS[3][1], "sub")
        pd_gate("6e", DOWN_METRICS[4][1], "noise")
        pd_gate("6f", DOWN_METRICS[5][1], "sub")

    def order(m):
        number = m["metric"]
        return int(number[0]), number[1:]

    metrics.sort(key=order)

write(OUT / ("metrics_not_judged.tsv" if NOT_JUDGED else "metrics.tsv"), metrics)
must = [m for m in metrics if m["status"] != "report"]
failed = [m["metric"] for m in must if m["status"] == "FAIL"]
passing = sum(1 for m in must if m["status"] == "pass")
not_run_note = "" if passing + len(failed) == len(must) else f"; not run: {len(must) - passing - len(failed)}"
print(f"\n{passing} of {len(must)} must metrics pass; failed: {failed or 'none'}{not_run_note}")
if VERSION >= 2:
    # the decision rule of version 2: families 0 and 5 to 8 guard against harm, 1 to 4 test what the layer is for
    not_run = [m["metric"] for m in must if m["status"] == "not run"]
    guard = [n for n in failed if int(n[0]) == 0 or int(n[0]) >= 5]
    decision = "hold" if guard else ("ship as an option" if failed else "ship as default")
    because = (f"failed: {', '.join(guard)}" if guard else f"failed: {', '.join(failed)}" if failed
               else "every must metric that was run passes")
    if not_run:
        because += f"; reached without {', '.join(not_run)} (not run)"
    line = f"decision (version {VERSION}): {decision} ({because})"
    if NOT_JUDGED:
        line = f"NOT JUDGED, as this is not a run with run_experiments.sh ... judged; it would be: {line}"
    print(line)
    (OUT / "decision.txt").write_text(line + "\n")
# last, and in one step: it is there only if everything above was reached and written
dump(OUT / "judged.json", {"judged": bool(JUDGED) and not NOT_JUDGED, "run": JUDGED})
