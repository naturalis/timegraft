"""Compare the modes of ages.node_check on the Iberian backbone, all scored from one frozen cache (#204).

    SEEDS="1 2 ..." NOISE="1 2 ..." python compare_204.py EXP OUT_DIR MODE [MODE ...]

EXP holds one folder per mode as ``run204.sh`` makes it (``clean``, ``s<seed>``, and ``n1`` to ``n5`` where
present). The first mode is the control (``report``). Writes to OUT_DIR:

- ``modes.tsv``, one column per mode:
  - the use of each answer, and the coverage (calibrations of the clean build against its answers);
  - 2a, 2b of the clean build (``metadata.json``; they count only what each mode fits, so they are not
    comparable between modes whose calibrations differ);
  - the bounds: total, in use, calibrating, merged into an ancestor, and over all builds whether every fit
    settled and the largest factor by which a bound in use is broken;
  - 5a, 5b (noise) and 5c, 5d (half the genera) against the mode's own clean build, as in results_123;
  - age scale: root age, median node age, and on a common subset (nodes whose answer is ``match`` on both checks
    with only own taxa in every mode) the absolute log ratio of their age in the subsampled builds to TimeTree's
    answer in the clean build (in the clean build a consistent calibration reproduces itself);
  - the shared clades of each subsample and the clean build, matched by their node of the synthesis
    (``synth_node``), whose flag differs, split into those asked the same question (same ids, same taxon
    TimeTree named: the same evidence classified differently) and those asked another;
  - the verdict on the criterion fixed in README.md before the run.
- ``seeds.tsv``: 5c and 5d per seed and mode, and each mode's difference from the control.
- ``switches.tsv``: the shared clades whose flag differs, with both outcomes, both uses and the evidence.

A ``_corr`` mode (``correspondence: check``) also counts as flagged an answer whose correspondence check was used
(``;used``), since that mode uses it as a wider answer.
"""
import csv
import json
import math
import os
import statistics
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "results_108" / "gate_reject"))
from benchlib import Backbone, factor, quantile  # noqa: E402
from subsample_by_step import subsample_metrics  # noqa: E402

csv.field_size_limit(10**9)
SEEDS = tuple(int(s) for s in os.environ.get("SEEDS", "1 2 3 4 5 6 7 8 9 10").split())
NOISE = tuple(int(s) for s in os.environ.get("NOISE", "1 2 3 4 5").split())
FLAGS = ("wider", "narrower", "overlap", "mismatch")


def rows(folder):
    return list(csv.DictReader(open(Path(folder) / "node_ages.tsv"), delimiter="\t"))


def meta(folder):
    return json.load(open(Path(folder) / "metadata.json"))["ages"]


def r3(x):
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else round(x, 3)


def outcome(row):
    """The outcome of the check the mode decides by: on whole clades where the build has it, else on the run."""
    return (row.get("timetree_clade_check") or "").split(";")[0] or row["timetree_node_check"]


def flagged(row, corr):
    """Whether the mode treats the node's answer as dating another node; None without an answer."""
    if not row["timetree_age"]:
        return None
    if outcome(row) in FLAGS:
        return True
    return bool(corr and ";used" in (row.get("timetree_correspondence_check") or ""))


def evidence(row):
    return (row.get("query_ids") or "", row.get("timetree_mrca_ncbi") or "")


def use_of(row):
    use = row.get("timetree_check_use") or ""
    if not row["timetree_age"]:
        return "no answer" if not row.get("calibration_from") else "attached here"
    return use.split(":")[0] + (":" + use.split(":")[1] if ":" in use else "") if use else "kept"


def noise_moves(folder):
    clean = Backbone(Path(folder) / "clean" / "backbone.tre").node_ages()
    moves = []
    for s in NOISE:
        if not (Path(folder) / f"n{s}").exists():
            continue
        ages = Backbone(Path(folder) / f"n{s}" / "backbone.tre").node_ages()
        moves += [factor(ages[k], clean[k]) for k in ages if k in clean and clean[k] > 0 and ages[k] > 0]
    return moves


def by_synth(folder):
    return {r["synth_node"]: r for r in rows(folder) if r.get("synth_node")}


def evaluate(folder, corr, common):
    folder = Path(folder)
    clean = rows(folder / "clean")
    m = meta(folder / "clean")
    uses = Counter(use_of(r) for r in clean)
    answers = sum(1 for r in clean if r["timetree_age"])
    cals = sum(1 for r in clean if r["calibration_sigma"])
    out = {"answers": answers, "calibrations": cals, "coverage (calibrations / answers)": r3(cals / answers)
           if answers else ""}
    for u in ("kept", "rejected", "downweighted", "upper_bound", "upper_bound:used", "upper_bound:used_merged",
              "lower_bound", "lower_bound:used", "lower_bound:used_merged", "attached_to"):
        out[f"use: {u}"] = uses.get(u, 0)
    out.update({f"outcome: {k}": v for k, v in sorted(Counter(outcome(r) for r in clean if r["timetree_age"]).items())})
    out["correspondence: used as wider"] = sum(1 for r in clean if ";used" in (r.get("timetree_correspondence_check") or ""))
    out.update({f"correspondence: {k}": v for k, v in sorted(Counter(
        (r.get("timetree_correspondence_check") or "").split(";")[0] for r in clean if r["timetree_age"]).items())})
    out["2a calibrations off by more than 1.5"] = f"{m['final']['severe']} of {m['final']['n']}"
    out["2b weighted RMS"] = m["final"]["weighted_rms"]
    builds = [folder / "clean", *(folder / f"s{s}" for s in SEEDS),
              *(folder / f"n{s}" for s in NOISE if (folder / f"n{s}").exists())]
    infos = [meta(b).get("node_check", {}).get("bounds", {}) for b in builds]
    nb = m.get("node_check", {}).get("bounds", {})
    for k in ("total", "in_use", "calibrating", "merged", "broken_in_use"):
        out[f"bounds (clean): {k}"] = nb.get(k, 0)
    out["bounds: settled in every build"] = all(i.get("settled", True) for i in infos)
    out["bounds: largest factor broken in use, any build"] = max((i.get("max_factor_in_use", 1.0) for i in infos),
                                                                 default=1.0)
    moves = noise_moves(folder)
    q, share, stem = subsample_metrics(folder / "clean", [folder / f"s{s}" for s in SEEDS])
    # unrounded, for the verdict (#204 results review); the table shows them rounded
    raw = {"5a": quantile(moves, 0.9) if moves else None,
           "5b": sum(x > 1.5 for x in moves) / len(moves) if moves else None, "5c": q, "5d": stem,
           "builds": {"seeds": sum((folder / f"s{s}" / "DONE").exists() for s in SEEDS),
                      "noise": sum((folder / f"n{s}" / "DONE").exists() for s in NOISE)}}
    out["5a noise, 90% quantile"] = r3(raw["5a"])
    out["5b noise, share over 1.5"] = r3(raw["5b"])
    out["5c half the genera, 90% quantile"] = r3(q)
    out["5c share over 1.5"] = r3(share)
    out["5d half the genera, stems, 90% quantile"] = r3(stem)
    tree = Backbone(folder / "clean" / "backbone.tre")
    ages = [a for a in tree.node_ages().values() if a > 0]
    out["root age"] = r3(max(ages)) if ages else ""
    out["median node age"] = r3(statistics.median(ages)) if ages else ""
    cs = by_synth(folder / "clean")
    # on the common subset: how far the subsampled builds put these nodes from the answer of the clean build
    # (in the clean build itself a consistent calibration is reproduced, so that would say nothing)
    resid = []
    for s in SEEDS:
        sub = by_synth(folder / f"s{s}")
        resid += [abs(math.log(float(sub[k]["age"]) / float(cs[k]["timetree_age"]))) for k in common
                  if k in cs and k in sub and float(sub[k]["age"]) > 0 and float(cs[k]["timetree_age"]) > 0]
    out["common subset: nodes in the subsamples"] = len(resid)
    out["common subset: median |log(subsample age / clean TimeTree)|"] = r3(statistics.median(resid)) if resid else ""
    out["common subset: 90% quantile of the same"] = r3(quantile(resid, 0.9)) if resid else ""
    # shared clades: the same synthesis node in the subsample and the clean build
    same_ev = other_ev = steady = 0
    switch_rows, moved = [], {"switch": [], "rest": []}
    for s in SEEDS:
        for key, x in by_synth(folder / f"s{s}").items():
            c = cs.get(key)
            if c is None:
                continue
            a, b = flagged(c, corr), flagged(x, corr)
            if a is None or b is None:
                continue
            f = factor(float(x["age"]), float(c["age"])) if float(x["age"]) > 0 and float(c["age"]) > 0 else math.nan
            if a == b:
                steady += 1
                moved["rest"].append(f)
                continue
            moved["switch"].append(f)
            same = evidence(c) == evidence(x)
            same_ev += same
            other_ev += not same
            switch_rows.append({"seed": s, "synth_node": key, "example_genera": x["example_genera"],
                                "same_question": "yes" if same else "no",
                                "clean_check": outcome(c), "subsample_check": outcome(x),
                                "clean_correspondence": (c.get("timetree_correspondence_check") or "").split(";")[0],
                                "subsample_correspondence": (x.get("timetree_correspondence_check") or "").split(";")[0],
                                "clean_use": use_of(c), "subsample_use": use_of(x), "factor": r3(f)})
    total = steady + same_ev + other_ev
    out["shared clades with an answer in both builds"] = total
    out["flag differs: same question"] = same_ev
    out["flag differs: another question"] = other_ev
    sw = [x for x in moved["switch"] if not math.isnan(x)]
    rest = [x for x in moved["rest"] if not math.isnan(x)]
    out["flag differs: 90% quantile of the age factor"] = r3(quantile(sw, 0.9)) if sw else ""
    out["flag steady: 90% quantile of the age factor"] = r3(quantile(rest, 0.9)) if rest else ""
    return out, switch_rows, raw


def common_subset(exp, modes):
    """Synthesis nodes whose answer matches on both checks, with own taxa only, in the clean build of every
    mode: the same, confidently matching evidence for all."""
    keep = None
    for mode in modes:
        ok = {k for k, r in by_synth(Path(exp) / mode / "clean").items()
              if r["timetree_age"] and r["timetree_node_check"] == "match"
              and (r.get("timetree_clade_check") or "match").split(";")[0] == "match"
              and (r.get("timetree_correspondence_check") or "own").split(";")[0] in ("own", "")}
        keep = ok if keep is None else keep & ok
    return keep or set()


def lower_in(seeds, control, mode, i):
    """In how many seeds the mode is lower than the control, at full precision."""
    return sum(seeds[mode][s][i] < seeds[control][s][i] for s in SEEDS)


def verdict(table, raw, seeds, control, mode):
    """The criterion of README.md, fixed before the run, on unrounded values (#204 results review). A mode is
    eligible only with every seed and every noise build present."""
    t, r, c = table[mode], raw[mode], raw[control]
    if mode == control:
        return "control"
    reasons = []
    if r["builds"]["seeds"] < len(SEEDS) or r["builds"]["noise"] < len(NOISE):
        reasons.append(f"not eligible: {r['builds']['seeds']} of {len(SEEDS)} seeds, "
                       f"{r['builds']['noise']} of {len(NOISE)} noise builds")
    for k in ("5c", "5d"):
        if r[k] is None or c[k] is None or r[k] > c[k]:
            reasons.append(f"{k} above the control")
    for key, i in (("5c", 0), ("5d", 2)):
        better = lower_in(seeds, control, mode, i)
        if better < math.ceil(0.7 * len(SEEDS)):
            reasons.append(f"{key} lower in {better} of {len(SEEDS)} seeds")
    for k, slack in (("5a", 0.01), ("5b", 0.01)):
        if r[k] is not None and c[k] is not None and r[k] > c[k] + slack:
            reasons.append(f"{k} more than {slack} above the control")
    if not t["bounds: settled in every build"]:
        reasons.append("bounds not settled in every build")
    return "passes step 1" if not reasons else "fails: " + "; ".join(reasons)


def main():
    exp, out_dir, *modes = sys.argv[1:]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    common = common_subset(exp, modes)
    table, switches, seeds, raw = {}, [], {}, {}
    for mode in modes:
        table[mode], sw, raw[mode] = evaluate(Path(exp) / mode, "_corr" in mode, common)
        switches += [{"mode": mode, **x} for x in sw]
        seeds[mode] = {s: subsample_metrics(Path(exp) / mode / "clean", [Path(exp) / mode / f"s{s}"]) for s in SEEDS}
    control = modes[0]
    for mode in modes:
        table[mode]["5c lower than the control, seeds (full precision)"] = lower_in(seeds, control, mode, 0)
        table[mode]["5d lower than the control, seeds (full precision)"] = lower_in(seeds, control, mode, 2)
        table[mode]["5c pooled - control (full precision)"] = f"{raw[mode]['5c'] - raw[control]['5c']:+.6f}"
        table[mode]["5d pooled - control (full precision)"] = f"{raw[mode]['5d'] - raw[control]['5d']:+.6f}"
        table[mode]["verdict"] = verdict(table, raw, seeds, control, mode)
    metrics = []
    for mode in modes:
        metrics += [k for k in table[mode] if k not in metrics]
    with open(out_dir / "modes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["metric", *modes])
        for k in metrics:
            w.writerow([k, *(table[mode].get(k, 0 if k.startswith(("use:", "outcome:", "correspondence:")) else "")
                             for mode in modes)])
    with open(out_dir / "seeds.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["seed", *(f"{mode} {k}" for mode in modes for k in ("5c", "5d", "5c - control", "5d - control"))])
        for s in SEEDS:
            cells = []
            for mode in modes:
                v, c = seeds[mode][s], seeds[control][s]
                cells += [f"{v[0]:.6f}", f"{v[2]:.6f}", f"{v[0] - c[0]:+.6f}", f"{v[2] - c[2]:+.6f}"]
            w.writerow([s, *cells])
    columns = ["mode", "seed", "synth_node", "example_genera", "same_question", "clean_check", "subsample_check",
               "clean_correspondence", "subsample_correspondence", "clean_use", "subsample_use", "factor"]
    with open(out_dir / "switches.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(switches)
    print(open(out_dir / "modes.tsv").read())


if __name__ == "__main__":
    main()
