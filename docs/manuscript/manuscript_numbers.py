"""Every number in the manuscript's results, from the reference run archive (#138).

    python docs/manuscript/manuscript_numbers.py              # compute numbers.tsv from the archive, then render
    python docs/manuscript/manuscript_numbers.py --render     # only render manuscript.md from manuscript.src.md
    python docs/manuscript/manuscript_numbers.py --check      # recompute and compare with numbers.tsv and manuscript.md

The manuscript is written in ``manuscript.src.md``, where a number from the run is a placeholder such as
``{{n_records}}``. This script computes the numbers into ``numbers.tsv`` (key, value, what it is) and fills
them in to write ``manuscript.md``, so that the results cannot drift from the run again.

Sources, all committed:

- ``data/iberia/iberia-reference.tar.gz``, the reference run (#77), read without unpacking;
- ``data/iberia/records.tsv.gz``, its input records, and ``data/crown_ages/literature.tsv``, its crown age table;
- ``data/iberia/consistency/benchmark/results_108/gate/runtime.tsv``, the run times measured when the
  reference run was made (the archive holds no timings).

The run was made before the saturation cap of #136. Crown age decisions are therefore recomputed with the
current code from each genus's provenance (root-to-tip, rate, stem, TimeTree crown, units, species), which
is all a decision depends on; the crown ages are checked to be those of the run, and the bounds are those of
the current code (#136 changed the upper bound of 11 genera, no crown age). The share of Faith's PD inside genus
crowns, and Faith's PD at the crown bounds, are computed on trees rebuilt from the archive's backbone and genus
subtrees (for the bounds, each subtree scaled to its bound), with the tree code and sample designs of
``data/iberia/baseline/baseline.py`` (#135).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "data" / "iberia" / "baseline"))

ARCHIVE = ROOT / "data" / "iberia" / "iberia-reference.tar.gz"
RECORDS = ROOT / "data" / "iberia" / "records.tsv.gz"
LITERATURE = ROOT / "data" / "crown_ages" / "literature.tsv"
RUNTIME = ROOT / "data" / "iberia" / "consistency" / "benchmark" / "results_108" / "gate" / "runtime.tsv"
CONFIG = ROOT / "config" / "config.yaml"
NUMBERS = HERE / "numbers.tsv"
SOURCE = HERE / "manuscript.src.md"
OUTPUT = HERE / "manuscript.md"
PLACEHOLDER = re.compile(r"\{\{([a-z0-9_]+)\}\}")
PD_DRAWS = 1000          # samples per design, as the baseline and gate version 3


def fmt(x, digits=0) -> str:
    """A number as the manuscript writes it: thousands separated by commas."""
    if isinstance(x, int) or digits == 0:
        return f"{int(round(x)):,}"
    return f"{x:,.{digits}f}"


def pct(part, whole) -> str:
    return f"{round(100 * part / whole):d}"


class Numbers:
    def __init__(self):
        self.rows: list[tuple[str, str, str]] = []

    def __setitem__(self, key, value):
        self.add(key, value, "")

    def add(self, key, value, what):
        if any(k == key for k, _, _ in self.rows):
            raise KeyError(f"{key} set twice")
        self.rows.append((key, str(value), what))

    def write(self, path):
        with open(path, "w", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(["key", "value", "what"])
            w.writerows(self.rows)


def read_numbers(path=NUMBERS) -> dict[str, str]:
    with open(path, newline="") as h:
        return {r["key"]: r["value"] for r in csv.DictReader(h, delimiter="\t")}


def render(source: str, numbers: dict[str, str]) -> str:
    missing = sorted(set(PLACEHOLDER.findall(source)) - set(numbers))
    if missing:
        raise KeyError(f"placeholders without a number: {missing}")
    note = ("<!-- Generated from manuscript.src.md and numbers.tsv by manuscript_numbers.py; edit manuscript.src.md, "
            "not this file. -->\n")
    text = PLACEHOLDER.sub(lambda m: numbers[m.group(1)], source)
    head, sep, body = text.partition("\n---\n")  # after the YAML front matter
    return head + sep + note + body if sep else note + text


def compute() -> Numbers:
    import dendropy
    import numpy as np
    import yaml

    import baseline as bl
    from timegraft.calibrate import read_crown_table
    from timegraft.dating import crown_age

    n = Numbers()
    run = bl.Run(ARCHIVE)

    def table(name):
        return run.table(name)

    # ------------------------------------------------------------------ data and run
    units, genera, records = set(), set(), 0
    with gzip.open(RECORDS, "rt", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            records += 1
            units.add(r["unit_id"])
            genera.add(r["genus"])
    n.add("n_records", fmt(records), "records in the input")
    n.add("n_bins", fmt(len(units)), "BINs in the input")
    n.add("n_genera_input", fmt(len(genera)), "genera in the input")
    rejected = table("units/rejected.tsv")
    n.add("n_rejected", fmt(len(rejected)), "records rejected by the filters")
    wall = {r["rule"]: r for r in csv.DictReader(open(RUNTIME), delimiter="\t")}["whole run (wall)"]
    n.add("run_minutes", fmt(float(wall["default_seconds"]) / 60), "wall time of the run, minutes")

    prov = [r for name in run.names("subtrees/shard_") for r in run.table(name)]
    singles = table("genera/singles.tsv")
    sub = [r for r in prov if r["status"] == "subtree"]
    n.add("n_subtrees", fmt(len(sub)), "genus subtrees")
    n.add("n_single", fmt(len(singles)), "single-unit genera")
    in_subtrees = sum(len(bl.read_tree(r["newick"]).leaf_nodes()) for r in sub)
    n.add("n_units_subtrees", fmt(in_subtrees), "units in genus subtrees")
    final = bl.read_tree(run.text("timegraft.tre"))
    n.add("n_tips", fmt(len(final.leaf_nodes())), "tips of the final tree")
    total = sum(e.length or 0.0 for e in final.postorder_edge_iter() if e.tail_node is not None)
    n.add("total_length", fmt(total), "total branch length of the final tree, Ma")
    nodes = table("backbone/node_ages.tsv")
    root = next(r for r in nodes if not r["parent"])
    n.add("root_age", fmt(float(root["age"])), "root age, Ma")

    # ------------------------------------------------------------------ screening and placement
    screened = table("units/screened.tsv")
    decision = Counter(r["decision"] for r in screened)
    aside = decision["other_genus"] + decision["isolated"]
    n.add("n_units_screened", fmt(len(screened)), "units screened")
    n.add("n_aside", fmt(aside), "units set aside by screening")
    n.add("pct_aside", f"{100 * aside / len(screened):.1f}", "share of screened units set aside, %")
    n.add("n_other_genus", fmt(decision["other_genus"]), "set aside as closer to another genus")
    n.add("n_isolated", fmt(decision["isolated"]), "set aside as isolated")
    n.add("n_kept_whole", fmt(decision["kept_whole_genus"]), "kept because the whole genus would go")
    genera_aside = {r["genus"] for r in screened if r["decision"] in ("other_genus", "isolated")}
    n.add("n_genera_aside", fmt(len(genera_aside)), "genera that lost units to screening")
    # nearest unit a congener, in genera with at least two units
    paired = [r for r in screened if int(r["genus_units"]) >= 2]
    congener = sum(1 for r in paired if r["best_congener_identity"] and (
        not r["best_other_identity"] or float(r["best_congener_identity"]) >= float(r["best_other_identity"])))
    n.add("pct_nearest_congener", pct(congener, len(paired)), "units whose nearest unit is a congener, %")
    tax = {r["genus"]: r for r in table("genera/taxonomy.tsv")}
    shared = Counter()
    for r in screened:
        if r["decision"] != "other_genus":
            continue
        a, b = tax.get(r["genus"]), tax.get(r["best_other_genus"])
        if not a or not b:
            shared["unknown"] += 1
        else:
            shared[next((rank for rank in ("family", "order", "class", "phylum")
                         if a[rank] and a[rank] == b[rank]), "none")] += 1
    for rank in ("family", "order", "class"):
        n.add(f"n_other_same_{rank}", fmt(shared[rank]), f"other_genus units whose nearest genus shares its {rank} "
              "(and no lower rank)")
    n.add("n_other_beyond_class", fmt(shared["phylum"] + shared["none"]), "other_genus units in another class")
    translation = Counter(r["translation"] for r in screened)
    n.add("n_numt_like", fmt(translation["numt_like"]), "units flagged numt_like")
    n.add("n_frameshift", fmt(translation["frameshift"]), "units flagged with frameshifts")
    placed = table("units_placed.tsv")
    outliers = [r for r in placed if r["reason"] == "screen_rate_outlier"]
    n.add("n_rate_outliers", fmt(len(outliers)), "long branches set aside in the genus stage")
    n.add("n_rate_outlier_genera", fmt(len({r["genus"] for r in sub if r["rate_outliers"]})),
          "genera with long branches set aside")
    status = Counter(r["status"] for r in placed)
    n.add("n_placed_total", fmt(len(placed)), "units placed after grafting (set aside or without a genus)")
    n.add("n_placed_nearest", fmt(status["placed"]), "placed next to their nearest unit")
    n.add("n_placed_stem", fmt(status["genus_stem"]), "placed on the stem of their genus")
    n.add("n_unplaced", fmt(status["unplaced"]), "not placed")
    n.add("n_unassigned", fmt(sum(1 for r in placed if r["reason"] == "genus_conflict")),
          "units without a usable genus")

    # ------------------------------------------------------------------ backbone
    genera_bb = table("backbone/genera.tsv")
    st = Counter(r["status"].split(":")[0] for r in genera_bb)
    n.add("n_genera_matched", fmt(len(genera_bb)), "genera sent to the backbone")
    n.add("n_in_synthesis", fmt(st["in_synthesis"]), "genera that are a node of the synthesis")
    n.add("n_majority", fmt(st["attached_at_majority"]), "attached at the majority clade of their species")
    n.add("n_mrca", fmt(st["attached_at_mrca"]), "attached at the MRCA of their species")
    n.add("n_taxon", fmt(st["attached_at_taxon"]), "attached at an enclosing taxon")
    n.add("n_unmatched", fmt(st["unmatched"]), "not matched in the taxonomy")
    n.add("n_reanchored", fmt(st["reanchored"]), "re-anchored")
    n.add("n_backbone_genera", fmt(len(bl.read_tree(run.text("backbone/backbone.tre")).leaf_nodes())),
          "genera in the backbone")
    n.add("n_nodes", fmt(len(nodes)), "backbone nodes")
    src = Counter(r["source"] for r in nodes)
    n.add("n_tt_direct", fmt(src["timetree_fit"]), "nodes calibrated by TimeTree directly")
    n.add("n_tt_higher", fmt(src["timetree_higher_taxa_fit"]), "through enclosing taxa")
    n.add("n_tt_all", fmt(src["timetree_fit"] + src["timetree_higher_taxa_fit"]), "nodes with a TimeTree age")
    n.add("n_interpolated", fmt(src["interpolated"] + src["interpolated_unresolved_in_timetree"]),
          "interpolated nodes")
    n.add("n_unresolved_tt", fmt(src["interpolated_unresolved_in_timetree"]),
          "interpolated because TimeTree gives them the age of their ancestor")
    meta = json.loads(run.text("backbone/metadata.json"))
    ages = meta["ages"]
    n.add("n_severe_fit", fmt(ages["final"]["severe"]), "calibrations more than 1.5 times from the fitted age")
    n.add("n_severe_precedence", fmt(ages["precedence"]["severe"]), "the same under the precedence rule")
    adjusted = sum(1 for r in nodes if r["calibration_age"] and r["timetree_age"]
                   and abs(float(r["calibration_age"]) - float(r["timetree_age"])) > 1e-6)
    n.add("n_adjusted", fmt(adjusted), "calibrations using TimeTree's adjusted time")
    check = Counter(r["timetree_node_check"] for r in nodes if r["timetree_node_check"])
    n.add("n_check_answers", fmt(sum(check.values())), "TimeTree answers checked")
    n.add("n_check_match", fmt(check["match"] + check["probed_outside"]), "dating the intended node")
    n.add("n_check_wider", fmt(check["wider"]), "dating a wider node")
    n.add("n_check_narrower", fmt(check["narrower"]), "dating a narrower node")
    rq = ages["requery"]["by_class"]
    n.add("n_requeried", fmt(sum(rq.values())), "nodes re-queried")
    n.add("n_requery_unresolved", fmt(rq.get("unresolved", 0)), "of which unresolved")
    conc = table("backbone/concordance.tsv")
    cf = Counter(r["concordance_flag"] for r in conc)
    n.add("n_flagged", fmt(cf["flag"]), "genera flagged by placement concordance")
    n.add("n_review", fmt(cf["review"]), "genera listed for review")

    # ------------------------------------------------------------------ crown ages, recomputed with current code
    cfg = yaml.safe_load(open(CONFIG))["markers"]["coi"]["crown_age"]
    known = read_crown_table(LITERATURE)

    def decide(r, suggested=True):
        d, rate, stem = float(r["root_to_tip"]), float(r["rate"]), float(r["stem_age"])
        tree = dendropy.Tree.get(data=f"(A:{d},B:{d});", schema="newick", rooting="force-rooted")
        tt = {r["genus"]: float(r["timetree_crown"])} if (suggested and r["timetree_crown"]) else {}
        return crown_age(r["genus"], stem, tree, known, method=cfg["method"], rate=rate,
                         cap_fraction=cfg["cap_fraction"], suggested=tt, timetree_bound=cfg["timetree_bound"],
                         estimate=cfg["estimate"], plausibility=cfg["plausibility"], n_units=int(r["n_units"]),
                         n_species=int(r["n_species"]) if r["n_species"] else None)

    crowns = {r["genus"]: decide(r) for r in sub}
    off = [g for g, c in crowns.items() if abs(c.age - float(next(r for r in sub if r["genus"] == g)["crown_age"]))
           > 1e-3]
    if off:
        raise SystemExit(f"crown ages recomputed with the current code differ from the run: {off[:5]}")
    source = Counter(c.source for c in crowns.values())
    n.add("n_crown_timetree", fmt(source["timetree"]), "crowns from TimeTree")
    n.add("n_crown_midpoint", fmt(source["midpoint"]), "crowns at the midpoint")
    n.add("n_crown_demoted", fmt(source["midpoint_timetree_demoted"]), "TimeTree crowns demoted to a bound")
    n.add("n_crown_barcode_max", fmt(source["midpoint_barcode_max"]), "midpoints moved to the barcode cap")
    n.add("n_crown_table", fmt(source["table"] + source["table_capped"]), "crowns from the literature table")
    n.add("n_crown_capped", fmt(sum(v for k, v in source.items() if k.endswith("_capped") and k != "table_capped")),
          "crowns at 0.9 of the stem")
    verdict = Counter(c.plausibility for c in crowns.values())
    n.add("n_implausible", fmt(verdict["implausible"]), "TimeTree crowns too old for the barcodes")
    n.add("n_implausible_young", fmt(verdict["implausible_young"]), "TimeTree crowns too young, not used")
    n.add("n_tt_answer", fmt(sum(1 for r in sub if r["timetree_crown"])), "genera with a TimeTree crown")
    basis = Counter(r["crown_basis"] for r in sub if r["timetree_crown"])
    n.add("n_tt_sampled", fmt(basis["sampled"]), "of which the crown of the species sampled")
    n.add("n_tt_global", fmt(basis["global_fallback"]), "of which the global crown, as a fallback")
    upper_src = Counter(c.upper_source for c in crowns.values())
    n.add("n_upper_barcodes", fmt(upper_src["barcodes"]), "crowns bounded by the barcode cap")
    n.add("median_crown", f"{statistics.median(c.age for c in crowns.values()):.1f}", "median crown age, Ma")
    n.add("median_crown_tt", f"{statistics.median(c.age for c in crowns.values() if c.source == 'timetree'):.1f}",
          "median crown age from TimeTree, Ma")
    n.add("median_crown_mid", f"{statistics.median(c.age for c in crowns.values() if c.source == 'midpoint'):.1f}",
          "median midpoint crown age, Ma")
    span = [c.upper / c.lower for c in crowns.values() if c.lower and c.upper and c.lower > 0]
    n.add("median_span", f"{statistics.median(span):.1f}", "median ratio of upper to lower bound")
    tt_used = [(g, c) for g, c in crowns.items() if c.source == "timetree"]
    over10 = [g for g, c in tt_used if c.barcode and c.age / c.barcode > 10]
    n.add("n_tt_over10", fmt(len(over10)), "TimeTree crowns more than ten times the barcode age")
    cls = Counter(tax[g]["class"] for g in over10 if g in tax)
    top = cls.most_common(3)
    n.add("over10_classes", ", ".join(f"{v} {k}" for k, v in top), "their commonest classes")

    # barcode distance against TimeTree crown age, on the genera whose crown TimeTree gives
    rows = [(next(r for r in sub if r["genus"] == g), c) for g, c in tt_used]
    young = [float(r["root_to_tip"]) for r, c in rows if c.age < 5]
    old = [float(r["root_to_tip"]) for r, c in rows if c.age > 80]
    n.add("n_young", fmt(len(young)), "TimeTree crowns below 5 Ma")
    n.add("n_old", fmt(len(old)), "TimeTree crowns above 80 Ma")
    n.add("rtt_young", f"{statistics.median(young):.3f}", "their median root-to-tip distance")
    n.add("rtt_old", f"{statistics.median(old):.3f}", "")
    rate_young = statistics.median(float(r["root_to_tip"]) / c.age for r, c in rows if c.age < 5)
    rate_old = statistics.median(float(r["root_to_tip"]) / c.age for r, c in rows if c.age > 80)
    n.add("rate_young", f"{rate_young:.3f}", "implied rate, crowns below 5 Ma")
    n.add("rate_old", f"{rate_old:.4f}", "implied rate, crowns above 80 Ma")
    by_class = defaultdict(list)
    for r, c in rows:
        if r["genus"] in tax:
            by_class[tax[r["genus"]]["class"]].append(float(r["root_to_tip"]) / c.age)
    big = sorted(((k, v) for k, v in by_class.items() if len(v) >= 10), key=lambda kv: -len(kv[1]))
    n.add("class_rates", ", ".join(f"{statistics.median(v):.4f} for {k} ({len(v)} genera)" for k, v in big),
          "median implied rate per class with at least 10 genera")
    n.add("rate_elasmobranchii", f"{statistics.median(by_class['Elasmobranchii']):.4f}",
          "median implied rate of elasmobranchs")
    lo = min(statistics.median(v) for _, v in big)
    hi = max(statistics.median(v) for _, v in big)
    default = float(cfg["rate"])
    n.add("class_rate_below", f"{default / hi:.0f} to {default / lo:.0f}", "default rate over the class medians")
    n.add("n_tt_used", fmt(len(rows)), "genera whose crown TimeTree gives")

    # which age within the bounds agrees with TimeTree: the same genera without TimeTree
    def agree(estimates):
        ratio = [e / c.age for e, (_, c) in zip(estimates, rows)]
        return statistics.median(ratio), 100 * sum(1 for x in ratio if 0.5 <= x <= 2) / len(ratio)

    mid = [decide(r, suggested=False).age for r, _ in rows]
    lower = [c.lower for _, c in rows]
    half = [0.5 * float(r["stem_age"]) for r, _ in rows]
    for key, est in (("mid", mid), ("lower", lower), ("half", half)):
        m, w = agree(est)
        n.add(f"agree_{key}_median", f"{m:.2f}", f"{key}: median ratio to the TimeTree crown")
        n.add(f"agree_{key}_within2", f"{w:.0f}", f"{key}: within a factor 2, %")

    lit = {r["genus"]: r for r in csv.DictReader(open(LITERATURE), delimiter="\t")}
    for g in ("Gammarus", "Niphargus", "Daphnia"):
        r = next(x for x in prov if x["genus"] == g)
        n.add(f"barcode_{g.lower()}", f"{float(r['root_to_tip']) / float(r['rate']):.0f}", f"barcode age of {g} (root-to-tip over the rate), Ma")
        n.add(f"lit_{g.lower()}", lit[g]["crown_age"] or lit[g]["crown_age_min"], f"literature crown age of {g}")
        n.add(f"stem_{g.lower()}", f"{float(r['stem_age']):.0f}", f"stem age of {g}, Ma")

    # ------------------------------------------------------------------ rooting
    rooted = Counter(r["rooting"] for r in sub)
    n.add("n_rooted_outgroup", fmt(rooted["outgroup"] + rooted["outgroup_tolerant"]), "subtrees rooted on the outgroup")
    n.add("n_rooted_clade", fmt(rooted["outgroup"]), "of which with the genus as a clade")
    wrong = [int(r["violations"]) for r in sub if int(r["violations"] or 0) > 0]
    n.add("n_wrong_side", fmt(len(wrong)), "genera with units on the wrong side of the root")
    n.add("wrong_median", fmt(statistics.median(wrong)), "median units on the wrong side")
    n.add("wrong_max", fmt(max(wrong)), "most units on the wrong side")
    mis = [len(r["misplaced"].split(";")) for r in sub if r["misplaced"]]
    n.add("n_misplaced_units", fmt(sum(mis)), "units of a genus among its outgroup")
    n.add("n_misplaced_genera", fmt(len(mis)), "genera with such units")
    alt = [r for r in sub if r["root_alternatives"] and int(r["root_alternatives"]) > 1]
    n.add("n_root_alternatives", fmt(len(alt)), "genera with more than one plausible root")
    varied = [r for r in sub if r["crown_age_min"] and r["crown_age_max"] and float(r["crown_age_min"]) > 0
              and float(r["crown_age_max"]) / float(r["crown_age_min"]) > 1.25]
    n.add("n_root_crown_varies", fmt(len(varied)), "of which the crown varies by more than 25%")

    # ------------------------------------------------------------------ diversity
    inputs = bl.Inputs(run)
    designs = bl.draw_all(list(inputs.unit_genus), inputs.unit_genus)

    def scaled(bound):
        def content(g):
            if g not in inputs.subtree:
                return [(-1, 0.0, [inputs.single[g]])], False
            c = crowns[g]
            target = c.lower if bound == "lower" else c.upper
            if not target or target <= 0:
                target = c.age
            f = target / c.age
            return [(p, length * f, us) for p, length, us in inputs.subtree[g]], True
        return content

    point = inputs.timegraft()
    # share of Faith's PD inside genus crowns, as baseline.py measures it (#135), but computed here from the archive
    for k, design in bl.BY_UNITS.items():
        pd, inside, _ = bl.alpha(point, designs[design][:PD_DRAWS])
        n.add(f"crown_share_{k}", f"{100 * np.mean(inside / pd):.0f}",
              f"share of Faith's PD inside genus crowns, {k} units per genus, %")
    trees = {"lower": inputs.build("lower", scaled("lower")), "upper": inputs.build("upper", scaled("upper"))}
    one = []
    for k, design in ((1, bl.DESIGNS[1]), (2, bl.EXTRA[0]), (5, bl.DESIGNS[2])):
        samples = designs[design][:PD_DRAWS]
        base, _, _ = bl.alpha(point, samples)
        for bound, tree in trees.items():
            pd, _, _ = bl.alpha(tree, samples)
            change = 100 * abs(np.mean(pd / base) - 1)
            if k == 1:
                one.append(change)
            n.add(f"pd_{bound}_{k}", f"{change:.0f}", f"Faith's PD with every crown at its {bound} bound, {k} "
                  "units per genus: mean change against the tree, % (lower: down; upper: up)")
            n.add(f"rho_{bound}_{k}", f"{bl.spearman(pd, base):.2f}", "rank correlation of sample PD")
    n.add("pd_within_1", f"{max(1, math.ceil(max(one))):.0f}",
          "one unit per genus: largest mean change at either bound, rounded up, at least 1, %")
    return n


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--render", action="store_true", help="only render manuscript.md from numbers.tsv")
    p.add_argument("--check", action="store_true", help="recompute and compare, change nothing")
    args = p.parse_args(argv)
    if args.check:
        fresh = {k: v for k, v, _ in compute().rows}
        stored = read_numbers()
        diff = [k for k in fresh.keys() | stored.keys() if fresh.get(k) != stored.get(k)]
        page = render(SOURCE.read_text(), stored) == OUTPUT.read_text()
        for k in sorted(diff):
            print(f"{k}: numbers.tsv {stored.get(k)!r}, recomputed {fresh.get(k)!r}")
        if not page:
            print("manuscript.md is not manuscript.src.md rendered with numbers.tsv")
        return 1 if diff or not page else 0
    if not args.render:
        numbers = compute()
        numbers.write(NUMBERS)
        print(f"wrote {NUMBERS.relative_to(ROOT)}: {len(numbers.rows)} numbers")
    OUTPUT.write_text(render(SOURCE.read_text(), read_numbers()))
    print(f"wrote {OUTPUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
