"""What is behind the flags that G2.4 counts, and how many TimeTree answers they are of (#153, #265).

    python flag_causes.py OUTDIR QUALITY OUT

Reads a finished run and the folder that ``timegraft.quality`` wrote for it, and changes nothing. Writes in OUT:

- ``answers.tsv``: per class, how many answers of TimeTree the run has for backbone nodes, how many of them have which
  outcome of the comparison with the intended node (``timegraft.ttcheck``), how many are outliers of the fit, how many
  give their node its age, and how many are flagged, each once. The same for genus crowns: ``crown_demoted`` is an
  answer too old for the barcodes, ``crown_too_young`` one that was not used.
- ``causes.tsv``: per class and flag, the counts by cause as the run recorded it.
- ``flagged.tsv``: every flagged genus, unit and node with its cause. It names nodes that TimeTree was asked about, so
  it is for looking up and stays out of the repository. No table has an age.

An answer is one that ``node_ages.tsv`` holds: at most one per node, the last that TimeTree gave. Nodes without one,
because no question could be asked or none was answered, are not told apart and are in no count, nor are repeated
questions. The counts per class and flag must be those of the quality report, and the nodes those of the tree.

A genus has the class of ``genera/taxonomy.tsv``, a unit that of its genus, and a node that of all genera below it. A
flag says what the run found, and not that an age or a place is wrong.
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

from timegraft.quality import ALL, FLAGS, NO_CLASS, OTHER_NODE, _node_age, clades, rows
from timegraft.replicates import write_rows
from timegraft.ttcheck import OUTCOMES

NODE_COLUMNS = ("answers", "not_compared", *OUTCOMES, "outlier", "gives_age", "flagged",
                "flagged_gives_age", "flagged_without_answer")
CROWN_COLUMNS = ("crown_answers", "crown_demoted", "crown_too_young")
FLAGGED = ("flag", "class", "name", "cause", "detail")


def reconcile(causes, classes):
    """Hold the counts of ``causes`` ((class, flag, cause) -> number) against the quality report: every flag in every
    class of either, zeros too. Units may be spread otherwise over the classes, as the report takes the class of a unit
    from its records; those differences are returned, and their total has to be the same."""
    here = Counter()
    for (name, kind, _), n in causes.items():
        here[name, kind] += n
    there = Counter({(r["class"], kind): int(r[kind]) for r in classes for kind in FLAGS})
    differ = [key for key in sorted(here.keys() | there.keys()) if here[key] != there[key]]
    wrong = [(name, kind) for name, kind in differ if kind != "units_set_aside" or name == ALL]
    if wrong:
        raise ValueError("other counts than in the quality report: " + "; ".join(
            f"{kind} of {name}: {here[name, kind]}, not {there[name, kind]}" for name, kind in wrong[:5]))
    return [(name, here[name, kind], there[name, kind]) for name, kind in differ]


def main(out, quality, target):
    class_of = {r["genus"]: r["class"] or NO_CLASS for r in rows(out / "genera/taxonomy.tsv", ("genus", "class"))}
    of = lambda genus: class_of.get(genus, NO_CLASS)
    count = defaultdict(Counter)
    found = []

    def flag(kind, name, label, cause, detail=""):
        found.append(dict(zip(FLAGGED, (kind, name, label, cause, detail))))

    nodes = clades((out / "backbone/backbone.tre").read_text(), class_of)
    table = list(rows(out / "backbone/node_ages.tsv", ("node", "n_genera", "age", "source", "timetree_age",
                                                       "timetree_node_check", "calibration_outlier",
                                                       "example_genera")))
    # as in timegraft.quality: the table lists the nodes of the tree in preorder, and names none in the tree
    if len(table) != len(nodes) or any(int(r["n_genera"]) != n or abs(float(r["age"]) - age) > 0.01
                                       for r, (_, n, age, _) in zip(table, nodes)):
        raise ValueError("node_ages.tsv does not list the nodes of backbone.tre")
    for r, (*_, name) in zip(table, nodes):
        answer, check = bool(r["timetree_age"]), r["timetree_node_check"]
        used = r.get("timetree_check_use", "")
        causes = [check] if check in OTHER_NODE else []
        causes += ["outlier"] if r["calibration_outlier"] == "yes" else []
        causes += [f"use: {used.split(':')[0]}"] if used else []
        c = count[name]
        gives = answer and _node_age(r["source"]) == "timetree"
        if check and check not in OUTCOMES:
            raise ValueError(f"node_ages.tsv: {check!r} is no outcome of the node check")
        if answer:
            c.update(["answers", check or "not_compared"])
            c["outlier"] += r["calibration_outlier"] == "yes"
            c["gives_age"] += gives
        if causes:
            c["flagged" if answer else "flagged_without_answer"] += 1
            c["flagged_gives_age"] += gives
            flag("timetree_flagged", name, r["node"], "+".join(causes), r["example_genera"])
    for r in rows(out / "provenance.tsv", ("genus", "timetree_crown", "crown_plausibility", "n_units", "crown_basis")):
        c, detail = count[of(r["genus"])], f"{r['n_units']} units; {r['crown_basis']}"
        c["crown_answers"] += bool(r["timetree_crown"])
        if r["crown_plausibility"] == "implausible":
            c["crown_demoted"] += 1
            flag("crowns_demoted", of(r["genus"]), r["genus"], "too old for the barcodes", detail)
        elif r["crown_plausibility"] == "implausible_young":
            c["crown_too_young"] += 1
            flag("timetree_flagged", of(r["genus"]), r["genus"], "crown too young for the barcodes", detail)
    checks = {"lineage_flag": "lineage_split", "merged_flag": "merged_split", "neighbour_flag": None}
    failed = {}                                  # the checks that a genus failed are in this table only
    for r in rows(out / "backbone/concordance.tsv", ("genus", *checks, *filter(None, checks.values()))):
        failed[r["genus"]] = "+".join(k[:-5] + (f" ({r[at]})" if at else "") for k, at in checks.items() if r[k])
    for r in rows(out / "backbone/genera.tsv", ("genus", "concordance_flag", "placement_action")):
        if r["concordance_flag"] == "flag" or r["placement_action"] == "reanchored":
            if not failed.get(r["genus"]):
                raise ValueError(f"concordance.tsv has no failed check of {r['genus']}, which is flagged")
            flag("genera_flagged", of(r["genus"]), r["genus"], failed[r["genus"]],
                 r["placement_action"] or "left in place")
    for r in rows(quality / "quality_units.tsv.gz", ("unit_id", "genus", "reason")):
        if r["genus"] and ": screen_" in r["reason"]:
            flag("units_set_aside", of(r["genus"]), r["unit_id"], r["reason"].split(": ", 1)[1], r["genus"])

    columns = (*NODE_COLUMNS, *CROWN_COLUMNS)
    count[ALL] = sum(count.values(), Counter())
    write_rows(target / "answers.tsv", [{"class": k, **{c: count[k][c] for c in columns}}
                                        for k in sorted(count, key=lambda k: (k == ALL, k))
                                        if any(count[k][c] for c in columns)], ("class", *columns))
    causes = Counter((r["class"], r["flag"], r["cause"]) for r in found)
    causes.update((ALL, r["flag"], r["cause"]) for r in found)
    write_rows(target / "causes.tsv", [{"class": k, "flag": f, "cause": c, "count": n} for (k, f, c), n in sorted(
        causes.items(), key=lambda kv: (kv[0][0] == ALL, kv[0][:2], -kv[1], kv[0][2]))],
               ("class", "flag", "cause", "count"))
    write_rows(target / "flagged.tsv", found, FLAGGED)
    moved = reconcile(causes, rows(quality / "quality_classes.tsv", ("class", *FLAGS)))
    print(f"{len(found)} flags, per class as in the quality report")
    for name, here, there in moved:
        print(f"units_set_aside of {name}: {here} by the class of the genus, {there} by that of the unit's own records")


if __name__ == "__main__":
    csv.field_size_limit(sys.maxsize)
    main(*map(Path, sys.argv[1:4]))
