#!/usr/bin/env python3
"""Count the causes of metric 0's differences in the metric 1 run (Gate 1, #147).

Metric 0 compares the run from main with the frozen code under legacy.yaml. Reads the directory of the metric 1
run and writes only to standard output. It counts what differs; it does not apportion the changed ages to the causes.

Usage: metric0_causes.py RUN_DIR      (RUN_DIR holds fresh_cache.json.gz and B/)
"""
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

RUN = Path(sys.argv[1])
MAIN = RUN / "B/main/results/iberia"
EXP = RUN / "B/exp"
TOLERANCE = 1e-3  # Ma, as in metric 0
INPUTS = []


def path(p):
    INPUTS.append(p)
    return p


def table(p, key):
    with open(path(p), newline="") as handle:
        return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}


def cache(p):
    with (gzip.open if p.suffix == ".gz" else open)(path(p), "rt") as handle:
        return json.load(handle)


def show(label, value):
    print(f"{label}\t{value}")


def ids(row):
    return frozenset(x for x in row["query_ids"].split("+") if x)


def dating(row):
    source = row["source"]
    if source.startswith("timetree"):
        return "TimeTree"
    return "interpolated" if source.startswith("interpolated") else source


print("# 1. record selection: units/representatives.tsv, main against legacy")
old = table(MAIN / "units/representatives.tsv", "unit_id")
new = table(EXP / "legacy_units/representatives.tsv", "unit_id")
column = next(c for c in ("record_id", "processid") if c in next(iter(old.values())))
both = old.keys() & new.keys()
show("BINs in main", len(old))
show("BINs in legacy", len(new))
show("BINs in both", len(both))
show(f"BINs in both with another representative ({column})", sum(old[u][column] != new[u][column] for u in both))
show("BINs dropped (main only)", len(old.keys() - new.keys()))
show("BINs new (legacy only)", len(new.keys() - old.keys()))

print("\n# 2. node queries: backbone/node_ages.tsv, column query_ids, as sets")
old = table(MAIN / "backbone/node_ages.tsv", "node")
new = table(EXP / "legacy_clean/node_ages.tsv", "node")
if old.keys() != new.keys():
    sys.exit("the two backbones do not have the same nodes")
other = {n for n in old if ids(old[n]) != ids(new[n])}
show("nodes", len(old))
show("nodes that send other ids", len(other))
show("  ids in both runs, but others", sum(bool(ids(old[n])) and bool(ids(new[n])) for n in other))
show("  ids in main only", sum(not ids(new[n]) for n in other))
show("  ids in legacy only", sum(not ids(old[n]) for n in other))
show("nodes with the same ids", sum(bool(ids(old[n])) for n in old.keys() - other))
show("nodes without ids in either run", sum(not ids(old[n]) for n in old.keys() - other))

print("\n# 3. TimeTree's answers: mrca questions in main's cache and in the fresh cache")
before = cache(RUN / "B/main/resources/api_cache.json")
after = cache(RUN / "fresh_cache.json.gz")
shared = [k for k in before if k.startswith("mrca:") and k in after]


def age_differs(k):
    a, b = before[k].get("age"), after[k].get("age")
    return a != b if a is None or b is None else abs(float(a) - float(b)) > TOLERANCE


def found_differs(k):
    return {str(x) for x in before[k].get("found") or []} != {str(x) for x in after[k].get("found") or []}


kinds = Counter((age_differs(k), found_differs(k)) for k in shared)
show("mrca questions in main's cache", sum(k.startswith("mrca:") for k in before))
show("mrca questions in both caches", len(shared))
show("  another age or other ids found", sum(kinds.values()) - kinds[False, False])
show("    another age, same ids found", kinds[True, False])
show("    same age, other ids found", kinds[False, True])
show("    another age and other ids found", kinds[True, True])
show("  an age in one cache only", sum((before[k].get("age") is None) != (after[k].get("age") is None) for k in shared))

print("the questions with another age: age in main's cache, age in the fresh cache, NCBI ids asked")
for k in sorted(k for k in shared if age_differs(k)):
    print(f"  {before[k].get('age')}\t{after[k].get('age')}\t{k.removeprefix('mrca:')}")

print(f"\n# 4. the changed node ages (more than {TOLERANCE} Ma)")
changed = {n for n in old if abs(float(old[n]["age"]) - float(new[n]["age"])) > TOLERANCE}
moves = Counter((dating(old[n]), dating(new[n])) for n in changed)
show("node ages that differ", len(changed))
show("switch between TimeTree and interpolation", moves["TimeTree", "interpolated"] + moves["interpolated", "TimeTree"])
for (a, b), count in sorted(moves.items()):
    show(f"  {a} in main, {b} in legacy", count)
show("all nodes that switch, whether or not the age differs",
     sum({dating(old[n]), dating(new[n])} == {"TimeTree", "interpolated"} for n in old))
print("changed ages, by whether the node's ids and its timetree_age differ")
for (q, t), count in sorted(Counter((n in other, old[n]["timetree_age"] != new[n]["timetree_age"])
                                    for n in changed).items()):
    show(f"  ids {'differ' if q else 'same'}, timetree_age {'differs' if t else 'same'}", count)
print("the same, for the changed ages interpolated in both runs")
for (q, t), count in sorted(Counter((n in other, old[n]["timetree_age"] != new[n]["timetree_age"]) for n in changed
                                    if dating(old[n]) == dating(new[n]) == "interpolated").items()):
    show(f"  ids {'differ' if q else 'same'}, timetree_age {'differs' if t else 'same'}", count)

print("\n# inputs (sha256)")
for p in INPUTS:
    show(p.relative_to(RUN), hashlib.sha256(p.read_bytes()).hexdigest())
