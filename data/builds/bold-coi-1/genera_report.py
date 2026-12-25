"""Every genus of a build, built or listed with the reason it was not (#152, acceptance criterion 2).

    python data/builds/bold-coi-1/genera_report.py RECORDS OUTDIR REPORT.tsv

RECORDS is the record table the build read; OUTDIR its output folder. Every table below is an output of the
frozen COI workflow and must exist with its columns; a missing table, a missing column, or a row with the
wrong number of fields stops the report (exit 2), so that absent evidence is never read as an explanation.

A genus of the records is accounted for at the first step that explains it, in the order of the workflow, and
only by evidence in that step's table:

- ``no_unit``: none of its units is a representative of the genus, and each of its units is explained: every
  one of its records (by record id, whatever their genus) rejected by the filter (``units/rejected.tsv``; the reasons are counted per record), the unit left without a genus
  (``units/unassigned.tsv``: no genus, conflicting genera), or the unit assigned to another genus by the
  majority of its records (``units/representatives.tsv``);
- ``screened_out``: its representatives are all set aside by screening, each listed in
  ``units/screened_unassigned.tsv`` (the reasons counted);
- ``not_in_backbone``: listed in ``genera/missing_from_backbone.tsv``;
- the genus's ``status`` in ``provenance.tsv``: ``subtree`` and ``single_unit`` are built, any other status
  (such as ``pruned``) is the reason it was not;
- ``unaccounted``: anything else, including a step whose evidence does not explain all the genus's units. A
  blank reason or status explains nothing.

Writes one row per genus (genus, built, reason, records, units) and prints the counts per reason. Exits 1 if
any genus is unaccounted, 2 if the evidence is incomplete, 0 otherwise.
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

BUILT = {"subtree", "single_unit"}
TABLES = {  # path under OUTDIR: the columns the report reads
    "units/rejected.tsv": ("record_id", "unit_id", "genus", "reason"),
    "units/unassigned.tsv": ("unit_id", "reason"),
    "units/representatives.tsv": ("unit_id", "genus"),
    "units/screened_representatives.tsv": ("unit_id", "genus"),
    "units/screened_unassigned.tsv": ("unit_id", "reason"),
    "genera/missing_from_backbone.tsv": ("genus",),
    "provenance.tsv": ("genus", "status"),
}
csv.field_size_limit(sys.maxsize)


class Incomplete(Exception):
    """A table the report needs is missing, lacks a column, or has a malformed row."""


def rows(path: Path, columns: tuple[str, ...]):
    if not path.is_file():
        raise Incomplete(f"{path}: missing")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise Incomplete(f"{path}: empty, no header")
        lacking = [c for c in columns if c not in reader.fieldnames]
        if lacking:
            raise Incomplete(f"{path}: lacks column(s) {', '.join(lacking)}")
        for row in reader:
            if None in row or None in row.values():
                raise Incomplete(f"{path}, line {reader.line_num}: wrong number of fields (truncated?)")
            yield row


def report(records: Path, out: Path) -> list[dict]:
    t = {name: list(rows(out / name, cols)) for name, cols in TABLES.items()}
    n_records: Counter = Counter()
    units: dict[str, set] = defaultdict(set)
    unit_records: dict[str, set] = defaultdict(set)   # per unit: its record ids, whatever their genus
    for r in rows(records, ("record_id", "unit_id", "genus")):
        unit_records[r["unit_id"]].add(r["record_id"])
        if r["genus"]:
            n_records[r["genus"]] += 1
            units[r["genus"]].add(r["unit_id"])
    rep_genus = {r["unit_id"]: r["genus"] for r in t["units/representatives.tsv"]}
    reps = set(rep_genus.values())
    screened = {r["genus"] for r in t["units/screened_representatives.tsv"]}
    screened_units = {r["unit_id"] for r in t["units/screened_representatives.tsv"]}
    rejected: dict[str, dict] = defaultdict(dict)   # per unit: record id -> the reason it was rejected
    for r in t["units/rejected.tsv"]:
        if r["reason"]:                              # a blank reason explains nothing
            rejected[r["unit_id"]][r["record_id"]] = r["reason"]
    unassigned = {r["unit_id"]: r["reason"] for r in t["units/unassigned.tsv"] if r["reason"]}
    screened_out = {r["unit_id"]: r["reason"] for r in t["units/screened_unassigned.tsv"] if r["reason"]}
    missing = {r["genus"] for r in t["genera/missing_from_backbone.tsv"]}
    status = {r["genus"]: r["status"] for r in t["provenance.tsv"] if r["status"]}

    def counted(c: Counter) -> str:
        return "; ".join(f"{k} ({v})" for k, v in c.most_common())

    table = []
    for genus in sorted(n_records):
        own = units[genus]
        if genus not in reps:
            why: Counter = Counter()
            for u in own:
                if u in rep_genus:
                    why["assigned to another genus by majority"] += 1
                elif u in unassigned:
                    why[unassigned[u]] += 1
                elif unit_records[u] and unit_records[u] <= set(rejected[u]):   # every record rejected
                    for record in unit_records[u]:
                        why[f"rejected {rejected[u][record]}"] += 1
                else:
                    why["unexplained"] += 1
            if why["unexplained"]:
                reason, built = "unaccounted", False
            else:
                reason, built = "no_unit: " + counted(why), False
        elif genus not in screened:
            mine = [u for u, g in rep_genus.items() if g == genus]
            if mine and all(u in screened_out and u not in screened_units for u in mine):
                reason = "screened_out: " + counted(Counter(screened_out[u] for u in mine))
            else:
                reason = "unaccounted"
            built = False
        elif genus in missing:
            reason, built = "not_in_backbone", False
        elif genus in status:
            built = status[genus] in BUILT
            reason = status[genus]
        else:
            reason, built = "unaccounted", False
        table.append({"genus": genus, "built": "yes" if built else "no", "reason": reason,
                      "records": n_records[genus], "units": len(own)})
    return table


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print("usage: genera_report.py RECORDS OUTDIR REPORT.tsv", file=sys.stderr)
        return 2
    records, out, target = Path(argv[0]), Path(argv[1]), Path(argv[2])
    try:
        table = report(records, out)
    except Incomplete as e:
        print(f"ERROR: incomplete evidence: {e}", file=sys.stderr)
        return 2
    if not table:
        print(f"ERROR: no genus in {records}", file=sys.stderr)
        return 2
    with open(target, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["genus", "built", "reason", "records", "units"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    kinds = Counter(r["reason"].split(":")[0] for r in table)
    built = sum(r["built"] == "yes" for r in table)
    print(f"genera\t{len(table)}\nbuilt\t{built}\nnot built\t{len(table) - built}")
    for k, v in kinds.most_common():
        print(f"reason {k}\t{v}")
    if kinds.get("unaccounted"):
        print(f"ERROR: {kinds['unaccounted']} genera unaccounted for", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
