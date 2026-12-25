"""Every genus of a build, built or listed with the reason it was not (#152, acceptance criterion 2).

    python data/builds/bold-coi-1/genera_report.py RECORDS OUTDIR REPORT.tsv

RECORDS is the record table the build read; OUTDIR its output folder. A genus of the records is accounted for
at the first step that explains it, in the order of the workflow:

- ``no_unit``: none of its units became a representative of the genus. The reason is that of its records'
  rejections in ``units/rejected.tsv`` (the commonest, with counts), or, where its units were not rejected but
  left without a genus (``units/unassigned.tsv``: no genus, conflicting genera), that reason;
- ``screened_out``: its representatives were all set aside by screening (``units/screened_unassigned.tsv``);
- ``not_in_backbone``: listed in ``genera/missing_from_backbone.tsv``;
- the genus's ``status`` in ``provenance.tsv``: ``subtree`` and ``single_unit`` are built, any other status
  (such as ``pruned``) is the reason it was not;
- ``unaccounted``: none of these, which the report counts as an error.

Writes one row per genus (genus, built, reason, records, units) and prints the counts per reason. Exits 1 if
any genus is unaccounted, 0 otherwise.
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

BUILT = {"subtree", "single_unit"}
csv.field_size_limit(sys.maxsize)


def rows(path: Path):
    if not path.exists():
        return
    with open(path, newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def report(records: Path, out: Path) -> list[dict]:
    n_records: Counter = Counter()
    units: dict[str, set] = defaultdict(set)
    for r in rows(records):
        if r.get("genus"):
            n_records[r["genus"]] += 1
            units[r["genus"]].add(r["unit_id"])
    reps = {r["genus"] for r in rows(out / "units" / "representatives.tsv")}
    screened = {r["genus"] for r in rows(out / "units" / "screened_representatives.tsv")}
    rejected: dict[str, Counter] = defaultdict(Counter)
    for r in rows(out / "units" / "rejected.tsv"):
        rejected[r["genus"]][r["reason"]] += 1
    unit_reason = {r["unit_id"]: r["reason"] for r in rows(out / "units" / "unassigned.tsv")}
    screen_reason: dict[str, Counter] = defaultdict(Counter)
    for r in rows(out / "units" / "screened_unassigned.tsv"):
        for g in (r.get("genera") or "").split(","):
            if g:
                screen_reason[g][r["reason"]] += 1
    missing = {r["genus"] for r in rows(out / "genera" / "missing_from_backbone.tsv")}
    status = {r["genus"]: r["status"] for r in rows(out / "provenance.tsv")}

    def counted(c: Counter) -> str:
        return "; ".join(f"{k} ({v})" for k, v in c.most_common())

    table = []
    for genus in sorted(n_records):
        if genus not in reps:
            why = Counter(unit_reason[u] for u in units[genus] if u in unit_reason)
            reason = "no_unit: " + (counted(rejected[genus]) or counted(why) or "no representative")
            built = False
        elif genus not in screened:
            reason, built = "screened_out: " + (counted(screen_reason[genus]) or "set aside by screening"), False
        elif genus in missing:
            reason, built = "not_in_backbone", False
        elif genus in status:
            built = status[genus] in BUILT
            reason = status[genus]
        else:
            reason, built = "unaccounted", False
        table.append({"genus": genus, "built": "yes" if built else "no", "reason": reason,
                      "records": n_records[genus], "units": len(units[genus])})
    return table


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    records, out, target = Path(argv[0]), Path(argv[1]), Path(argv[2])
    table = report(records, out)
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
