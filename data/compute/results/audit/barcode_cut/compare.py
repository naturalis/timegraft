"""Before and after #221 on the genera of the #150 slice whose alignments were longer than 860 columns.

    python compare.py BEFORE_OUT AFTER_OUT GENERA.txt OUT.tsv

BEFORE_OUT and AFTER_OUT are downstream.py outputs of the same genera, units and backbone, at epic-130 and at the
branch of #221. Per genus: alignment columns, how it was aligned, the smallest pairwise overlap, units set aside by
the overlap screen, status, crown age and its source, barcode age and TimeTree crown, before and after. Prints a
summary; a genus whose alignment was not cut must come out the same in every column but the run times.
"""
import csv
import statistics
import sys

COLUMNS = ("status", "align", "aln_columns", "min_pair_overlap", "overlap_set_aside", "outgroup_set_aside",
           "n_units", "crown_age", "crown_source", "barcode_age", "timetree_crown", "crown_plausibility")


def _rows(out):
    with open(f"{out}/provenance.tsv", newline="") as handle:
        return {r["genus"]: r for r in csv.DictReader(handle, delimiter="\t")}


def _num(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def main(before, after, genera, out):
    wanted = [g.strip() for g in open(genera) if g.strip()]
    b, a = _rows(before), _rows(after)
    rows, cut, uncut_changed, missing = [], [], [], []
    for genus in wanted:
        if genus not in b or genus not in a:
            missing.append(genus)
            continue
        x, y = b[genus], a[genus]
        row = {"genus": genus}
        for col in COLUMNS:
            row[f"{col}_before"], row[f"{col}_after"] = x.get(col, ""), y.get(col, "")
        ca, cb = _num(y.get("crown_age")), _num(x.get("crown_age"))
        row["crown_ratio"] = f"{ca / cb:.3f}" if ca and cb else ""
        rows.append(row)
        if "cut to the reference barcodes" in (y.get("align") or ""):
            cut.append(row)
        elif any(x[k] != y.get(k) for k in x if not k.endswith("_seconds")):
            uncut_changed.append(genus)
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    flagged = [r["genus"] for r in rows if "not cut" in r["align_after"]]
    print(f"{len(wanted)} genera listed, {len(rows)} in both runs, missing: {' '.join(missing) or 'none'}")
    print(f"cut to the reference barcodes: {len(cut)}; flagged as not cut: {len(flagged)} {' '.join(flagged)}")
    if cut:
        cols_b = [int(r["aln_columns_before"]) for r in cut if r["aln_columns_before"]]
        cols_a = [int(r["aln_columns_after"]) for r in cut if r["aln_columns_after"]]
        ratios = [float(r["crown_ratio"]) for r in cut if r["crown_ratio"]]
        print(f"columns of the cut genera: median {statistics.median(cols_b)} before, {statistics.median(cols_a)} after"
              f" (after: {min(cols_a)} to {max(cols_a)})")
        if ratios:
            print(f"crown age after/before: median {statistics.median(ratios):.3f}, {min(ratios):.3f} to {max(ratios):.3f}")
        changed_screen = [r["genus"] for r in cut if r["overlap_set_aside_before"] != r["overlap_set_aside_after"]]
        changed_status = [r["genus"] for r in cut if r["status_before"] != r["status_after"]]
        print(f"overlap screen changed: {' '.join(changed_screen) or 'none'}; status changed: {' '.join(changed_status) or 'none'}")
    print(f"not cut but changed (must be none): {' '.join(uncut_changed) or 'none'}")
    return 1 if uncut_changed or missing else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:5]))
