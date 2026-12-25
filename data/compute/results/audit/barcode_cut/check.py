"""#221: does the cut to the reference barcodes find the barcode region of genera that have only whole-gene records?

Known truth from genera that have both: in the records of the calibration groups of #83
(data/calibration/records_*.tsv.gz), each genus with at least 3 whole-gene records (over 1,000 bp) and 3 barcodes
(640 to 670 bp) is aligned twice as the workflow does (align codon, trim 0.5, trim_max_length 700):
  truth: its whole-gene records with its barcodes, so the cover of the barcodes finds the region (#210);
  test:  its whole-gene records alone, with trim_reference coi (the reference barcodes, #221).
For each whole-gene record, the start and end of its cut piece in the record's own sequence are compared between
the two (in bases). The four reference records are left out of every genus. Usage, from the repository root,
with MAFFT on the path:
    PYTHONPATH=src python data/compute/results/audit/barcode_cut/check.py OUT.tsv [MAX_GENERA]
"""
import csv
import gzip
import sys

from timegraft import alignment, build

csv.field_size_limit(10 ** 8)
CFG = {"align": "codon", "trim": 0.5, "trim_max_length": 700}
REFERENCE_IDS = {name.split()[0] for name, _ in alignment.references("coi")}


def span(raw, cut):
    piece = cut.replace("-", "")
    at = raw.find(piece)
    return (at, at + len(piece)) if at >= 0 and piece else None


def main(out, limit=None):
    genera = {}
    for group in ("Arthropoda", "Chordata"):
        with gzip.open(f"data/calibration/records_{group}.tsv.gz", "rt") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                seq = row["sequence"]
                if row["record_id"] in REFERENCE_IDS or set(seq) - set("ACGT"):
                    continue
                kind = "whole" if len(seq) > 1000 else "barcode" if 640 <= len(seq) <= 670 else None
                if kind:
                    genera.setdefault((row["class"], row["genus"]), {"whole": [], "barcode": []})[kind].append(
                        (row["record_id"], seq))
    picked = sorted(g for g, r in genera.items() if len(r["whole"]) >= 3 and len(r["barcode"]) >= 3)
    rows, failed = [], []
    for cls, genus in picked[:limit]:
        whole, barcode = genera[(cls, genus)]["whole"][:8], genera[(cls, genus)]["barcode"][:15]
        try:
            truth = dict(build.align_genus(whole + barcode, CFG)[0])
            test, how = build.align_genus(whole, {**CFG, "trim_reference": "coi"})
            untrimmed = len(build.align_genus(whole, CFG)[0][0][1])
        except Exception as error:  # MAFFT failing on a genus is reported, not hidden
            print(genus, "failed:", type(error).__name__, file=sys.stderr)
            failed.append(genus)
            continue
        raw = dict(whole)
        for name, seq in test:
            a, b = span(raw[name], truth[name]), span(raw[name], seq)
            rows.append({"class": cls, "genus": genus, "record_id": name, "length": len(raw[name]),
                         "columns_without_cut": untrimmed, "columns": len(seq), "how": how,
                         "start_truth": a[0] if a else "", "end_truth": a[1] if a else "",
                         "start": b[0] if b else "", "end": b[1] if b else "",
                         "start_off": b[0] - a[0] if a and b else "", "end_off": b[1] - a[1] if a and b else ""})
        print(genus, untrimmed, "->", len(test[0][1]), how, file=sys.stderr)
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(picked[:limit])} genera, {len(failed)} failed in MAFFT: {' '.join(failed)}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else None)
