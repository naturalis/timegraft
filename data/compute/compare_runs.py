"""What changed between two runs of the same records (#210, step 4): records, units, representatives, genus
subtrees, set-aside units and the grafted tree.

    PYTHONPATH=src python data/compute/compare_runs.py BEFORE_RUN AFTER_RUN OUT_DIR

BEFORE_RUN and AFTER_RUN are output directories of the workflow (``outdir``), such as ``results/compute`` and
the same configuration run again after a change. Writes to OUT_DIR:

- ``units.tsv``: units present in only one run, or whose representative changed, with the record and its length
  in unambiguous bases in each run;
- ``genera.tsv``: per genus in either run, the status, units, crown age and route in each, the ratio of the crown
  ages, the units set aside from the alignment (``overlap_set_aside``) in the second, and, before and after, what
  each crown age rests on (its source, decision, barcode and TimeTree ages, bounds, stem age, root-to-tip, outliers);
- ``summary.md``: the figures in short, including the K2P warnings about pairs without a site in common in the
  second run's shard logs.
"""
from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import Counter
from pathlib import Path

csv.field_size_limit(sys.maxsize)


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def acgt(seq: str) -> int:
    return sum(seq.upper().count(b) for b in "ACGT")


def provenance(run: Path) -> dict[str, dict]:
    rows = read_tsv(run / "provenance.tsv")
    if not rows:  # the shards, where the run stopped before the graft
        rows = [r for p in sorted((run / "subtrees").glob("shard_*.tsv")) for r in read_tsv(p)]
    return {r["genus"]: r for r in rows}


def tree_stats(path: Path) -> tuple[int, float] | None:
    if not path.exists():
        return None
    import dendropy
    tree = dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True, rooting="force-rooted")
    return len(tree.leaf_nodes()), sum(e.length or 0.0 for e in tree.postorder_edge_iter())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("before", type=Path)
    ap.add_argument("after", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    md = [f"# {a.after} against {a.before}", ""]

    rej = [Counter(r["reason"] for r in read_tsv(run / "units" / "rejected.tsv")) for run in (a.before, a.after)]
    kept = [len(read_tsv(run / "units" / "filtered.tsv")) for run in (a.before, a.after)]
    md.append(f"- **Records kept by the filter:** {kept[0]:,} before, {kept[1]:,} after.")
    for reason in sorted(set(rej[0]) | set(rej[1])):
        md.append(f"  - rejected as `{reason}`: {rej[0][reason]:,} before, {rej[1][reason]:,} after")

    reps = [{r["unit_id"]: r for r in read_tsv(run / "units" / "screened_representatives.tsv")}
            for run in (a.before, a.after)]
    rows, gains = [], []
    for unit in sorted(set(reps[0]) | set(reps[1])):
        b, f = reps[0].get(unit), reps[1].get(unit)
        if b and f and b["record_id"] == f["record_id"]:
            continue
        lb, lf = (acgt(b["sequence"]) if b else ""), (acgt(f["sequence"]) if f else "")
        change = "lost" if not f else "new" if not b else "representative"
        if change == "representative":
            gains.append(min(lf, 700) - min(lb, 700))
        rows.append({"unit_id": unit, "change": change, "genus": (f or b)["genus"],
                     "before_record": b["record_id"] if b else "", "before_length": lb,
                     "after_record": f["record_id"] if f else "", "after_length": lf})
    write_tsv(a.out / "units.tsv", rows, ["unit_id", "change", "genus", "before_record", "before_length",
                                          "after_record", "after_length"])
    c = Counter(r["change"] for r in rows)
    md.append(f"- **Units building genus subtrees:** {len(reps[0]):,} before, {len(reps[1]):,} after; "
              f"{c['lost']:,} lost, {c['new']:,} new, {c['representative']:,} with another representative"
              + (f" (gain in length within the barcode: median {statistics.median(gains):.0f}, "
                 f"largest {max(gains)})" if gains else "") + ".")

    prov = [provenance(run) for run in (a.before, a.after)]
    WHY = ("crown_source", "crown_decision", "barcode_age", "timetree_crown", "crown_lower", "crown_upper",
           "crown_upper_source", "stem_age", "root_to_tip", "rate_outliers")
    grows, ratios, moved = [], [], []
    for genus in sorted(set(prov[0]) | set(prov[1])):
        b, f = prov[0].get(genus, {}), prov[1].get(genus, {})
        ratio = ""
        if b.get("crown_age") and f.get("crown_age"):
            ratio = float(f["crown_age"]) / float(b["crown_age"]) if float(b["crown_age"]) else ""
            if ratio != "":
                ratios.append(ratio)
                if abs(ratio - 1) > 0.1:
                    moved.append(genus)
        grows.append({"genus": genus, "status_before": b.get("status", ""), "status_after": f.get("status", ""),
                      "units_before": b.get("n_units", ""), "units_after": f.get("n_units", ""),
                      "crown_before": b.get("crown_age", ""), "crown_after": f.get("crown_age", ""),
                      "ratio": f"{ratio:.3f}" if ratio != "" else "", "route_before": b.get("route", ""),
                      "route_after": f.get("route", ""), "aln_columns": f.get("aln_columns", ""),
                      "min_pair_overlap": f.get("min_pair_overlap", ""),
                      "overlap_set_aside": f.get("overlap_set_aside", ""),
                      # what the crown age rests on in each run, to explain the genera that moved
                      **{f"{k}_{when}": r.get(k, "") for k in WHY for when, r in (("before", b), ("after", f))}})
    write_tsv(a.out / "genera.tsv", grows, list(grows[0]) if grows else ["genus"])
    status = [Counter(r.get("status", "") for r in p.values()) for p in prov]
    md.append(f"- **Genera:** {len(prov[0]):,} before, {len(prov[1]):,} after; subtrees {status[0]['subtree']:,} "
              f"and {status[1]['subtree']:,}.")
    if ratios:
        q = statistics.quantiles(ratios, n=10) if len(ratios) > 1 else [ratios[0]] * 9
        md.append(f"- **Crown ages, after / before** ({len(ratios):,} genera in both): median "
                  f"{statistics.median(ratios):.3f}, 10th to 90th percentile {q[0]:.3f} to {q[-1]:.3f}; "
                  f"{len(moved)} genera moved by more than 10%" + (f": {', '.join(moved[:15])}" if moved else "") + ".")
    aside = [r for r in grows if r["overlap_set_aside"]]
    md.append(f"- **Set aside for overlap:** {sum(len(r['overlap_set_aside'].split(';')) for r in aside)} units in "
              f"{len(aside)} genera" + (f" ({', '.join(r['genus'] for r in aside[:15])})" if aside else "") + ".")
    cols = [int(r["aln_columns"]) for r in grows if r["aln_columns"]]
    if cols:
        md.append(f"- **Alignment length after:** median {statistics.median(cols):.0f} columns, largest {max(cols)}.")

    placed = [Counter(r["status"] for r in read_tsv(run / "units_placed.tsv")) for run in (a.before, a.after)]
    md.append("- **Units placed after grafting:** " + "; ".join(
        f"{s} {placed[0][s]:,} before, {placed[1][s]:,} after" for s in sorted(set(placed[0]) | set(placed[1]))) + ".")
    reasons = Counter(r["reason"] for p in sorted((a.after / "subtrees").glob("set_aside_*.tsv")) for r in read_tsv(p))
    if reasons:
        md.append("- **Set aside from genus subtrees, after:** " + ", ".join(f"{k} {v}" for k, v in sorted(reasons.items())) + ".")

    trees = [tree_stats(run / "timegraft.tre") for run in (a.before, a.after)]
    if all(trees):
        md.append(f"- **The tree:** {trees[0][0]:,} tips and total length {trees[0][1]:,.0f} My before; "
                  f"{trees[1][0]:,} tips and {trees[1][1]:,.0f} My after ({trees[1][1] / trees[0][1]:.3f}).")
    warnings = sum(1 for p in (a.after / "logs").glob("build_shard_*.log") for line in open(p, errors="replace")
                   if "no site in common" in line)
    md.append(f"- **K2P warnings about pairs without a site in common, after:** {warnings}.")
    (a.out / "summary.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
