"""Compare the modes of ages.node_check on the Iberian backbone with the queries of #210 (#204).

    SEEDS="1 2 ... 10" python compare_204.py EXP OUT_DIR MODE [MODE ...]

EXP holds one folder per mode as ``run204.sh`` makes it (``clean``, ``s<seed>``, ``n1`` to ``n5``). Writes to
OUT_DIR:

- ``modes.tsv``: the metrics of ``results_123/compare_modes.py`` (2a, 2b, 5a to 5d, the use of each answer, and
  the shared clades the mode's check flags in one build only), plus the correspondence of #204 on the clean
  build and the shared clades whose correspondence changes with the sample;
- ``seeds.tsv``: 5c and 5d per seed and mode, so that a mode can be compared with ``report`` seed by seed;
- ``switches.tsv``: the shared clades flagged in one build only, as in results_123.

A mode whose name ends in ``_corr`` (``ages.node_check.correspondence: check``) also flags an answer whose
correspondence check is ``wider``, since that mode uses such an answer as it uses a wider one.
"""
import csv
import os
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "results_123"))
import compare_modes as cm  # noqa: E402

SEEDS = tuple(int(s) for s in os.environ.get("SEEDS", "1 2 3 4 5 6 7 8 9 10").split())
cm.SEEDS = SEEDS
_flagged_123 = cm.flagged


def flagged_with_correspondence(row):
    result = _flagged_123(row)
    if result is None:
        return None
    return result or (row.get("timetree_correspondence_check") or "").startswith("wider")


def correspondence(folder):
    """On the clean build: how many answers were asked with enclosing taxa, and what the check made of them;
    over the subsamples: of the clades shared with the clean build, those whose picks' correspondence differs
    (the sample dependence that #210's picker brings, on the genera of the run)."""
    clean = Path(folder) / "clean"
    r = cm.rows(clean)
    with_answer = [x for x in r if x["timetree_age"]]
    corr = Counter(x.get("timetree_correspondence") or "none" for x in with_answer)
    check = Counter((x.get("timetree_correspondence_check") or "").split(";")[0] or "none" for x in with_answer)
    out = {f"clean: answers with correspondence {k}": corr.get(k, 0) for k in ("own", "safe", "indeterminate")}
    out.update({f"clean: correspondence check {k}": check.get(k, 0) for k in ("own", "within", "wider", "unchecked")})
    cg = cm.node_genera(clean)
    crow = {cg[x["node"]]: x for x in r}
    shared = changed = 0
    for s in SEEDS:
        sg = cm.node_genera(Path(folder) / f"s{s}")
        keep = set().union(*sg.values())
        same = {}
        for genera in sorted(crow, key=len):
            same.setdefault(genera & keep, genera)
        for x in cm.rows(Path(folder) / f"s{s}"):
            genera = sg[x["node"]]
            if genera not in same or len(genera) < 2:
                continue
            c = crow[same[genera]]
            if not (c["timetree_age"] and x["timetree_age"]):
                continue
            shared += 1
            changed += (c.get("timetree_correspondence") or "") != (x.get("timetree_correspondence") or "")
    out["shared clades whose correspondence changes with the sample"] = f"{changed} of {shared}"
    return out


def per_seed(folder):
    clean = Path(folder) / "clean"
    return {s: cm.subsample_metrics(clean, [Path(folder) / f"s{s}"]) for s in SEEDS}


def main():
    exp, out_dir, *modes = sys.argv[1:]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    table, switches, seeds = {}, [], {}
    for mode in modes:
        cm.flagged = flagged_with_correspondence if "_corr" in mode else _flagged_123
        table[mode], sw = cm.evaluate(Path(exp) / mode)
        table[mode].update(correspondence(Path(exp) / mode))
        switches += [{"mode": mode, **x} for x in sw]
        seeds[mode] = per_seed(Path(exp) / mode)
    cm.flagged = _flagged_123
    metrics = list(next(iter(table.values())))
    with open(out_dir / "modes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["metric", *modes])
        for m in metrics:
            w.writerow([m, *(table[mode].get(m, "") for mode in modes)])
    with open(out_dir / "seeds.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["seed", *(f"{mode} {k}" for mode in modes for k in ("5c", "5d"))])
        for s in SEEDS:
            w.writerow([s, *(f"{v:.3f}" for mode in modes for v in (seeds[mode][s][0], seeds[mode][s][2]))])
    with open(out_dir / "switches.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, ["mode", "seed", "node", "n_genera", "example_genera", "clean_check", "subsample_check",
                               "clean_use", "subsample_use", "factor"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(switches)
    print(open(out_dir / "modes.tsv").read())


if __name__ == "__main__":
    main()
