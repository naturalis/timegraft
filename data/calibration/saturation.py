"""Saturation plateau of COI per class, fitted on the calibration groups (#83).

    PYTHONPATH=src python data/calibration/saturation.py data/validation data/calibration OUT [--boot 200]

For each calibration group (``genera.tsv``, from ``genera.py``) the mapped ingroup tips of its dated tree are
given one BIN each (the BIN with most records, as in the mapping); where several tips share a BIN, the first by
label stands for it, so every BIN pair counts once. Each BIN gets one sequence (the k-mer medoid of
its records, ``timegraft.units.medoid``, as the pipeline chooses it). The sequences of a group are aligned with
MAFFT and every pair of tips with different BINs gives one point: its K2P distance d against the age T of the
tips' most recent common ancestor in the reference tree (Ma).

Model, per pair: d = P (1 - exp(-2 r T / P)), the saturation curve that ``timegraft.dating.saturation_factor``
inverts, with a plateau P shared by the groups of a class and a rate r per group (rates are not pooled: #18
showed they differ between clades). Fitted by least squares on all pairs. Pairs are not independent, so the
uncertainty comes from a bootstrap over tips within each group (``--boot`` replicates), not from the fit.

The pipeline's plateau (``crown_age.plausibility.saturation``) is a root-to-tip distance. Within a genus tree
that is ultrametric in expectation, root-to-tip is half the pairwise distance at the crown, so the
root-to-tip plateau is P / 2. The cap (``saturation_cap``) that #83 asks for is then derived, as the issue
proposes, by holding the factor flat from the lower 95% bound of the plateau: cap = P_lower / P.

Writes OUT/pairs.tsv (every point), OUT/plateau.tsv (per group and per class: P, its bootstrap interval,
rates, the root-to-tip plateau and the derived cap) and prints a summary. Only calibration trees are read
(Gate 1 metric 6).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import random
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "data/validation/scripts"))
from timegraft import distances, units  # noqa: E402
from timegraft.build import align_mafft  # noqa: E402
import map_tips  # noqa: E402


def read_records(folder: Path) -> dict[str, list[dict]]:
    by_unit = defaultdict(list)
    for path in sorted(folder.glob("records_*.tsv.gz")):
        with gzip.open(path, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["sequence"]:
                    by_unit[r["unit_id"]].append(r)
    return by_unit


def top_unit(cell: str) -> str | None:
    """'BOLD:A(6);BOLD:B(2)' -> 'BOLD:A' (most records; the mapping lists them in that order)."""
    best = None
    for item in filter(None, cell.split(";")):
        unit, _, n = item.rpartition("(")
        n = int(n.rstrip(")"))
        if best is None or n > best[1]:
            best = (unit, n)
    return best[0] if best else None


def tree_ages(validation: Path, cid: str):
    spec = map_tips.TREES[cid]
    paths = map_tips._paths(validation, spec)
    tree = map_tips.read_tree(paths[0] if isinstance(paths, list) else paths, spec["schema"])
    tree.calc_node_ages(is_force_max_age=True)
    scale = 100.0 if tree.seed_node.age < 10 else 1.0  # MCMCTree trees are in units of 100 Myr
    return tree, scale


def group_pairs(validation: Path, cid: str, records: dict[str, list[dict]]) -> list[dict]:
    rows = [r for r in csv.DictReader(open(validation / "mappings" / f"{cid}.tsv"), delimiter="\t")
            if r["ingroup"] == "yes" and r["mapped"] == "yes"]
    tips = {}
    for r in rows:
        unit = top_unit(r["units"])
        if unit and unit in records:
            tips[r["tip"]] = unit
    # one tip per BIN (the first by label), so that a BIN pair is one observation however many tips map to
    # its BINs; the bootstrap then resamples BINs, not tips
    first = {}
    for tip in sorted(tips):
        first.setdefault(tips[tip], tip)
    tips = {tip: unit for unit, tip in first.items()}
    reps = {u: units.medoid(records[u])["sequence"] for u in set(tips.values())}
    if len(reps) < 3:
        return []
    order = sorted(reps)
    aligned = dict(align_mafft([(u, reps[u]) for u in order]))
    dist = distances.k2p_matrix([aligned[u].upper() for u in order])
    index = {u: i for i, u in enumerate(order)}
    tree, scale = tree_ages(validation, cid)
    leaves = {leaf.taxon.label: leaf for leaf in tree.leaf_node_iter() if leaf.taxon.label in tips}
    pdm = tree.phylogenetic_distance_matrix()
    names = sorted(leaves)
    out = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ua, ub = tips[a], tips[b]
            if ua == ub:
                continue
            age = pdm.mrca(leaves[a].taxon, leaves[b].taxon).age * scale
            out.append({"group": cid, "tip_a": a, "tip_b": b, "unit_a": ua, "unit_b": ub,
                        "age": round(age, 4), "k2p": round(float(dist[index[ua], index[ub]]), 5)})
    return out


def curve(plateau, rate, age):
    return plateau * (1 - np.exp(-2 * rate * age / plateau))


def fit(pairs: list[dict]) -> dict:
    """Shared plateau, one rate per group; least squares on all pairs."""
    groups = sorted({p["group"] for p in pairs})
    gi = np.array([groups.index(p["group"]) for p in pairs])
    age = np.array([p["age"] for p in pairs])
    d = np.array([p["k2p"] for p in pairs])
    keep = d < distances.DEFAULT_MAX_DISTANCE  # pairs the K2P formula could not resolve carry no information

    def residuals(x):
        return (curve(x[0], x[1:][gi], age) - d)[keep]

    x0 = np.r_[max(d[keep].max(), 0.05), np.full(len(groups), 0.01)]
    res = least_squares(residuals, x0, bounds=(np.r_[1e-3, np.zeros(len(groups))], np.inf))
    return {"plateau": float(res.x[0]), "rates": dict(zip(groups, map(float, res.x[1:]))), "n": int(keep.sum())}


def bootstrap(pairs: list[dict], n: int, seed: int) -> list[float]:
    """Resample tips within each group with replacement; a pair is kept once per draw of both its tips."""
    rng = random.Random(seed)
    by_group = defaultdict(list)
    for p in pairs:
        by_group[p["group"]].append(p)
    out = []
    for _ in range(n):
        sample = []
        for group, ps in by_group.items():
            tips = sorted({p["tip_a"] for p in ps} | {p["tip_b"] for p in ps})
            weight = defaultdict(int)
            for t in (rng.choice(tips) for _ in tips):
                weight[t] += 1
            sample += [p for p in ps for _ in range(weight[p["tip_a"]] * weight[p["tip_b"]])]
        if len({p["group"] for p in sample}) == len(by_group):
            out.append(fit(sample)["plateau"])
    return out


def summarise(label: str, pairs: list[dict], n_boot: int, seed: int) -> dict:
    point = fit(pairs)
    boot = sorted(bootstrap(pairs, n_boot, seed)) if n_boot else []
    lo, hi = (np.quantile(boot, [0.025, 0.975]) if boot else (float("nan"), float("nan")))
    return {"set": label, "groups": ",".join(sorted(point["rates"])), "pairs": point["n"],
            "plateau_pairwise": round(point["plateau"], 4), "lower95": round(float(lo), 4),
            "upper95": round(float(hi), 4), "plateau_root_to_tip": round(point["plateau"] / 2, 4),
            "cap_from_lower": round(float(lo) / point["plateau"], 3) if boot else "",
            "rates_per_Ma": ";".join(f"{g}={r:.5f}" for g, r in sorted(point["rates"].items())),
            "boot": len(boot)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("validation", type=Path)
    ap.add_argument("calibration", type=Path, help="folder with genera.tsv and records_*.tsv.gz")
    ap.add_argument("out", type=Path)
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--seed", type=int, default=83)
    args = ap.parse_args(argv)
    groups = defaultdict(set)
    for r in csv.DictReader(open(args.calibration / "genera.tsv"), delimiter="\t"):
        groups[r["class"]].add(r["group"])
    records = read_records(args.calibration)
    args.out.mkdir(parents=True, exist_ok=True)
    pairs = {cid: group_pairs(args.validation, cid, records) for cs in groups.values() for cid in sorted(cs)}
    with open(args.out / "pairs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["group", "tip_a", "tip_b", "unit_a", "unit_b", "age", "k2p"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        for cid in sorted(pairs):
            w.writerows(pairs[cid])
    rows = []
    for cid in sorted(pairs):
        if pairs[cid]:
            rows.append(summarise(cid, pairs[cid], args.boot, args.seed))
    for cls, cids in sorted(groups.items()):
        pooled = [p for cid in sorted(cids) for p in pairs[cid]]
        if len({p["group"] for p in pooled}) > 1:
            rows.append(summarise(cls, pooled, args.boot, args.seed))
    with open(args.out / "plateau.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print("\t".join(str(v) for v in r.values()))


if __name__ == "__main__":
    main()
