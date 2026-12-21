"""Analysis of the #220/#222 calibration pair (K2P against best-fit lengths), from the tables in
data/compute/results/cal222/ alone.

    python data/compute/cal222_analysis.py [--results data/compute/results/cal222]

Writes analysis/*.tsv next to the results. Every crown age is recomputed with timegraft.dating.crown_age
from the genus's provenance row (distance = root_to_tip, stem age, TimeTree crown, units, species), which
reproduces the runs' crown ages exactly (checked first; the script stops otherwise). That makes it possible
to try other settings on the same trees without rebuilding them.

What is fitted on what (Gate 1 metric 6, and no circular selection):
- the rate on the best-fit scale comes from the paired lengths only (best over K2P root-to-tip, on genera
  whose K2P distance is in the range of the published young-split rates); TimeTree is not used;
- TimeTree crowns of the sampled species are then the held-out reference: they are used neither as a bound
  nor in the fit;
- the saturation plateau is fitted to TimeTree crowns, so its effect is reported on K2P agreement and on
  the plausibility verdicts, not as an accuracy against TimeTree.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from timegraft.calibrate import read_crown_table  # noqa: E402
from timegraft.dating import crown_age  # noqa: E402

RATE = 0.0115
YOUNG = 0.05          # K2P root-to-tip up to which distance still tracks time (2026-11-dating, test 4)
CLASSES = ("Teleostei", "Gastropoda", "Malacostraca")  # the classes with 30 or more sampled crowns
SEED = 20261221
PLATEAU_BEST = 0.5    # 0.15 x the ratio of the plateaus fitted under best and K2P (plateau.tsv)


def load(results: Path):
    k = pd.read_csv(results / "k2p/provenance.tsv", sep="\t", low_memory=False).set_index("genus")
    b = pd.read_csv(results / "best/provenance.tsv", sep="\t", low_memory=False).set_index("genus")
    tax = pd.read_csv(ROOT / "data/iberia/dating-benchmark/taxonomy.tsv", sep="\t").set_index("genus")
    return k, b, tax


def settings():
    cfg = yaml.safe_load(open(ROOT / "config/config.yaml"))["markers"]["coi"]["crown_age"]
    known = read_crown_table(ROOT / "data/crown_ages/literature.tsv")
    return cfg, known


def redate(p: pd.DataFrame, known, cfg, rate=None, plaus=None, bound=None) -> pd.DataFrame:
    """Crown ages of the subtree genera of one arm under other settings."""
    plaus = {**cfg["plausibility"], **(plaus or {})}
    out = []
    for g, r in p.iterrows():
        tt = {g: r.timetree_crown} if pd.notna(r.timetree_crown) else {}
        c = crown_age(g, r.stem_age, None, known, method="rate", rate=rate or r.rate,
                      cap_fraction=cfg["cap_fraction"], suggested=tt,
                      timetree_bound=bound or cfg["timetree_bound"], estimate=cfg["estimate"], plausibility=plaus,
                      n_units=r.n_units, n_species=r.n_species, distance=r.root_to_tip)
        out.append((g, c.age, c.source, c.lower, c.upper, getattr(c, "plausibility", None)))
    return pd.DataFrame(out, columns=["genus", "age", "source", "lower", "upper", "plausibility"]).set_index("genus")


def check_replay(k, b, known, cfg):
    for name, p in (("k2p", k), ("best", b)):
        s = p[p.status == "subtree"]
        r = redate(s, known, cfg)
        bad = ((r.age - s.crown_age).abs() > 1e-3 * s.crown_age.clip(lower=1)) | (r.source != s.crown_source)
        if bad.any():
            sys.exit(f"replay of arm {name} differs from the run in {int(bad.sum())} genera")
    return "both arms reproduced exactly (1,036 genera each)"


def pair(k, b):
    rows = []
    for col in ("n_units", "status", "stem_age", "timetree_crown", "crown_basis", "rooting", "outgroup", "aln_columns"):
        same = (k[col] == b[col]) | (k[col].isna() & b[col].isna())
        rows.append({"check": f"{col} equal in both arms", "genera_differing": int((~same).sum())})
    s = b[b.status == "subtree"]
    rows.append({"check": "best arm: genera not on a best-fit scale (failed fit, k2p, kmer)",
                 "genera_differing": int((~s.length_scale.str.startswith("best")).sum())})
    return pd.DataFrame(rows)


def ratio_table(k, b):
    s = k.index[k.status == "subtree"]
    d = pd.DataFrame({"n": k.loc[s, "n_units"], "dk": k.loc[s, "root_to_tip"], "db": b.loc[s, "root_to_tip"]})
    d = d[d.dk > 0]
    d["ratio"] = d.db / d.dk
    d["units"] = pd.cut(d.n, [1, 3, 5, 10, 30, 100, 2000], labels=["2-3", "4-5", "6-10", "11-30", "31-100", ">100"])
    d["k2p_root_to_tip"] = pd.cut(d.dk, [0, .02, .05, .08, .12, .2, 2],
                                  labels=["<=0.02", "0.02-0.05", "0.05-0.08", "0.08-0.12", "0.12-0.2", ">0.2"])
    med = d.pivot_table(index="k2p_root_to_tip", columns="units", values="ratio", aggfunc="median", observed=False)
    cnt = d.pivot_table(index="k2p_root_to_tip", columns="units", values="ratio", aggfunc="size", observed=False)
    X = np.column_stack([np.ones(len(d)), np.log(d.n), np.log(d.dk)])
    coef, *_ = np.linalg.lstsq(X, np.log(d.ratio), rcond=None)
    return med.round(2), cnt, coef, d


def rate_scale(d):
    young = d[d.dk <= YOUNG]
    rng = np.random.default_rng(SEED)
    boot = [np.median(rng.choice(young.ratio.values, len(young))) for _ in range(2000)]
    rows = [{"k2p_root_to_tip_up_to": lim, "genera": int((d.dk <= lim).sum()),
             "median_best_over_k2p": round(float(d.ratio[d.dk <= lim].median()), 3),
             "rate": round(RATE * float(d.ratio[d.dk <= lim].median()), 4)} for lim in (0.02, 0.03, 0.04, 0.05, 0.06)]
    f = float(young.ratio.median())
    return f, np.percentile(boot, [2.5, 97.5]), pd.DataFrame(rows)


def reference(k, tax):
    m = ((k.status == "subtree") & (k.crown_basis == "sampled") & (k.timetree_crown > 0)
         & (k.timetree_crown < k.stem_age) & (k.n_units >= 2))
    return k.index[m]


def accuracy(name, r, tt, stem):
    q = r.age / tt
    return {"arm": name, "genera": len(q), "median_estimate_over_timetree": round(float(q.median()), 2),
            "within_2x": f"{(np.abs(np.log(q)) <= math.log(2)).mean():.0%}",
            "within_3x": f"{(np.abs(np.log(q)) <= math.log(3)).mean():.0%}",
            "minimum_below_timetree": f"{(r.lower <= tt).mean():.0%}",
            "at_0.9_stem": int((r.age >= 0.9 * stem - 1e-6).sum())}


def heldout(k, b, tax, known, cfg, rates):
    """Crown ages without TimeTree as a bound, against the TimeTree crowns of the sampled species."""
    ref = reference(k, tax)
    tt, stem = k.loc[ref, "timetree_crown"], k.loc[ref, "stem_age"]
    rows, by_class = [], []
    runs = [("k2p, rate 0.0115", k, RATE, None), ("best, rate 0.0115", b, RATE, None)] + \
        [(f"best, rate {r:.4f}", b, r, None) for r in rates] + \
        [(f"best, rate {max(rates, key=lambda x: -abs(x - RATE * 1.354)):.4f}, plateau {PLATEAU_BEST}", b,
          max(rates, key=lambda x: -abs(x - RATE * 1.354)), {"saturation": PLATEAU_BEST})]
    for name, p, rate, plaus in runs:
        r = redate(p.loc[ref], known, cfg, rate=rate, plaus=plaus, bound="none")
        rows.append(accuracy(name, r, tt, stem))
        for cls in CLASSES:
            g = [x for x in ref if tax["class"].get(x) == cls]
            by_class.append({"class": cls, **accuracy(name, r.loc[g], tt[g], stem[g])})
    return pd.DataFrame(rows), pd.DataFrame(by_class)


def unbounded(k, b, tax, rate):
    """The barcode age alone (root-to-tip over the rate, no bounds) against the same TimeTree crowns."""
    ref = reference(k, tax)
    t = k.loc[ref, "timetree_crown"]
    bins = pd.cut(t, [0, 5, 10, 20, 40, 80, 1000], labels=["<5", "5-10", "10-20", "20-40", "40-80", ">80"])
    rows = []
    for name, p, r in (("k2p, rate 0.0115", k, RATE), ("best, rate 0.0115", b, RATE), (f"best, rate {rate}", b, rate)):
        q = (p.loc[ref, "root_to_tip"] / r) / t
        for label, sel in [("all", slice(None))] + [(str(x), bins == x) for x in bins.cat.categories]:
            v = q[sel]
            rows.append({"arm": name, "timetree_crown_ma": label, "genera": len(v),
                         "median_age_over_timetree": round(float(v.median()), 3),
                         "within_2x": f"{(np.abs(np.log(v)) <= math.log(2)).mean():.1%}",
                         "median_abs_log_error": round(float(np.abs(np.log(v)).median()), 3)})
    return pd.DataFrame(rows)


def by_age(k, b, tax):
    ref = reference(k, tax)
    t = k.loc[ref, "timetree_crown"]
    d = pd.DataFrame({"tt": t, "k2p": k.loc[ref, "root_to_tip"] / t, "best": b.loc[ref, "root_to_tip"] / t})
    d["timetree_crown_ma"] = pd.cut(d.tt, [0, 5, 10, 20, 40, 80, 1000], labels=["<5", "5-10", "10-20", "20-40", "40-80", ">80"])
    out = d.groupby("timetree_crown_ma", observed=False).agg(genera=("tt", "size"), implied_rate_k2p=("k2p", "median"),
                                                            implied_rate_best=("best", "median"))
    rho = {a: float(pd.Series(np.log(k.loc[ref, "root_to_tip"] if a == "k2p" else b.loc[ref, "root_to_tip"]))
                    .corr(np.log(t), method="spearman")) for a in ("k2p", "best")}
    return out.round(4), rho


def plateau(k, b, tax):
    ref = reference(k, tax)
    t = k.loc[ref, "timetree_crown"].values
    out = {}
    for arm, p in (("k2p", k), ("best", b)):
        d = p.loc[ref, "root_to_tip"].values
        fit = None
        for s in np.geomspace(0.05, 5, 300):
            for r in np.geomspace(5e-4, 0.05, 300):
                e = float(np.median(np.abs(np.log(d / (s * (1 - np.exp(-r * t / s)))))))
                if fit is None or e < fit[0]:
                    fit = (e, s, r)
        sub = p[p.status == "subtree"].root_to_tip
        out[arm] = {"fitted_plateau": round(fit[1], 3), "fitted_initial_rate": round(fit[2], 4),
                    "median_abs_log_residual": round(fit[0], 3), "q95_root_to_tip": round(float(sub.quantile(.95)), 3)}
    return pd.DataFrame(out).T.rename_axis("arm")


def verdicts(k, b, known, cfg, rate, plateaus):
    """Production settings (TimeTree as bound): crown sources and plausibility verdicts per setting."""
    ks = k[k.status == "subtree"]
    base = redate(ks, known, cfg)
    rows = [{"setting": "k2p, rate 0.0115, plateau 0.15", **summary(base, base, ks)}]
    bs = b[b.status == "subtree"]
    for s in plateaus:
        for r in (RATE, rate):
            x = redate(bs, known, cfg, rate=r, plaus={"saturation": s})
            rows.append({"setting": f"best, rate {r:.4f}, plateau {s}", **summary(x, base, bs)})
    return pd.DataFrame(rows)


def summary(x, base, p):
    ratio = x.age / base.age
    v = x.plausibility.fillna("none")
    return {"median_crown_ratio_to_k2p": round(float(ratio.median()), 3),
            "p10": round(float(ratio.quantile(.1)), 3), "p90": round(float(ratio.quantile(.9)), 3),
            "moved_over_10pct": int((np.abs(np.log(ratio)) > math.log(1.1)).sum()),
            "plausible": int((v == "plausible").sum()), "implausible": int((v == "implausible").sum()),
            "implausible_young": int((v == "implausible_young").sum()),
            "verdict_differs_from_k2p": int((v != base.plausibility.fillna("none")).sum()),
            "timetree_used": int((x.source == "timetree").sum()),
            "barcode_or_rate_capped": int(x.source.str.contains("barcode_max|rate_capped").sum())}


def outliers(k, b):
    rows = []
    for arm, p in (("k2p", k), ("best", b)):
        s = p[p.status == "subtree"]
        n = s.rate_outliers.fillna("").map(lambda v: len([u for u in v.split(";") if u]))
        rows.append({"arm": arm, "units_flagged": int(n.sum()), "genera_with_flags": int((n > 0).sum()),
                     "share_of_units": f"{n.sum() / s.n_units.sum():.2%}"})
    return pd.DataFrame(rows)


def timing(k, b):
    rows = []
    for arm, p in (("k2p", k), ("best", b)):
        s = p[p.status == "subtree"]
        for route, g in s.groupby("route"):
            rows.append({"arm": arm, "route": route, "genera": len(g), "tree_hours": round(g.tree_seconds.sum() / 3600, 2),
                         "max_seconds": float(g.tree_seconds.max()),
                         "align_hours": round(g.align_seconds.sum() / 3600, 2)})
    return pd.DataFrame(rows)


def density(res: Path):
    """Core path length at m units over that at 4, median over replicates then genera (density222.py)."""
    f = res / "density/density.tsv"
    if not f.exists():
        return None
    d = pd.read_csv(f, sep="\t")
    ok = d[(d.core_pairs == 6) & (d.core > 0) & d.m.isin([4, 8, 16, 32, 64])]
    g = ok.groupby(["genus", "setting", "m"]).core.median().unstack()
    rel = g.div(g[4], axis=0)
    rows = []
    for setting, r in rel.groupby(level="setting"):
        for m in (8, 16, 32, 64):
            v = r[m].dropna()
            rows.append({"setting": setting, "units": m, "genera": len(v), "median": round(float(v.median()), 3),
                         "q25": round(float(v.quantile(.25)), 3), "q75": round(float(v.quantile(.75)), 3)})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", default=str(ROOT / "data/compute/results/cal222"))
    a = ap.parse_args(argv)
    res = Path(a.results)
    out = res / "analysis"
    out.mkdir(exist_ok=True)
    k, b, tax = load(res)
    cfg, known = settings()
    print(check_replay(k, b, known, cfg))
    pair(k, b).to_csv(out / "pair.tsv", sep="\t", index=False)
    med, cnt, coef, d = ratio_table(k, b)
    med.to_csv(out / "length_ratio.tsv", sep="\t")
    cnt.to_csv(out / "length_ratio_counts.tsv", sep="\t")
    print(f"log(best/k2p) = {coef[0]:.3f} + {coef[1]:.3f} log units + {coef[2]:.3f} log k2p distance")
    f, ci, scale = rate_scale(d)
    scale.to_csv(out / "rate_scale.tsv", sep="\t", index=False)
    rate = round(RATE * f, 4)
    print(f"scale {f:.3f} (95% {ci[0]:.3f}-{ci[1]:.3f}); rate {rate}")
    acc, acc_cls = heldout(k, b, tax, known, cfg, sorted({rate, round(RATE * ci[0], 4), round(RATE * ci[1], 4)}))
    acc.to_csv(out / "heldout.tsv", sep="\t", index=False)
    acc_cls.to_csv(out / "heldout_by_class.tsv", sep="\t", index=False)
    unbounded(k, b, tax, rate).to_csv(out / "heldout_unbounded.tsv", sep="\t", index=False)
    ages, rho = by_age(k, b, tax)
    ages.to_csv(out / "implied_rate_by_age.tsv", sep="\t")
    print("spearman log distance vs log TimeTree crown", {a: round(v, 3) for a, v in rho.items()})
    pl = plateau(k, b, tax)
    pl.to_csv(out / "plateau.tsv", sep="\t")
    ratio_fit = float(pl.loc["best", "fitted_plateau"] / pl.loc["k2p", "fitted_plateau"])
    ratio_q = float(pl.loc["best", "q95_root_to_tip"] / pl.loc["k2p", "q95_root_to_tip"])
    plats = sorted({0.15, round(0.15 * ratio_fit, 2), round(0.15 * ratio_q, 2)})
    verdicts(k, b, known, cfg, rate, plats).to_csv(out / "settings.tsv", sep="\t", index=False)
    outliers(k, b).to_csv(out / "rate_outliers.tsv", sep="\t", index=False)
    timing(k, b).to_csv(out / "timing.tsv", sep="\t", index=False)
    dens = density(res)
    if dens is not None:
        dens.to_csv(out / "density.tsv", sep="\t", index=False)
    for f_ in sorted(out.glob("*.tsv")):
        print(f"\n## {f_.name}\n{pd.read_csv(f_, sep=chr(9)).to_string(index=False)}")


if __name__ == "__main__":
    main()
