"""Node density within genera (#220/#222 review, empirical gate 3): do branch lengths between the same tips grow
when more units of the genus are in the tree?

    python data/compute/density222.py --genera results/compute222k/genera \
        --provenance data/compute/results/cal222/best/provenance.tsv --out data/compute/results/cal222/density \
        --cores 96

For each chosen genus and replicate, the ingroup units are put in a random order (seeded by genus and
replicate) and the first m of them are kept, for m = 4, 8, 16, 32, 64 and all (nested: every smaller sample is
part of every larger one, so the first four units, the core, are in every tree). The outgroup units stay as they
are. Each sample is built with timegraft.build.genus_tree, exactly as the pipeline builds a genus (alignment,
screening, route, IQ-TREE), with ml.bootstrap 0 (point trees), under three settings:

- k2p: ml.lengths k2p (ML topology, lengths by least squares to K2P distances; the default);
- best: ml.lengths best (ModelFinder per sample, the model's own lengths; the calibration arm);
- best_fixed: ml.lengths best with the model the whole genus got in the calibration run, so that a change of
  the chosen model with the sample size is not counted as node density.

Two measures per tree, both free of rooting:
- core: the mean path length between the pairs of core units, the same pairs at every m; a growth with m is the
  node-density effect proper (the same divergence measured on more nodes);
- half_pairwise: half the mean path length over all pairs of ingroup units, the analogue of root-to-tip; it
  also changes because a larger sample spans more of the genus (true crown sampling).

Writes density.tsv (one row per genus, replicate, m and setting) and slopes.tsv (per genus and setting, the
slope of log core length on log m, and the ratio of core length at the largest m to that at m = 4).
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import logging
import math
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from timegraft.build import TooFewRetained, genus_tree  # noqa: E402
from timegraft.seqio import read_tsv  # noqa: E402

SIZES = (4, 8, 16, 32, 64)
SETTINGS = ("k2p", "best", "best_fixed")
CONFIGS = ("config/config.yaml", "config/iberia.yaml", "data/compute/node.yaml", "data/compute/rerun222k2p.yaml")


def merge(a: dict, b: dict) -> dict:
    out = dict(a)
    for key, value in (b or {}).items():
        out[key] = merge(out[key], value) if isinstance(value, dict) and isinstance(out.get(key), dict) else value
    return out


def marker_config() -> dict:
    cfg: dict = {}
    for f in CONFIGS:
        cfg = merge(cfg, yaml.safe_load(open(ROOT / f)) or {})
    return cfg["markers"][cfg.get("marker", "coi")]


def read_genera(path: Path) -> dict:
    groups = defaultdict(lambda: {"in": [], "out": [], "codes": {}})
    for shard in sorted(path.glob("shard_*.tsv")):
        for row in read_tsv(shard):
            g = groups[row["genus"]]
            g[row["role"]].append((row["unit_id"], row["sequence"]))
            if row.get("genetic_code"):
                g["codes"][row["unit_id"]] = int(row["genetic_code"])
    return groups


def choose(prov: pd.DataFrame, tax: pd.DataFrame, n_genera: int, min_units: int) -> list[str]:
    """Genera with at least ``min_units`` units, spread over classes: in turn the largest left of each class."""
    p = prov[(prov.status == "subtree") & (prov.n_units >= min_units)].copy()
    p["class"] = tax["class"].reindex(p.index).fillna("unknown")
    queues = {c: list(g.sort_values("n_units", ascending=False).index) for c, g in p.groupby("class")}
    order = sorted(queues, key=lambda c: -len(queues[c]))
    out = []
    while len(out) < n_genera and any(queues.values()):
        for c in order:
            if queues[c] and len(out) < n_genera:
                out.append(queues[c].pop(0))
    return out


def seed(genus: str, rep: int) -> int:
    return int.from_bytes(hashlib.sha256(f"{genus}:{rep}".encode()).digest()[:8], "little")


def path_lengths(tree, names: list[str]) -> dict[tuple[str, str], float]:
    pdm = tree.phylogenetic_distance_matrix()
    taxa = {t.label: t for t in tree.taxon_namespace}
    out = {}
    for a, b in itertools.combinations([n for n in names if n in taxa], 2):
        out[(a, b)] = pdm.patristic_distance(taxa[a], taxa[b])
    return out


def one(genus, rep, m, setting, ingroup, outgroup, codes, marker_cfg, fixed_model):
    cfg = dict(marker_cfg)
    ml = {**(cfg.get("ml") or {}), "bootstrap": 0, "bootstrap_trees": 0, "threads": 1,
          "lengths": "k2p" if setting == "k2p" else "best"}
    if setting == "best_fixed":
        ml["model"] = fixed_model
    cfg["ml"] = ml
    core = [u for u, _ in ingroup[:4]]
    names = [u for u, _ in ingroup]
    began = time.perf_counter()
    try:
        _, _, tree, built = genus_tree(genus, ingroup + outgroup, cfg, ingroup=set(names), codes=codes)
    except (TooFewRetained, RuntimeError, ValueError) as err:
        return {"genus": genus, "rep": rep, "m": m, "setting": setting, "error": str(err).splitlines()[0][:200]}
    pairs = path_lengths(tree, names)
    core_pairs = [v for (a, b), v in pairs.items() if a in core and b in core]
    return {"genus": genus, "rep": rep, "m": m, "setting": setting, "tips": len({x for p in pairs for x in p}),
            "core_pairs": len(core_pairs), "core": float(np.mean(core_pairs)) if core_pairs else math.nan,
            "half_pairwise": float(np.mean(list(pairs.values()))) / 2 if pairs else math.nan,
            "route": built.get("route", ""), "model": built.get("model", ""),
            "length_scale": built.get("length_scale", ""), "seconds": round(time.perf_counter() - began, 2),
            "error": ""}


def slopes(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    ok = d[(d.error.fillna("") == "") & (d.core_pairs == 6) & (d.core > 0)]
    for (genus, setting), g in ok.groupby(["genus", "setting"]):
        if g.m.nunique() < 2:
            continue
        slope = float(np.polyfit(np.log(g.m), np.log(g.core), 1)[0])
        med = g.groupby("m").core.median()
        rows.append({"genus": genus, "setting": setting, "class": g["class"].iloc[0], "n_units": int(g.n_units.iloc[0]),
                     "sizes": g.m.nunique(), "slope_log_core_on_log_m": round(slope, 4),
                     "core_largest_over_core_4": round(float(med.iloc[-1] / med.iloc[0]), 3),
                     "largest_m": int(med.index[-1])})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--genera", required=True, help="the genera/ directory of a calibration arm (shard_*.tsv)")
    ap.add_argument("--provenance", required=True, help="provenance.tsv of the best arm (models, unit counts)")
    ap.add_argument("--taxonomy", default=None, help="genus taxonomy (default: taxonomy.tsv in --genera)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-genera", type=int, default=40)
    ap.add_argument("--min-units", type=int, default=16)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--max-all", type=int, default=150, help="also build all units where a genus has at most this many")
    ap.add_argument("--cores", type=int, default=4)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.WARNING)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    marker_cfg = marker_config()
    prov = pd.read_csv(a.provenance, sep="\t", low_memory=False).set_index("genus")
    tax = pd.read_csv(a.taxonomy or Path(a.genera) / "taxonomy.tsv", sep="\t").set_index("genus")
    groups = read_genera(Path(a.genera))
    genera = [g for g in choose(prov, tax, a.n_genera, a.min_units) if g in groups]
    jobs = []
    for genus in genera:
        group = groups[genus]
        model = str(prov.loc[genus, "length_scale"]).removeprefix("best ").split(" ")[0]
        for rep in range(a.reps):
            order = list(group["in"])
            np.random.default_rng(seed(genus, rep)).shuffle(order)
            sizes = [m for m in SIZES if m < len(order)]
            if len(order) <= a.max_all:
                sizes.append(len(order))
            for m, setting in itertools.product(sizes, SETTINGS):
                jobs.append((genus, rep, m, setting, order[:m], group["out"], group["codes"], marker_cfg, model))
    print(f"{len(genera)} genera, {len(jobs)} trees on {a.cores} cores", flush=True)
    rows = []
    with ProcessPoolExecutor(a.cores) as pool:
        futures = [pool.submit(one, *job) for job in jobs]
        for i, f in enumerate(as_completed(futures), 1):
            rows.append(f.result())
            if i % 100 == 0 or i == len(futures):
                print(f"{i} of {len(futures)} trees", flush=True)
    d = pd.DataFrame(rows)
    d["class"] = tax["class"].reindex(d.genus).values
    d["n_units"] = prov.n_units.reindex(d.genus).values
    d = d.sort_values(["genus", "rep", "m", "setting"])
    d.to_csv(out / "density.tsv", sep="\t", index=False)
    s = slopes(d)
    s.to_csv(out / "slopes.tsv", sep="\t", index=False)
    if len(s):
        print(s.groupby("setting")[["slope_log_core_on_log_m", "core_largest_over_core_4"]].median())
    print(f"errors: {int((d.error.fillna('') != '').sum())} of {len(d)}")


if __name__ == "__main__":
    main()
