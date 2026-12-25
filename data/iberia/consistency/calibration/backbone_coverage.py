"""Coverage of held-out TimeTree ages by the backbone draws of tree sets (#145).

Usage, from the repository root, with the reference archive unpacked:

    PYTHONPATH=src python data/iberia/consistency/calibration/backbone_coverage.py \
        <backbone directory> <out.tsv> [splits] [replicates] [workers] [full|defaults]

The backbone directory holds ``backbone.tre`` and ``node_ages.tsv`` of a run with ``ages.method: fit``.
For each of ``splits`` random halves of the TimeTree calibrations (the root always kept, as in
``agefit/holdout.py``), the other half is hidden: those nodes lose their calibration and are interpolated, as
any node TimeTree does not date. ``replicates`` backbones are then drawn with ``backbone_timetree`` and
``backbone_interpolation`` on, for every pair of settings on a grid: ``sigma_scale`` (the spread of each visible
calibration's draw, as a multiple of its fitted sigma) and ``interpolation_sigma``.

A hidden node's TimeTree age is itself an estimate, with the noise its own sigma (times ``sigma_scale``) says.
So its predictive distribution is the node's age across the replicates, each times exp(N(0, scale x sigma)),
and the probability integral transform (PIT) of TimeTree's age under it is the mean over replicates of
Phi(ln(TimeTree / replicate) / (scale x sigma)). If the spreads are right, the PITs are uniform: 95% of them
lie between 0.025 and 0.975 and 50% between 0.25 and 0.75. One line per split, setting and hidden node.
"""

import csv
import itertools
import math
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from timegraft import agefit
from timegraft import replicates as rp
from timegraft.backbone import names_in_table, read_backbone
from timegraft.backbone_build import interpolate

GRID = {"full": ((0.5, 0.75, 1.0, 1.5, 2.0), (0.2, 0.3, 0.39, 0.5, 0.65)), "defaults": ((1.0,), (0.39,)),
        "interpolation": ((1.0,), (0.3, 0.39, 0.5, 0.65, 0.8)),
        "sigmas": ((1.0,), (0.5,)), "final": ((1.0,), (0.39, 0.5))}
# with the "sigmas" grid: pairs of interval_sigma_factor and higher_taxa_sigma_factor, from the environment
FACTORS = [tuple(float(x) for x in pair.split(",")) for pair in
           __import__("os").environ.get("FACTORS", "1,2").split()]
COLUMNS = ("split", "sigma_scale", "interpolation_sigma", "interval_sigma_factor", "higher_taxa_sigma_factor", "node", "timetree_age", "sigma", "sigma_kind",
           "higher_taxa", "n_estimates", "n_studies", "ci_low", "ci_high", "estimate_min", "estimate_max",
           "depth", "point_age", "median_age", "log_sd", "pit")

folder = Path(sys.argv[1])
TREE = read_backbone(folder / "backbone.tre")
ROWS = {r["node"]: r for r in csv.DictReader(open(folder / "node_ages.tsv"), delimiter="\t")}
NAMES = names_in_table(TREE, ROWS)
DEPTH = {}
for _node in TREE.preorder_node_iter():
    DEPTH[_node] = 0 if _node.parent_node is None else DEPTH[_node.parent_node] + 1
DEPTH_BY_NAME = {NAMES[n]: d for n, d in DEPTH.items()}
ROOT = NAMES[TREE.seed_node]
CALIBRATED = [k for k, r in ROWS.items() if r.get("calibration_age") and r.get("calibration_sigma")]
RICHNESS = {n: int(ROWS[k]["clade_genera"]) for n, k in NAMES.items()
            if not n.is_leaf() and ROWS.get(k, {}).get("clade_genera")}


def kind(row):
    """Where the fit's sigma came from: TimeTree's interval, the spread of its estimates, or a single estimate."""
    if row.get("timetree_ci_low") and row.get("timetree_ci_high"):
        return "interval"
    return "spread" if int(row.get("timetree_n_estimates") or 0) >= 2 else "single"


def visible_fit(hidden):
    """The point ages of the hidden nodes from the visible calibrations alone: refitted, then interpolated
    (no draws, each calibration at the age the point fit used). For the ``point_age`` column only."""
    parent, nearest, calibrations = {}, {}, {}
    for node in TREE.preorder_node_iter():
        if node.is_leaf():
            continue
        up = node.parent_node
        anc = None if up is None else (up if up in calibrations else nearest.get(up))
        nearest[node] = anc
        row = ROWS[NAMES[node]]
        if NAMES[node] in CALIBRATED and NAMES[node] not in hidden:
            calibrations[node] = agefit.Calibration(float(row["calibration_age"]), float(row["calibration_sigma"]))
            parent[node] = anc
        elif up is None:  # a root age set in the configuration (no TimeTree age): fixed, as the draws hold it (#83)
            calibrations[node] = agefit.Calibration(float(row["age"]), 1.0, "configured", fixed=True)
            parent[node] = anc
    age = dict(agefit.fit_ages(parent, DEPTH, calibrations).age)
    age.update({leaf: 0.0 for leaf in TREE.leaf_node_iter()})
    age.update(interpolate(TREE, age, method="pure_birth", richness=RICHNESS))
    return {NAMES[n]: a for n, a in age.items()}


def phi(z):
    return 0.5 * math.erfc(-z / math.sqrt(2.0))


def run(job):
    split, hidden, scale, sigma_i, n, (interval_f, higher_f) = job
    nodes = {}
    for key, row in ROWS.items():
        if key in hidden:
            row = {**row, "calibration_age": "", "calibration_sigma": "", "age_source": "interpolated"}
        nodes[key] = row
    settings = rp.Settings.from_config({"n": n, "seed": 1000 + split, "sigma_scale": scale,
                                        "interpolation_sigma": sigma_i, "interval_sigma_factor": interval_f,
                                        "higher_taxa_sigma_factor": higher_f,
                                        "sources": {"backbone_timetree": True, "backbone_interpolation": True}})
    point_age = visible_fit(hidden)
    ages = {k: [] for k in hidden}
    for r in settings.replicates():
        tree, _ = rp.replicate_backbone(settings, r, TREE, nodes, {})
        names = names_in_table(tree, ROWS)
        for x, a in rp._ages(tree).items():
            if names[x] in ages:
                ages[names[x]].append(a)
    out = []
    for k in sorted(hidden):
        row = ROWS[k]
        obs, sigma = float(row["calibration_age"]), float(row["calibration_sigma"])
        noise = rp.draw_sigma(settings, row, sigma)  # the reference run's fit uses the default factor 2
        values = ages[k]
        pit = sum(phi(math.log(obs / v) / noise) for v in values) / len(values)
        logs = [math.log(v) for v in values]
        mean = sum(logs) / len(logs)
        log_sd = math.sqrt(sum((x - mean) ** 2 for x in logs) / max(len(logs) - 1, 1))
        values = sorted(values)
        out.append({"split": split, "sigma_scale": scale, "interpolation_sigma": sigma_i,
                    "interval_sigma_factor": interval_f, "higher_taxa_sigma_factor": higher_f, "node": k,
                    "timetree_age": f"{obs:.4f}", "sigma": f"{sigma:.4f}", "sigma_kind": kind(row),
                    "higher_taxa": int("higher" in row["source"]), "n_estimates": row["timetree_n_estimates"],
                    "n_studies": row["timetree_n_studies"], "ci_low": row["timetree_ci_low"],
                    "ci_high": row["timetree_ci_high"], "estimate_min": row["timetree_estimate_min"],
                    "estimate_max": row["timetree_estimate_max"],
                    "depth": DEPTH_BY_NAME[k], "point_age": f"{point_age[k]:.4f}",
                    "median_age": f"{values[len(values) // 2]:.4f}", "log_sd": f"{log_sd:.5f}",
                    "pit": f"{pit:.5f}"})
    return out


if __name__ == "__main__":
    out_path = Path(sys.argv[2])
    splits = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    n = int(sys.argv[4]) if len(sys.argv) > 4 else 30
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    scales, interpolation = GRID[sys.argv[6] if len(sys.argv) > 6 else "full"]
    rng = random.Random(52)
    jobs = []
    if len([k for k in CALIBRATED if k != ROOT]) < 2:
        # nothing to hold out: a backbone with fewer than two TimeTree calibrations below the root (a small
        # calibration group of #83) has no held-out ages, so the coverage is not defined for it
        with open(out_path, "w", newline="") as handle:
            csv.DictWriter(handle, COLUMNS, delimiter="\t").writeheader()
        print(f"{len(CALIBRATED)} calibrated nodes (root included): too few to hold any out; header only",
              file=sys.stderr)
        sys.exit(0)
    for split in range(splits):
        candidates = [k for k in CALIBRATED if k != ROOT]
        hidden = frozenset(rng.sample(candidates, len(candidates) // 2))
        for scale, sigma_i, factors in itertools.product(scales, interpolation, FACTORS):
            jobs.append((split, hidden, scale, sigma_i, n, factors))
    with open(out_path, "w", newline="") as handle, ProcessPoolExecutor(workers) as pool:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t")
        writer.writeheader()
        for i, rows in enumerate(pool.map(run, jobs, chunksize=1), start=1):
            writer.writerows(rows)
            handle.flush()
            if i % 25 == 0:
                print(f"{i} of {len(jobs)} jobs", file=sys.stderr, flush=True)
