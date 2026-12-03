"""The figure of the polytomy comparison (#135): results/figure.png from the tables of baseline.py.

Usage, from the repository root:  python data/iberia/baseline/figure.py data/iberia/baseline/results
"""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path(sys.argv[1])
COLOUR = {"timegraft": "#257de0", "B0": "#f47230", "B1": "#00b894", "B1h": "#f2a600", "B2": "#ee7fac"}
MARKER = {"timegraft": "o", "B0": "s", "B1": "^", "B1h": "v", "B2": "D"}
NAME = {"timegraft": "timegraft", "B0": "B0 genus tips", "B1": "B1 star at crown age",
        "B1h": "B1h star at half stem", "B2": "B2 random pure birth"}
TEXT, GRID = "#333333", "#e6e6e6"


def read(name):
    with open(OUT / name, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def style(ax, title):
    ax.set_title(title, loc="left", fontsize=10, color=TEXT)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#bbbbbb")
    ax.tick_params(colors=TEXT, labelsize=8)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), constrained_layout=True)

# a: share of Faith's PD inside genus crowns
ax = axes[0]
share = read("crown_share.tsv")
for tree in ("timegraft", "B1", "B1h", "B2"):
    rows = [r for r in share if r["tree"] == tree]
    x = [int(r["units_per_genus"]) for r in rows]
    y = [float(r["share_mean"]) for r in rows]
    ax.plot(x, y, color=COLOUR[tree], marker=MARKER[tree], markersize=7, linewidth=2,
            markeredgecolor="white", markeredgewidth=1.5, label=NAME[tree])
    ax.annotate(NAME[tree].split(" ")[0], (x[-1], y[-1]), xytext=(6, 0), textcoords="offset points",
                va="center", fontsize=8, color=TEXT)
ax.set_xscale("log")
ax.set_xticks([1, 2, 5, 20], ["1", "2", "5", "20"])
ax.set_xlim(0.8, 32)
ax.set_ylim(0, 1)
ax.set_xlabel("units per genus (100 genera per sample)", fontsize=9, color=TEXT)
ax.set_ylabel("share of Faith's PD inside genus crowns", fontsize=9, color=TEXT)
style(ax, "a. PD inside genus crowns")

# b, c: rank correlation with timegraft by design
corr = read("correlations.tsv")
designs = ["150 units at random", "100 genera, one unit each", "100 genera, two units each",
           "100 genera, five units each", "100 genera, twenty units each"]
short = ["150 random", "100 × 1", "100 × 2", "100 × 5", "100 × 20"]
for ax, metric, title in ((axes[1], "faith_pd", "b. Faith's PD: rank correlation with timegraft"),
                          (axes[2], "unifrac_unweighted", "c. Unweighted UniFrac: rank correlation")):
    for k, base in enumerate(("B0", "B1", "B1h", "B2")):
        xs, ys = [], []
        for i, d in enumerate(designs):
            r = next(r for r in corr if r["design"] == d and r["metric"] == metric and r["baseline"] == base)
            xs.append(i + (k - 1.5) * 0.12)
            ys.append(float(r["rho"]))
        ax.plot(xs, ys, linestyle="none", marker=MARKER[base], markersize=8, color=COLOUR[base],
                markeredgecolor="white", markeredgewidth=1.5, label=NAME[base])
    ax.set_xticks(range(len(designs)), short)
    ax.set_xlabel("sample design (genera × units per genus)", fontsize=9, color=TEXT)
    ax.set_ylim(0.6, 1.005)
    style(ax, title)
axes[1].set_ylabel("Spearman's ρ with timegraft", fontsize=9, color=TEXT)
handles, labels = axes[1].get_legend_handles_labels()
handles = [axes[0].get_lines()[0]] + handles
labels = [NAME["timegraft"]] + labels
fig.legend(handles, labels, loc="outside lower center", ncol=5, frameon=False, fontsize=9)
fig.savefig(OUT / "figure.png", dpi=150)
