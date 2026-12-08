"""Which shape fits where TimeTree's genus crowns fall between the barcode age and the stem cap? (#145)

Usage, from the repository root, with the reference archive unpacked:

    PYTHONPATH=src python data/iberia/consistency/calibration/crown_shape.py <provenance.tsv>

Tree sets draw a midpoint crown between the barcode age L (a minimum) and the bound C it is taken against (0.9
of the stem, here), with its log midpoint as median (#144). The genera whose crown is TimeTree's show where a
better-informed age falls in that range: at position p = ln(T / L) / ln(C / L). They are selected, though: a
TimeTree crown is only used when it lies below C, no more than ``ratio_allowed`` times L (the plausibility test
of #54) and no more than 3 times younger than L. So each genus is fitted within its own window: the likelihood
of its p is the density at p over the probability of the window, for p within [0, 1]. Genera with p < 0 (TimeTree
younger than the barcode age) cannot come from any of the shapes, which give the barcode age as a hard minimum;
they are counted, not fitted.

Shapes compared: log-uniform (the default), the offset exponential with its median at the log midpoint (the
``exponential`` option), and a beta distribution on p, which nests the log-uniform (a = b = 1) and can be
skewed or peaked, by maximum likelihood with its median then compared with the log midpoint.
"""

import csv
import math
import sys

from scipy import optimize, stats

from timegraft.replicates import exponential_mean

rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")
        if r["status"] == "subtree" and r["crown_source"] == "timetree"]
data, below = [], 0
for r in rows:
    # the barcode age, not crown_lower: that is TimeTree's crown where it is the younger of the two
    tt, low, cap = float(r["timetree_crown"]), float(r["barcode_age"]), 0.9 * float(r["stem_age"])
    if not cap > low:
        continue
    span = math.log(cap / low)
    p = math.log(tt / low) / span
    hi = 1.0
    if r["ratio_allowed"]:
        hi = min(hi, math.log(float(r["ratio_allowed"])) / span)
    if p < 0:
        below += 1
        continue
    data.append((p, hi, low, cap))
print(f"{len(rows)} genera with a TimeTree crown; {below} younger than their barcode age (p < 0); "
      f"{len(data)} fitted; window cut below 1 for {sum(hi < 1 for _, hi, _, _ in data)}")


def nll_loguniform():
    return sum(math.log(hi) for p, hi, _, _ in data)  # density 1 / hi on [0, hi]


def nll_exponential():
    total = 0.0
    for p, hi, low, cap in data:
        m = exponential_mean(low, cap)
        span = math.log(cap / low)
        x = low * math.exp(p * span)
        x_hi = low * math.exp(hi * span)
        density = math.exp(-(x - low) / m) / m * x * span  # in p, up to the cut at C, which cancels
        window = -math.expm1(-(x_hi - low) / m)
        total -= math.log(density / window)
    return total


def nll_beta(params):
    a, b = math.exp(params[0]), math.exp(params[1])
    total = 0.0
    for p, hi, _, _ in data:
        q = min(max(p, 1e-9), 1 - 1e-9)
        total -= stats.beta.logpdf(q, a, b) - math.log(max(stats.beta.cdf(hi, a, b), 1e-300))
    return total


fit = optimize.minimize(nll_beta, [0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6})
a, b = math.exp(fit.x[0]), math.exp(fit.x[1])
models = {"log_uniform": (nll_loguniform(), 0), "exponential": (nll_exponential(), 0), "beta": (fit.fun, 2)}
best = min(2 * k + 2 * nll for nll, k in models.values())
print("model\t-log L\tparameters\tAIC difference")
for name, (nll, k) in models.items():
    print(f"{name}\t{nll:.2f}\t{k}\t{2 * k + 2 * nll - best:.2f}")
print(f"beta: a = {a:.3f}, b = {b:.3f}; median position {stats.beta.median(a, b):.3f} (log midpoint 0.5); "
      f"central 95% of p from {stats.beta.ppf(0.025, a, b):.3f} to {stats.beta.ppf(0.975, a, b):.3f}")

# a beta with the log midpoint as median: symmetric, a = b, one parameter
sym = optimize.minimize_scalar(lambda t: nll_beta([t, t]), bounds=(-3, 3), method="bounded")
k = math.exp(sym.x)
print(f"symmetric beta (median at the log midpoint): a = b = {k:.3f}, -log L {sym.fun:.2f}, "
      f"AIC difference {2 + 2 * sym.fun - best:.2f}; central 95% of p from {stats.beta.ppf(0.025, k, k):.3f} "
      f"to {stats.beta.ppf(0.975, k, k):.3f}")
