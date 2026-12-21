# Best-fit branch lengths against K2P: the calibration pair (December 2026)

[#220](https://github.com/naturalis/timegraft/issues/220) asked whether genus trees should carry branch lengths under the best-fit model (`ml.lengths: best`: IQ-TREE ModelFinder) instead of least squares on K2P distances (`k2p`, the default), and if so, what the crown-age settings must become on that scale. The Iberian reference data were run twice on srv-0002, once for each setting, and everything else was the same. Results are in [`data/compute/results/cal222`](../../../data/compute/results/cal222/). The analysis is [`data/compute/cal222_analysis.py`](../../../data/compute/cal222_analysis.py) (its tables are in `analysis/`). The within-genus experiment is [`data/compute/density222.py`](../../../data/compute/density222.py) (in `density/`).

**In short:** Gate 1 keeps `k2p` as the default and keeps `best` as an experimental sensitivity variant (`config/best_lengths.yaml`; provisional Iberian rate 0.0156, plateau 0.50). This is a pragmatic release decision for a pipeline whose dating heuristic was built on K2P. It is **not** a finding that K2P lengths are more accurate. What the pair shows:

- **Divergence:** best-fit lengths are not K2P lengths on another scale. They stretch with divergence (about the square root of the K2P distance), so no single rate maps one onto the other. That is what better correction for multiple hits and rate variation among sites would do.
- **Barcode ages alone:** best-fit ages are less compressed at old ages. Median absolute log error against held-out TimeTree crowns is 0.82 against 1.13 under K2P, but best-fit is worse for the two youngest age bins.
- **Bounded crown ages:** within the existing dating heuristic, which was tuned on K2P, crown ages agree with TimeTree about equally (70% within a factor of 2, against 72%). The barcode age is above TimeTree more often (19% of genera against 7%), which matters where it is used as a lower bound.
- **Node density:** within genera, the path between the same four units grows by 10 to 20% as more units are added under best, also with the model held fixed. Under K2P it stays within 1%. This shows that best-fit lengths are sensitive to sampling, not which way they are biased: denser sampling can recover substitutions hidden on long branches.

Settling whether best-fit lengths are the better scale needs known-truth simulations and a dating model calibrated for that scale. That is deferred to [#223](https://github.com/naturalis/timegraft/issues/223) and does not block the K2P-default stack. The values 0.0156 and 0.50 are provisional, from Iberian data and point trees only. They are not validated settings, and `best` is not production-ready.

## The pair

The pair was run by `data/compute/run222.sh` at commit `92a7208`, on 96 cores, with IQ-TREE 3.1.4. The manifest has these properties:

- Both arms finished.
- The 114 upstream files (records, units, backbone, genus shards) have identical hashes before and after.
- `upstream_unchanged yes`.

The arms share:

- 98,668 records, 23,611 units and 1,186 genera, of which 1,036 have subtrees;
- in every genus, the units, stem ages, TimeTree crowns, crown basis, rooting, outgroup and alignment columns.

Rate outliers were flagged, not set aside, so the units match.

In the best arm every subtree genus is on a best-fit scale: 0 failed fits, 0 k-mer routes, 0 K2P exceptions. The 1,002 ML genera carry the lengths of the ML search. The 34 BioNJ genera (more than 100 sequences, outgroup included) have their lengths refitted under a model chosen on 100 of their sequences. Every crown age of both arms is reproduced exactly by `dating.crown_age` from the genus's provenance row. That is how other settings are tried below without rebuilding the trees.

## Best-fit lengths stretch with divergence

Median ratio of the mean root-to-tip distance under best to that under K2P, by K2P distance and number of units (`analysis/length_ratio.tsv`; counts in `length_ratio_counts.tsv`):

| K2P root-to-tip | 2-3 units | 4-5 | 6-10 | 11-30 | 31-100 | >100 |
| --- | --- | --- | --- | --- | --- | --- |
| up to 0.02 | 1.13 | 1.34 | 1.51 | | | |
| 0.02-0.05 | 1.30 | 1.49 | 1.45 | 1.67 | 2.40 | |
| 0.05-0.08 | 1.61 | 1.61 | 1.69 | 2.01 | 2.09 | 3.15 |
| 0.08-0.12 | 1.97 | 2.30 | 2.31 | 2.65 | 2.92 | 2.88 |
| 0.12-0.2 | 3.17 | 2.56 | 2.80 | 3.30 | 3.33 | 3.06 |

Over all genera, log(best/K2P) = 1.96 + 0.49 log(K2P distance) + 0.05 log(units). The ratio is mostly a function of divergence. That is what the gamma and invariant-site models are for: they correct saturation. It also means one rate cannot put both arms on a common footing.

## The crown rate on the best-fit scale

The default rate of 0.0115 per lineage per Myr is a published-range rate for young splits. It is applied as a **lower bound** ([dating results](2026-11-dating.md), sections 4 and 5), not as a fit to TimeTree. Its counterpart on the best-fit scale follows from the paired lengths alone: 0.0115 times the median best/K2P ratio over the genera where distance still tracks time (K2P root-to-tip up to 0.05; 156 genera):

| K2P root-to-tip up to | Genera | Median best/K2P | Rate |
| --- | --- | --- | --- |
| 0.02 | 38 | 1.17 | 0.0135 |
| 0.03 | 78 | 1.24 | 0.0143 |
| 0.04 | 119 | 1.30 | 0.0150 |
| **0.05** | **156** | **1.35 (95% bootstrap 1.29-1.41)** | **0.0156** |
| 0.06 | 207 | 1.39 | 0.0160 |

TimeTree was not used here. 0.0156 is still within the published COI rates from young splits (0.007 to 0.026).

## Held out: TimeTree crowns of the sampled species

The reference set is the genera with a TimeTree crown for the sampled species below the stem age and at least two units (269 genera). These crowns are used neither in the fit above nor as a bound here: crown ages are recomputed with `timetree_bound: none`, so each is the midpoint of the barcode minimum and 0.9 of the stem age, as in test 6 of the dating results (`analysis/heldout.tsv`).

| Arm and rate | Median estimate / TimeTree | Within 2× | Within 3× | Barcode minimum below TimeTree | At 0.9 of the stem |
| --- | --- | --- | --- | --- | --- |
| K2P, 0.0115 | 0.93 | 72% | 87% | 93% | 1 |
| best, 0.0115 | 1.25 | 65% | 86% | 71% | 14 |
| best, 0.0149 (lower CI) | 1.10 | 69% | 87% | 80% | 8 |
| **best, 0.0156** | **1.07** | **70%** | **87%** | **81%** | **7** |
| best, 0.0162 (upper CI) | 1.05 | 70% | 87% | 83% | 7 |
| best, 0.0156, plateau 0.50 | 1.07 | 70% | 87% | 81% | 7 |

By class (`heldout_by_class.tsv`), at 0.0156 against K2P:

| Class | Genera | Median, K2P | Median, best | Within 2×, K2P | Within 2×, best | Minimum below TimeTree, K2P | Minimum below TimeTree, best |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Teleostei | 128 | 0.99 | 1.13 | 85% | 80% | 93% | 82% |
| Gastropoda | 39 | 1.13 | 1.44 | 69% | 64% | 90% | 62% |
| Malacostraca | 33 | 0.79 | 1.04 | 67% | 64% | 94% | 88% |

With plateau 0.50 instead of 0.15 in the best arm the held-out figures are the same (last row of `heldout.tsv`): with TimeTree not a bound, the plateau acts only through the barcode cap, which binds in few genera.

These figures evaluate the bounded dating heuristic (barcode minimum, stem bound, midpoint), which was designed and tuned on K2P, against TimeTree. They are not a test of branch-length accuracy, and TimeTree crowns are not ground truth.

On the distances themselves, the rank correlation of log distance with log TimeTree crown is 0.42 against 0.44 under K2P. The fit of a saturation curve to TimeTree has twice the residual (median absolute log residual 0.45 against 0.21). The barcode age loses its role as a minimum where the stretch is largest, in gastropods most. For the minimum to hold as often as under K2P (93%), the rate would have to be 0.026, the top of the published range. Each additional class would need its own figure; Insecta are not in the Iberian data (their 0.133 plateau is from #83's groups).

## Barcode ages without bounds

The barcode age alone (root-to-tip over the rate, no stem or TimeTree bound) against the same 269 crowns (`analysis/heldout_unbounded.tsv`):

| TimeTree crown (Ma) | Genera | K2P 0.0115: median age / TimeTree | Error | best 0.0156: median age / TimeTree | Error |
| --- | --- | --- | --- | --- | --- |
| all | 269 | 0.33 (23% within 2×) | 1.13 | 0.47 (42% within 2×) | 0.82 |
| below 5 | 25 | 1.27 | 0.64 | 1.31 | 0.98 |
| 5-10 | 26 | 0.76 | 0.33 | 0.78 | 0.61 |
| 10-20 | 87 | 0.42 | 0.86 | 0.56 | 0.59 |
| 20-40 | 77 | 0.27 | 1.30 | 0.45 | 0.82 |
| 40-80 | 33 | 0.16 | 1.86 | 0.33 | 1.11 |
| above 80 | 21 | 0.06 | 2.87 | 0.09 | 2.46 |

Error is the median absolute log error. Best-fit ages are less compressed from 10 Ma on and worse in the two youngest bins. Both are far too young for old genera, which is why the pipeline uses the barcode age as a bound and not as an estimate. These results support looking further at the best-fit scale with a dating model of its own ([#223](https://github.com/naturalis/timegraft/issues/223)).

## Plateau, plausibility and outliers

`saturation` (0.15 on K2P) is the root-to-tip distance where the oldest genera level off: it is the 95th percentile of K2P root-to-tip (0.149). On the best-fit scale the same percentile is 0.63, and a saturation curve fitted to TimeTree gives 0.35 against 0.11 under K2P (3.3×, so 0.15 becomes 0.50). Production settings (TimeTree as a bound), compared with the K2P arm (`analysis/settings.tsv`):

| Best arm, rate and plateau | Median crown / K2P (10th-90th percentile) | Moved > 10% | Implausible | Too young | Verdict differs from K2P | TimeTree used |
| --- | --- | --- | --- | --- | --- | --- |
| K2P arm, 0.0115, 0.15 | 1 | 0 | 21 | 6 | 0 | 258 |
| 0.0115, 0.15 (the run) | 1.41 (1.00-2.00) | 747 | 5 | 16 | 26 | 259 |
| 0.0156, 0.15 | 1.21 (1.00-1.72) | 642 | 8 | 8 | 15 | 264 |
| **0.0156, 0.50** | **1.21 (1.00-1.70)** | **647** | **17** | **8** | **12** | **257** |
| 0.0156, 0.64 | 1.21 (1.00-1.70) | 647 | 19 | 8 | 10 | 255 |

- **Plateau:** this setting barely moves crown ages. 0.50 (scaled by the fitted plateaus) gives near the K2P verdicts.
- **Crown ages after recalibration:** they stay 21% older than K2P's, and 647 genera move by more than 10%. The stretch grows with divergence, and in most genera the crown is the midpoint against the stem.
- **Rate factor and young factor:** these are ratios of ages and stay at 10 and 3. With the rate rescaled, the verdicts they produce are within 10 to 15 genera of K2P's.
- **Rate outliers (robust z 3.5):** 465 units are flagged under best against 437 under K2P (2.0% against 1.9% of units; `rate_outliers.tsv`). The threshold carries over.
- **Replicate genus_rate range:** the log-uniform factor in [1/1.9, 1.9] is relative to the rate, so it carries over too. Its absolute range becomes 0.0082 to 0.0296.

## Node density within genera

Across genera, the best/K2P ratio grows only weakly with the number of units once divergence is accounted for (0.05 on log units), but that comparison mixes genera. The direct test (`density222.py`, 40 genera from 21 classes, 18 to 1,031 units, 1,809 trees, 0 errors) works as follows:

- **Samples:** within each genus, nested random samples of 4, 8, 16, 32 and 64 units (and all units, up to 150), three replicates, the same outgroup. Each sample is built exactly as the pipeline builds a genus.
- **Measure:** the mean path length between the six pairs of the first four units, which are in every sample. It needs no rooting, and a change in it is node density, not crown sampling.
- **Settings:** k2p; best; and best with the model the whole genus got in the calibration run (`best_fixed`), so that a change of model with sample size is not counted.

Core path length relative to the four-unit tree, median over genera (25th-75th percentile; `analysis/density.tsv`):

| Units | Genera | k2p | best | best, fixed model |
| --- | --- | --- | --- | --- |
| 8 | 40 | 1.00 (0.98-1.02) | 1.10 (0.98-1.22) | 1.09 (1.05-1.19) |
| 16 | 40 | 1.00 (0.98-1.01) | 1.20 (1.09-1.35) | 1.16 (1.06-1.36) |
| 32 | 32 | 1.00 (0.98-1.01) | 1.20 (0.98-1.34) | 1.14 (1.05-1.36) |
| 64 | 18 | 0.99 (0.98-1.01) | 1.10 (0.85-1.37) | 1.12 (0.70-1.26) |

The slope of log core length on log units is positive in 78% of genera under best, 65% with the model fixed and 28% under K2P. The median slopes are 0.065, 0.045 and -0.004. With more units, ModelFinder picks richer models (+G4 at 4 units, mostly +R4 or +R5 at 64), which accounts for part of the effect but not for most of it. The genus-to-genus spread is wide under best (a quarter of genera lose length at 64 units). So best-fit path lengths depend on how densely the genus is sampled. This shows sensitivity, not the direction of bias. Under likelihood, sparse sampling tends to underestimate substitutions on long paths, and more taxa recover them (the node-density effect; Venditti et al. 2006, https://doi.org/10.1080/10635150600865567; Hugall and Lee 2007, https://doi.org/10.1111/j.1558-5646.2007.00188.x). A growth with density may therefore be a move towards the true length, not away from it. K2P least squares is stable here partly because of how it is built: a path is fitted to the pairwise distances of its own tips, whatever else is in the tree, so it shares their saturation. Which is closer to the truth needs simulations with known lengths ([#223](https://github.com/naturalis/timegraft/issues/223)).

## Cost

Tree time summed over genera is 4.99 h for K2P and 5.73 h for best (`analysis/timing.tsv`). The ML genera cost the same in both, because the search is the cost. The difference is the refit of the 34 BioNJ genera: 0.80 h in total, 242 s at most, for *Gammarus* (883 units). On 96 cores the downstream part of the best arm took 12 minutes of wall time. Cost is not a reason either way.

## Not done: deferred to #223

The following were not run, and `best` must not be used in production before they are ([#223](https://github.com/naturalis/timegraft/issues/223)):

- tree sets under `best`: genus_rate draws, alternative roots and the lengths of bootstrap trees. The workflow refuses `ml.lengths: best` with `replicates.n` above 0 unless `ml.experimental: true` is set;
- a nonzero-replicate smoke test;
- PD on the best-fit scale;
- other classes, Insecta included (#83's 0.133 plateau is on the K2P scale; no insect genera are in the Iberian pair);
- simulations with known true lengths and nested sampling;
- a dating and uncertainty model calibrated for the best-fit scale on independent, taxonomically stratified references;
- relative node ages and PD with identical fixed crown ages.

## Settings of the experimental variant

| Setting | Default (`k2p`) | Variant `best` (provisional, Iberian, point trees only) |
| --- | --- | --- |
| `ml.lengths` | k2p | best |
| `crown_age.rate` | 0.0115 | 0.0156 (paired lengths; not from TimeTree) |
| `crown_age.plausibility.saturation` | 0.15 | 0.50 (fitted plateaus × 0.15) |
| `saturation_cap`, `rate_factor`, `young_factor`, `rate_outlier_z` | 0.9, 10, 3, 3.5 | unchanged |
| `replicates.rate_range` | 1.9 | unchanged (relative) |
| `placement.rate` | 0.0115 | 0.0115 (raw identity, held fixed) |
| Insecta plateau (#83) | 0.133 | not calibrated: needs #83's groups run under best |
| Tree sets | yes | refused unless `ml.experimental: true` |
