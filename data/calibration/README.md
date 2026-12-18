# Calibration groups: per-class thresholds (#83)

Evidence for [#83](https://github.com/naturalis/timegraft/issues/83) (E3.6 of epic [#131](https://github.com/naturalis/timegraft/issues/131)): thresholds of the consistency layer set per class on groups set aside for calibration, instead of on the Iberian run alone, and never on a test tree. Gate 1 ([#147](https://github.com/naturalis/timegraft/issues/147)) judges this issue under two metrics: every setting it chooses must be justified only by the calibration set or the calibration groups (metric 6), and the tree-set coverage of [#145](https://github.com/naturalis/timegraft/issues/145) must hold on each calibration group (metric 3).

## What a calibration group is

The calibration set was fixed in Gate 0 on 1 December 2026 (`data/gates/gate-0/GATE.md`; `data/validation/split.tsv`, column `set`). Each of its COI trees is a dated tree of one clade, not built from COI, with BINs mapped to its tips (`data/validation/mappings/`). A calibration group is used in two ways:

1. **Against its reference tree.** The node ages of the tree, set against K2P distances between the BINs mapped to its tips, measure saturation and the rate per class with no TimeTree and no Iberian data involved. This needs only the BOLD records of the mapped genera (`genera.tsv`). It is what `saturation.py` and `rates.py` do.
2. **Through the pipeline.** The BOLD records of the whole clade (`groups.tsv`, a `--taxon` filter for `python -m timegraft.bcdm`), run like the Iberian data, give the backbones and genus trees on which the coverage checks of #145, the screening thresholds and the concordance thresholds are measured. No group has been run yet.

Every script here reads only trees whose `set` is `calibration` and whose status is not `dropped`.

## The groups (18 December 2026)

| Group | Class | Clade | Mapped ingroup tips | Genera | Root (Ma) |
| --- | --- | --- | --- | --- | --- |
| cand02 | Insecta | Cicindelidae: Manticorini (all tiger beetles as ingroup) | 11 | 8 | 257 |
| cand10 | Insecta | Vespidae | 54 | 33 | 167 |
| cand17 | Actinopteri | Alestidae | 28 | 13 | 87 |
| cand43 | Insecta | Nerioidea | 4 | 3 | 108 |
| cand46 | Insecta | Heliozelidae | 7 | 6 | 136 |
| cand49 | Insecta | Cucujiformia | 81 | 77 | 234 |

The root ages include outgroups; within the ingroups the oldest split is about 234 Ma for Insecta and 53 Ma for Actinopteri. cand07, cand09, cand13 and cand22 belong to the calibration set but have no dated tree or mapping in the repository yet; cand13 would add Arachnida.

What follows from this before any distance is computed:

- **Only two classes can be calibrated, and only one well.** Insecta has five trees, two of them large (cand10, cand49). Actinopteri rests on one tree of 28 mapped tips whose ingroup stops at 53 Ma, which may not reach the plateau; there it may only be bounded from below. Every other class keeps the pooled value, and #83 should say so.
- **cand43 and cand46 add little.** With 6 and 21 pairs of distinct BINs, their own fits are unstable (in the simulation below, cand43's bootstrap interval of the plateau runs from 0.15 to over 1,000); they count only within the Insecta fit, where the plateau is shared and each group has its own rate.
- **`split.tsv` still says `pending` for cand43, cand46 and cand49**, although their trees and mappings are committed and Gate 0 metric 1a counts them. The column was not updated after the repository scan of 2 December 2026.

## Saturation plateau and rate allowance

To run (the BOLD data package is not in the repository, so `extract.sh` runs where it is; use the package the tips were mapped against, `BOLD_Public.30-Oct-2026.parquet`, per `mappings/summary.tsv`):

```
python3 -I data/calibration/genera.py data/validation data/calibration
bash data/calibration/extract.sh /path/to/BOLD_Public.30-Oct-2026.parquet
PYTHONPATH=src python data/calibration/saturation.py data/validation data/calibration data/calibration/results --boot 200
PYTHONPATH=src python data/calibration/rates.py data/calibration/results
```

`saturation.py` needs MAFFT and SciPy (both in `environment.yml`) and takes under a minute at 50 bootstrap replicates. What each output decides:

- **`saturation`** (0.15): `plateau_root_to_tip` per class, if the plateau is reached.
- **`saturation_cap`** (0.9): `cap_from_lower`, which holds the factor flat from the lower 95% bound of the plateau, as #83 proposes.
- **`rate`** (0.0115) per class: only where the per-group rates of a class agree with each other and differ from 0.0115 beyond their spread (#18 rejected rates fitted to TimeTree crowns).
- **`rate_factor`** (10) and **`young_factor`** (3): `rates_summary.tsv`, the slowdown and speed-up that nodes up to 100 Ma imply against 0.0115.

**Status:** the scripts are in place; the records are not yet extracted, so there are no results.

### What a simulation shows about the method

Sequences were simulated along the six calibration trees (658 sites, one sequence per mapped BIN, every lineage at 0.0115 per Myr, rates among sites gamma-distributed with shape 0.25, a strong but not unusual heterogeneity for COI). Not committed; the numbers only show what the method does with known inputs:

- The scripts run end to end: 5,115 pairs; plateau of Insecta 0.685 (95% 0.674 to 0.696; root-to-tip 0.343), cap from the lower bound 0.984; Actinopteri 0.427 (0.400 to 0.453).
- **The fitted rates are well below the simulated one**: 0.0039 to 0.0080 per group, against 0.0115. With rates varying among sites more than K2P allows, the curve bends from the start, and a single exponential fitted to the whole age range puts its initial slope too low. The fitted rate is an apparent rate on K2P distances, which is also what the pipeline divides by, but it is not a substitution rate.
- **As a result `rates.py` reports a slowdown where there is none**: median 2.3 for Insecta (95% quantile 2.9), with 1% of nodes beyond the current `rate_factor`, although every simulated lineage evolves at exactly the default rate. On real data, part of any measured slowdown is this artefact. Before `rate_factor` is set from `rates_summary.tsv`, the slowdowns should be compared with those of a simulation like this one with the fitted plateau, or the young nodes (where the curve is still close to straight) used alone.
- The plateau depends on the age range the trees cover: the Insecta trees reaching 234 Ma constrain it much better than the one fish tree reaching 53 Ma.

## The other thresholds of #83

These need the groups run through the pipeline (`groups.tsv`):

| Threshold | Needs | Note |
| --- | --- | --- |
| `screening.margin`, `min_identity` | mislabels injected into each group, as in #55 | |
| `screening.rate_outlier_z` (3.5) | the share of flagged units confirmed by other flags, per group | flags units in 29% of assessed Iberian genera |
| `screening.translation.*` | simulated nuclear copies, as in #55 | reported only; not class specific |
| `concordance.*` | errors injected per group, as in #56 and #71 | |
| tree-set spreads of #145 | `data/iberia/consistency/calibration/backbone_coverage.py` and `crown_shape.py` on each group's run | Gate 1 metric 3 |

`groups.tsv` takes the clade of each tree as it was mapped: cand02's ingroup is all tiger beetles (Cicindelinae, in Carabidae in COL XR), not only Manticorini. cand49 sampled 23 Cucujiformia families, together a large share of BOLD's beetles; its run should be costed against [#150](https://github.com/naturalis/timegraft/issues/150) before it is started on the in-house node, or narrowed to the families with most mapped tips.
