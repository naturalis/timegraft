# Calibration groups: per-class thresholds (#83)

Evidence for [#83](https://github.com/naturalis/timegraft/issues/83) (E3.6 of epic [#131](https://github.com/naturalis/timegraft/issues/131)): thresholds of the consistency layer set per class on groups set aside for calibration, instead of on the Iberian run alone, and never on a test tree. Gate 1 ([#147](https://github.com/naturalis/timegraft/issues/147)) judges this issue under two metrics: every setting it chooses must be justified only by the calibration set or the calibration groups (metric 6), and the tree-set coverage of [#145](https://github.com/naturalis/timegraft/issues/145) must hold on each calibration group (metric 3).

## What a calibration group is

The calibration set was fixed in Gate 0 on 1 December 2026 (`data/gates/gate-0/GATE.md`; `data/validation/split.tsv`, column `set`). Each of its COI trees is a dated tree of one clade, not built from COI, with BINs mapped to its tips (`data/validation/mappings/`). A calibration group is used in two ways:

1. **Against its reference tree.** The node ages of the tree, set against K2P distances between the BINs mapped to its tips, measure saturation and the rate per class with no TimeTree and no Iberian data involved. This needs only the BOLD records of the mapped genera (`genera.tsv`). It is what `saturation.py` and `rates.py` do.
2. **Through the pipeline.** The BOLD records of the whole clade (`groups.tsv`, a `--taxon` filter for `python -m timegraft.bcdm`), run like the Iberian data, give the backbones and genus trees on which the coverage checks of #145, the screening thresholds and the concordance thresholds are measured. All six groups were run on 18 and 19 December 2026 for the tree-set checks of #145 (below). The screening thresholds were measured on the records of the mapped genera instead (`representatives.py`, below); the concordance thresholds were not part of the time-boxed scope and keep their values.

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

**Results (18 December 2026)**, on the records of `BOLD_Public.30-Oct-2026.parquet` (2,748 BINs in 140 genera), 200 bootstrap replicates (`results/plateau.tsv`, `results/rates_summary.tsv`):

| Set | Pairs | Pairwise plateau (95%) | Root-to-tip plateau | Cap from lower bound |
| --- | --- | --- | --- | --- |
| Insecta (5 trees, one rate each) | 4,516 | 0.267 (0.257 to 0.276) | 0.133 | 0.965 |
| Actinopteri (cand17 alone) | 171 | 0.196 (0.187 to 0.207) | 0.098 | 0.955 |

Each BIN pair counts once: where several tips of a tree map to one BIN, the first tip by label stands for it (since 19 December 2026; before, cand17 had 362 pairs with duplicates, plateau 0.189; the insect figures did not change).

Insect K2P distances between BINs reach a median of about 0.10 at 5 to 10 Ma and 0.15 at 20 to 40 Ma, then level off at 0.26 from about 150 Ma. The fish tree stops at 53 Ma in its ingroup, so its plateau is fitted where most pairs are already above 0.15 and rests on one tree: it is reported, not used.

Rates (nodes up to 100 Ma, against 0.0115): Insecta, 99 nodes, median slowdown 3.7, 95% quantile 7.3, 99% quantile 8.3; 1% of nodes beyond `rate_factor` 10 and 2% more than three times faster than the default rate. By age, the median slowdown is 1.7 for nodes up to 20 Ma, 3.3 for 20 to 50 Ma and 4.3 for 50 to 100 Ma: it grows with age, as the K2P artefact of the simulation above predicts, so the older figures overstate the slowdown.

**What is set.** `crown_age.plausibility.by_taxon` (new; the genus takes the settings of its most specific taxon with an entry, and `plausibility_source` in the provenance says which) gives Insecta `saturation: 0.133` and `saturation_cap: 0.965`. Every other class keeps 0.15 and 0.9, which stay as they were for want of calibration trees. `rate_factor` (10) and `young_factor` (3) hold for insects and are kept. The Iberian reference run has no insect genus (`genera/taxonomy.tsv` of `iberia-reference.tar.gz`), so none of its outputs change.

### Screening: `min_identity` and `rate_outlier_z`

`representatives.py` picks a representative per BIN of the extracted records as the pipeline does, and the screening benchmark of #55 (`data/iberia/consistency/screening/benchmark.py`) runs on them unchanged; `rate_outliers.py` builds the genus trees (K2P, BIONJ, rooted on the nearest genus of the family) and applies the relative-rate check at a grid of thresholds. Results in `results/screening/`. The records are those of the mapped genera only, not whole clades, so a unit has fewer other genera to be confused with than in a BOLD build; recall is if anything optimistic.

- **`min_identity` stays 0.80.** On 2,635 insect units, 2% mislabelled as another genus of the family are caught at 0.956 at the defaults (0.80, margin 0.02), and 1.0 across orders; 1.2% of units are set aside without injected errors. The 1% quantile of insect congener identity suggests 0.83, which raises recall to 0.964 and nearly doubles the units set aside (2.1%): the same trade as on the Iberian data in #55, decided the same way.
- **`rate_outlier_z` stays 3.5.** 87 insect genera with at least four kept units: 3.5 flags 31 units in 24 genera (28%, against 29% on the Iberian run); 29% of them are also `numt_like` or `frameshift`, against 3.1% of all assessed units, a ninefold enrichment as on the Iberian run (10.2% against 1.1%). At 5, 14 units are flagged, 36% confirmed, but 4 of the 9 confirmed units are no longer caught; at 7, 7 units and 57%. A higher threshold buys precision with confirmed errors, which `set_aside` exists to remove; the figures are small and do not favour a value per class.

### What a simulation shows about the method

Sequences were simulated along the six calibration trees (658 sites, one sequence per mapped BIN, every lineage at 0.0115 per Myr, rates among sites gamma-distributed with shape 0.25, a strong but not unusual heterogeneity for COI). Not committed; the numbers only show what the method does with known inputs:

- The scripts run end to end: 5,115 pairs; plateau of Insecta 0.685 (95% 0.674 to 0.696; root-to-tip 0.343), cap from the lower bound 0.984; Actinopteri 0.427 (0.400 to 0.453).
- **The fitted rates are well below the simulated one**: 0.0039 to 0.0080 per group, against 0.0115. With rates varying among sites more than K2P allows, the curve bends from the start, and a single exponential fitted to the whole age range puts its initial slope too low. The fitted rate is an apparent rate on K2P distances, which is also what the pipeline divides by, but it is not a substitution rate.
- **As a result `rates.py` reports a slowdown where there is none**: median 2.3 for Insecta (95% quantile 2.9), with 1% of nodes beyond the current `rate_factor`, although every simulated lineage evolves at exactly the default rate. On real data, part of any measured slowdown is this artefact. Before `rate_factor` is set from `rates_summary.tsv`, the slowdowns should be compared with those of a simulation like this one with the fitted plateau, or the young nodes (where the curve is still close to straight) used alone.
- The plateau depends on the age range the trees cover: the Insecta trees reaching 234 Ma constrain it much better than the one fish tree reaching 53 Ma.

## Result per threshold (19 December 2026)

One row per threshold of #83 and class. "Insecta" rests on cand02, cand10, cand43, cand46 and cand49; "Actinopteri" on cand17 alone, which is reported and never used. Every other class keeps the global value, for want of a calibration tree. The evidence is in the sections below and in `results/`.

| Threshold | Global value | Insecta | Actinopteri | Outcome | Evidence |
| --- | --- | --- | --- | --- | --- |
| `crown_age.plausibility.saturation` | 0.15 | 0.133 (pairwise 0.267, 95% 0.257 to 0.276) | 0.098 | **class specific**: Insecta 0.133 via `by_taxon` | `results/plateau.tsv` |
| `crown_age.plausibility.saturation_cap` | 0.9 | 0.965 (from the lower 95% bound of the plateau) | 0.955 | **class specific**: Insecta 0.965; 0.9 kept elsewhere, still a convention (#136) | `results/plateau.tsv` |
| `crown_age.rate` | 0.0115 | per-group rates 0.0015 to 0.0031 on K2P, which the simulation shows are biased low | 0.0108 | holds: the insect groups do not agree beyond the artefact, and #18 rejected fitted rates | `results/plateau.tsv`, simulation below |
| `crown_age.plausibility.rate_factor` | 10 | slowdown q99 8.3; 1% of 99 nodes beyond 10 | | holds | `results/rates_summary.tsv` |
| `crown_age.plausibility.young_factor` | 3 | 2% of nodes more than 3 times faster | | holds | `results/rates_summary.tsv` |
| `screening.margin`, `min_identity` | 0.02, 0.80 | recall 0.956 within families, 1.0 across orders; 1.2% set aside | | holds (0.83 nearly doubles the units set aside) | `results/screening/injection*.tsv` |
| `screening.rate_outlier_z` | 3.5 | 28% of genera flagged; 29% of flagged units confirmed against 3.1% overall | | holds | `results/screening/rate_outliers*.tsv` |
| `screening.translation.min_changed_codons`, `max_nonsynonymous_share` | 8, 0.5 | simulated copies at 2% divergence caught at 0.975, at 1% at 0.06; 1.8% of real pairs flagged | | holds; reported only, not class specific | `results/screening/numt_simulation.tsv` |
| `concordance.max_share`, `min_flags`, `min_hits` | 0.0, 2, 5 | not measured | not measured | keeps its value: outside the time-boxed scope (needs injected placement errors per group, as in #56 and #71) | |
| `replicates.interval_sigma_factor` | 1.75 | pooled coverage 91.3% over 322 held-out nodes on the final settings (89.8% over 251 on 19 December) | cand17 85.0% (96.3%) | holds (Gate 1 metric 3 passes) | `results/spreads_gate1/` (`results/spreads/`) |
| `replicates.higher_taxa_sigma_factor` | 1 | as above | as above | holds | `results/spreads_gate1/` (`results/spreads/`) |
| `replicates.timetree_crown_sigma` | 0.4 | median draw spread 0.47 at the backbone nodes younger than 30 Myr, which are covered at 90% (95.0% on the final settings) | 0.32 (one node) | holds | `results/spreads_gate1/` (`results/spreads/`), below |
| `replicates.crown_distribution` | exponential | cand49: beta fits best (median position 0.68, Iberia 0.57); on the final settings the exponential is slightly ahead of the log-uniform (on 19 December the reverse) | too few crowns | holds; the alternatives stay pre-declared Gate 2 variants | `results/spreads_gate1/*/crown_shape.txt` (`results/spreads/`) |

## Tree-set spreads of #145 on the calibration groups (Gate 1 metric 3)

`run_groups.sh` ran cand02, cand10, cand17, cand43 and cand46 on srv-0002 on 18 December 2026: whole-clade BOLD records (`groups.tsv`), the workflow at the defaults with the Iberian rooting, then `backbone_coverage.py` (40 halves x 40 replicates, the adopted #145 settings) and `crown_shape.py`. Results in `results/spreads/<group>/`. TimeTree had no age for the root of every group's backbone, so each root has the ingroup crown age of the group's reference tree (`root_age.py`; a calibration tree, so Gate 1 metric 6 holds), fixed in the refit as in the draws.

The backbone of one family has few nodes TimeTree dates, so very little can be held out:

| Group | Held-out nodes | In the central 95% | In the central 50% | Below / above |
| --- | --- | --- | --- | --- |
| cand02 (tiger beetles) | 3 | 72.5% | 40% | 7.5% / 20% |
| cand10 (Vespidae) | 3 | 100% | 77.5% | 0 / 0 |
| cand17 (Alestidae) | 4 | 96.3% | 32.5% | 0 / 3.7% |
| cand43, cand46 | 0 or 1 | not defined | | |
| pooled | 10 | 91.2% (160 held-out ages) | | |

(Interpolation sigma 0.39; 0.5 changes only cand17, to 98.8%.) In cand02 the misses are two nodes: one TimeTree places at 18 Ma, interpolated at about 3 Ma, and one at 41 Ma, interpolated at 105 to 132 Ma below a root of 161 Ma. With three or four nodes a group's share moves by a third with each node, so a single group's figure cannot pass or fail the 85% to 98% band in any meaningful sense; pooled, the ten nodes fall within it.

Crown shape: 2, 2, 4, 0 and 0 genera have a TimeTree crown (8 in all, one younger than its barcode age), too few to compare the shapes; the exponential default is not contradicted.

### cand49 and the pooled judgement (19 December 2026)

cand49 (Cucujiformia, 23 beetle families; 305,215 records) ran on srv-0002 in 45 minutes for the workflow, after metric 3 had been amended to be judged pooled over the groups ([#218](https://github.com/naturalis/timegraft/pull/218), merged before the run's results were pushed). Its backbone has 241 nodes that TimeTree dates.

| Set | Held-out nodes | Held-out ages | In the central 95% | In the central 50% | Below / above |
| --- | --- | --- | --- | --- | --- |
| cand49 | 241 | 4,800 | 89.8% | 51.1% | 2.4% / 7.9% |
| **Pooled, all groups (metric 3)** | **251** | **4,960** | **89.8%** | **51.0%** | **2.3% / 7.8%** |
| Pooled without cand49 | 10 | 160 | 91.2% | | |
| Iberian backbone (#145) | 387 | | 94.2% | 54.8% | 3.6% / 2.3% |

At the adopted interpolation sigma (0.39). With 0.5: 91.5% pooled. **Metric 3 passes on the calibration groups** (85% to 98%), so the gate's fallback (recalibrate once on the groups) does not apply, and the #145 settings stay. The misses lean to one side: 7.8% of held-out TimeTree ages lie above the central 95%, against 2.3% on the Iberian backbone, so on beetle backbones the draws run somewhat young. This is reported, not acted on: the metric passes, and correcting it would be tuning on the calibration groups beyond what the gate allows.

**Crown shape, cand49.** 137 genera with a TimeTree crown (11 younger than their barcode age; 126 fitted). The free beta fits best (a = 1.41, b = 0.81; median position 0.68 of the log range), by 25 AIC units over the log-uniform and 27 over the exponential. On the Iberian run the median position was 0.57 and the exponential beat the log-uniform; here the log-uniform is slightly ahead. Neither of the frozen alternatives is clearly better, and both are already pre-declared variants for Gate 2 (shape of the midpoint draws; point crown at the beta position), so the exponential default stays. The beetle figure strengthens the case for the beta-position variant: TimeTree's crowns sit further above the log midpoint in beetles than in the Iberian genera.

**`timetree_crown_sigma`.** #145 set it to the median draw spread of the Iberian backbone calibrations younger than 30 Myr, since TimeTree gives no interval for a genus crown. On the calibration groups, 23 held-out backbone nodes are younger than 30 Myr (20 in cand49, one each in cand02, cand10 and cand17; 804 held-out ages over the splits). Their median draw spread (`log_sd`) is 0.46 (0.47 for the insect groups, 0.32 for cand17's one node), against 0.30 for the older nodes, and 90.3% of their held-out ages fall in the central 95% (6.0% below, 3.7% above). The young insect spreads are a little wider than 0.4, but covered as intended, and 0.4 lies between the insect and fish figures; it is kept.

### Rerun on the final Gate 1 settings (22 December 2026)

All six groups were run again on srv-0002 at commit 0b86cd5 (epic branch of #130 with #210, #213, #217 and #221 in), with `run_groups.sh` in fresh mode: `SPREADS=data/calibration/results/spreads_gate1 RUNS=results/calibration_gate1`, records extracted afresh from `BOLD_Public.30-Oct-2026.parquet` (SHA-256 `552f65f7…5a40`; 24,641,657 records read, at most 50 per BIN). Results in `results/spreads_gate1/<group>/`; `inputs.txt` gives the package, filter and the SHA-256 of each extract, `run.txt` the host and commit. The evidence of 19 December in `results/spreads/` is unchanged.

The rule this rerun is judged by: metric 3 is judged on the calibration groups **pooled**, by the amendment of 18 December 2026 in `data/gates/gate-1/GATE.md`, which was adopted after five of the six groups had been run (cand02, cand10, cand17, cand43, cand46) and before cand49 was run. The Iberian half is unchanged by it.

**Code of the two halves.** The groups ran at 0b86cd5, the Iberian backbone at 62724f9. The only commit between them (f1f786e, #228) changes comment lines in `config/best_lengths.yaml`, an overlay neither run uses (`git diff 0b86cd5 62724f9` touches no other file), so the code, inputs and settings of metric 3 are the same for both halves.

| Group | Held-out nodes | Held-out ages | In the central 95% | In the central 50% | Below / above |
| --- | --- | --- | --- | --- | --- |
| cand02 | 2 (3) | 40 (40) | 20.0% (72.5%) | 0% (40%) | 50.0% / 30.0% |
| cand10 | 6 (3) | 120 (40) | 100% (100%) | 62.5% (77.5%) | 0 / 0 |
| cand17 | 6 (4) | 120 (80) | 85.0% (96.3%) | 18.3% (32.5%) | 0 / 15.0% |
| cand43, cand46 | none | | not defined | | |
| cand49 | 308 (241) | 6,160 (4,800) | 91.7% (89.8%) | 52.8% (51.1%) | 1.4% / 6.9% |
| **Pooled, all groups (metric 3)** | **322 (251)** | **6,440 (4,960)** | **91.3% (89.8%)** | **52.0% (51.0%)** | **1.6% / 7.1%** |
| Pooled without cand49 | 14 (10) | 280 (160) | 82.1% (91.2%) | 34.6% (45.6%) | 7.1% / 10.7% |

19 December in brackets, recomputed from the saved evidence by the same method. Held-out ages are repeated predictions of the same nodes over 40 random halves (and 40 replicates each), not independent observations: 6,440 ages come from 322 distinct nodes, and the share is a coverage over splits, not a sample of 6,440. The dominance of cand49 and the coverage outside it (below) are limitations to carry into Gate 1's `REPORT.md` and the research preview. Interpolation sigma 0.39; with 0.5, 93.0% pooled (91.5%).

**The Iberian half of metric 3**, on the same final code: the backbone of the Iberian workflow run of the final #226 parity check (62724f9, `config/config.yaml config/iberia.yaml`), with `backbone_coverage.py` at 40 halves x 40 replicates. Results in `results/spreads_gate1/iberia/` (`run.txt` gives the command and the checksums of the backbone).

| Iberian backbone | Held-out nodes | Held-out ages | In the central 95% | In the central 50% | Below / above |
| --- | --- | --- | --- | --- | --- |
| Interpolation sigma 0.39 (adopted) | 368 (386) | 7,360 (7,720) | **95.4%** (94.2%) | 57.0% (54.8%) | 2.4% / 2.2% |
| Interpolation sigma 0.5 | 368 (386) | 7,360 (7,720) | 95.7% (94.6%) | 57.7% (55.5%) | 2.3% / 1.9% |

In brackets, the #145 evidence (8 December) recomputed the same way. #145 reported 387 calibrations; the root is always kept, so 386 can be held out. The backbone has fewer dated nodes after the backbone queries were redesigned in #217.

**Metric 3 passes on the final settings, on both halves** (calibration groups pooled 91.3%, Iberian backbone 95.4%, band 85% to 98%), and the #145 settings stay.

Two things are stated with the verdict:

- **The pass rests on cand49**, which holds 96% of the held-out ages. The five small groups together are now below the band (82.1%), but over 14 nodes; the amendment of 18 December judges the groups pooled for this reason.
- **cand02 has two held-out nodes.** With the backbone queries redesigned in #217, TimeTree no longer dates its node at 41 Ma, so each split holds out one of two nodes and predicts it from the other and the fixed root. The node at 36 Ma is then put at about 149 Ma; the node at 18 Ma was already missed in every split on 19 December.

Each group kept the same number of records as on 19 December, with 0.1% (cand17) to 9.8% (cand10) of them replaced, as expected after #210's longest-record rule: cand02 3,016 (219 replaced), cand10 13,191 (1,294), cand17 892 (1), cand43 5,836 (425), cand46 2,488 (223), cand49 305,215 (24,910). The cand49 workflow took 1 h 30 min.

Crown shape, cand49: 150 genera with a TimeTree crown (140 fitted). The beta still fits best (a = 1.44, b = 0.84; median position 0.68), by 27 AIC units over the exponential and 28 over the log-uniform; the exponential is now slightly ahead of the log-uniform. The default and the pre-declared Gate 2 variants are unchanged.
