# Gate 1: freeze before whole databases are built

Declared on 9 December 2026 for [#147](https://github.com/naturalis/timegraft/issues/147), the gate that ends phase 2 for both [#129](https://github.com/naturalis/timegraft/issues/129) (tree sets) and [#130](https://github.com/naturalis/timegraft/issues/130) (sequence handling). This file is committed on its own, before [#148](https://github.com/naturalis/timegraft/issues/148), [#149](https://github.com/naturalis/timegraft/issues/149), [#150](https://github.com/naturalis/timegraft/issues/150), [#83](https://github.com/naturalis/timegraft/issues/83), [#118](https://github.com/naturalis/timegraft/issues/118) and [#123](https://github.com/naturalis/timegraft/issues/123) report, so that the history shows the order. It is committed to `main`, where both epics see it. The tree-set issues [#142](https://github.com/naturalis/timegraft/issues/142) to [#146](https://github.com/naturalis/timegraft/issues/146) have already reported; the metrics that rest on them are marked *known* below, with what was known. The judgement of every metric goes in `REPORT.md` next to this file, linked from the roadmap.

## What the gate decides

Whether the settings can be frozen and tagged as a release, so that the first whole-database trees (BOLD, [#152](https://github.com/naturalis/timegraft/issues/152); UNITE, [#155](https://github.com/naturalis/timegraft/issues/155)) are built and scored with settings, test trees and metrics that were all fixed before any of them existed. The epic branches of #129 and #130 are merged into `main` when the gate is passed, and not before (roadmap).

## Decision rule

Every *must* metric either passes, or its stated consequence is applied and recorded in `REPORT.md`. Metrics 1, 2a to 2d, 7 and 8 have no consequence to fall back on: the gate is not passed until they pass. Every *report* metric is recorded as well. The gate is **passed** when all of this is done; the release is then tagged (below) and phase 3 starts.

## Metrics

| # | Metric | Pass | If it fails | Kind | Known or blind |
| --- | --- | --- | --- | --- | --- |
| 1 | Release gate of the consistency layer (gate version 3, [#104](https://github.com/naturalis/timegraft/issues/104); `evaluate.py --version 3`), on the Iberian reference data, with the frozen settings | every *must* metric that passed in the latest full gate run (`data/iberia/consistency/benchmark/results_108/gate/decision.txt`: decision "ship as default", all must metrics run passing) passes again | no fallback: fix, then run again | must | blind |
| 2a | Tree set of the Iberian run, frozen settings, `replicates.n` at the frozen count *R* (100, or 50 if the fallback of metric 5 is applied), every source of the defaults on: produced | all replicate parts, draw tables and `replicates/diversity/` outputs written; every replicate assembles | no fallback | must | known: produced in memory for 50 replicates per configuration in #146; the workflow run at 100 not yet made |
| 2b | The same: reproducible from seeds | a second run with the same `replicates.seed` gives byte-identical `replicates/` outputs (backbones, genus tables, draw tables, diversity tables) | no fallback | must | blind |
| 2c | The same: the point tree at the centre | (i) with every source off, every assembled replicate is byte-identical to `grafted.tre` and every diversity interval collapses to the point value; (ii) with every source on, the point crown is the median of the drawn crowns, by the check of #144 (`tree-sets/crown_centre.py`, 4,000 draws: sd of the scores between 0.9 and 1.1, none beyond 4); (iii) the median over the backbone's internal nodes of the median replicate age over the point age lies between 0.95 and 1.05 | no fallback | must | known: (i) on the toy data; (ii) sd 0.984, none beyond 4 (#144, #145 defaults); (iii) for genus stems, a median shift of -1% (#145) |
| 2d | Tree set of an ITS stand-in (below): produced and reproducible from seeds | as 2a and 2b | no fallback | must | blind |
| 2e | The same: the point tree at the centre | as 2c | ITS tree sets are released without the claim of 2c, which is checked again on the UNITE build (Gate 4, [#162](https://github.com/naturalis/timegraft/issues/162)) | must | blind |
| 3 | Calibrated uncertainty ([#145](https://github.com/naturalis/timegraft/issues/145)): held-out TimeTree ages in the central 95% of their predictive distribution (the drawn backbones plus each estimate's own noise; `calibration/backbone_coverage.py`, 40 halves) | between 85% and 98%, on the Iberian backbone and on each calibration group of #83 | recalibrate once, on the calibration groups only, and report both values | must | known for Iberia: 94.2% at the #145 defaults; blind for the calibration groups |
| 4 | Method rule and ML trees (#148, #149) | merged; the rule, its thresholds and the size above which genera get no ML tree written in `configuration.md` and the constants register | the BOLD build uses the current method for all genera, and ML trees become a pre-declared variant | must | blind |
| 5 | Cost (#150): wall time of one BOLD release, point tree plus a tree set of *R* replicates, on the bare-metal node | measured per 10,000 BINs, by route, with and without replicates; the release predicted to take at most **14 days on 1 node** (below) | in this order, until it fits: lower the size threshold for ML trees; then *R* = 50 instead of 100, which then holds for metrics 2a to 2e as well; record which was applied | must | blind |
| 6 | Per-class calibration (#83) and backbone dating (#118, #123) | merged, with every setting they choose justified only by the calibration set or the calibration groups: no tree of the test set (Gate 0 and its amendments) appears in their inputs, scripts or evidence | a setting chosen with a test tree is reverted to its value before the issue, and the issue is reported as a post hoc variant | must | blind |
| 7 | Constants register ([#137](https://github.com/naturalis/timegraft/issues/137)) | complete: `tests/test_constants.py` passes on the frozen settings (every numeric setting registered, with value, origin and basis), and no entry's `next` names an open issue of #129 or #130 | no fallback | must | known: the test passes now; entries with `next` pending on #129 or #130 to be counted at judgement |
| 8 | Test suite | passes | no fallback | must | blind |
| 9 | Durations of the remaining phases, revisited (roadmap) | none | | report | blind |

**Metric 2c (iii)** compares, per internal node of the point backbone, the median of its age across the *R* replicates with its point age, and takes the median of those ratios over nodes. Polytomy resolutions keep every point node's age, so (iii) is not affected by them. Faith's PD is not asked to be centred: a resolved polytomy has less PD than the unresolved one by construction, and #146 measured the medians at 1% to 4% below the point values.

**Metric 6** applies to settings chosen by #83, #118 and #123 only. A setting checked on the Iberian reference run, which holds none of the test trees' clades as such, is not a test tree; a score of any test tree in their evidence is.

## The ITS stand-in (metrics 2d and 2e)

The eDentity subset ([#185](https://github.com/naturalis/timegraft/issues/185)) is not chosen yet and may not be in hand when this gate is judged. The ITS tree set is therefore judged on a stand-in, chosen now: **all UNITE species hypotheses of the order Boletales, from the UNITE general FASTA release for Fungi of 19 February 2025 (version 10.0), with dynamic species hypotheses and singletons included (`sh_general_release_dynamic_s_19.02.2025_dev.fasta`, the untrimmed sequences, so that ITSx extraction is part of the run)**, one sequence per species hypothesis: the file holds exactly one for each (UNITE's reference sequence where the species hypothesis has one, otherwise its representative), so that sequence is the unit's representative and the medoid rule of the workflow has no choice to make (amended on 10 December 2026, below), run with the `its` marker settings as frozen. Boletales was chosen because it is of moderate size (in the order of a hundred genera) and not the subject of any test tree of Gate 0 at order level: cand54 (Boletaceae) is a calibration tree, while the ITS test trees are Agaricaceae, Russulales, *Phaeolus*, *Amanita* and Agaricomycetes as a whole (cand53), for which Boletales is a small part. Nothing is tuned on this set: it is used to check that ITS tree sets are produced, reproducible and centred, and its ages are not scored. If the eDentity subset is in hand by judgement, it is run as well and reported, but metrics 2d and 2e are judged on the stand-in.

## On passing

1. Merge the epic branches of #129 and #130 into `main`.
2. Tag the merge as `gate-1` (an annotated tag naming this file and `REPORT.md`) and publish it as a GitHub release, with the frozen `config/config.yaml` and `docs/technical/constants.md` attached.
3. Record in `REPORT.md`: the commit tagged; the test set as it stands (Gate 0 and its amendments, unchanged by this gate); and the metrics of Gate 2 below.

Anything changed in the settings after the tag is reported as a post hoc variant next to the frozen result, never in its place.

## The metrics of Gate 2 ([#161](https://github.com/naturalis/timegraft/issues/161)), fixed here

Gate 2 judges the first BOLD tree set against the test trees. Its metrics are fixed now, before that tree set exists; the scripts that compute them (#157 to #159) may still be written, but not change these definitions.

| # | Metric | Pass | If it fails |
| --- | --- | --- | --- |
| G2.1 | Coverage of 95% intervals of node ages against the test trees' ages ([#158](https://github.com/naturalis/timegraft/issues/158)): share of test-tree nodes whose age lies in the central 95% of the tree set's ages for the matching node | between 85% and 98% | report the shortfall as measured error; recalibrate once on calibration groups, never on test trees, and report both |
| G2.2 | Node ages against independent ages ([#157](https://github.com/naturalis/timegraft/issues/157)): median error factor per source of the age (TimeTree, interpolated, barcode crown) | reported per source; no source worse than the legacy pipeline (`legacy.yaml`) on the same nodes | report |
| G2.3 | Within-genus structure against the test trees ([#159](https://github.com/naturalis/timegraft/issues/159)), defined below | timegraft below the median of B2 in significantly more eligible genera than not (one-sided sign test, p < 0.05), with at least 10 eligible genera | reframe the pitch around grafting and intervals; with fewer than 10 eligible genera the metric is recorded as inconclusive, and the pitch is framed as for a fail until Gate 4 |
| G2.4 | Quality report ([#153](https://github.com/naturalis/timegraft/issues/153)), defined below | produced; every class flagged as below has a cause recorded in `REPORT.md` of Gate 2 | fix before release |

**G2.3, the deciding measure.** A genus is eligible when a test tree holds at least 5 of its units' species (matched as in #157). For each eligible genus, the test tree and the three trees compared are pruned to the shared species: timegraft's genus subtree, B1 (a star at the crown) and B2 (100 pure-birth trees at the same crown, #135). The deciding statistic is the normalised quartet distance to the pruned test tree. Per genus, timegraft counts as closer than random when its distance is below the median of the 100 B2 distances; ties with that median count for neither. The sign test is taken over all eligible genera, pooled over test trees, with each genus counted once (where two test trees hold a genus, the one with more shared species). Patristic correlation, the distance of B1, and results by genus size and divergence are reported and do not decide.

**G2.4, what counts as an increase.** Flags are counted per class as a rate: genera flagged or moved, units set aside, crowns demoted and TimeTree answers flagged or rejected, each per 1,000 units of the class. A class present in the Iberian reference run is flagged when any of these rates is more than twice its Iberian rate. A class absent from the Iberian run (insects, arachnids, springtails, millipedes, centipedes, tetrapods and any other) has no baseline of its own and is flagged when any rate is more than twice the median of that rate over all classes of the build with at least 1,000 units. Classes with fewer than 1,000 units are reported and not flagged.

## Options left for the test trees to decide

These are pre-declared variants: each is computed alongside the frozen default at Gate 2 and reported, and none replaces the default on its result alone.

- **Shape of the midpoint crown draws** (`replicates.crown_distribution`): `exponential` (frozen default) against `log_uniform`. On the 262 Iberian genera with a TimeTree crown the exponential fits better (#145); a two-parameter beta fitted better still, with a median above the log midpoint.
- **The point crown of midpoint genera**: the log midpoint (frozen default) against the position the beta fit of #145 puts TimeTree's crowns at (0.57 of the log range). This would move the point tree and is reported as a variant only.
- **The stem floor** (`replicates.stem_floor`): on (frozen default) against off.

## The node of metric 5

One bare-metal node: Ubuntu 26.04 LTS, 96 AMD64 cores, 1,154 GiB of memory, 20.16 TB of storage. The cost of #150 is measured on this node or scaled to it, and the 14 days are wall time on it alone.

## Choices made when declaring

On 9 December 2026 Rutger Vos set the budget of metric 5 (14 days on the one node above) and accepted the ITS stand-in (Boletales) for now. A change of the stand-in is recorded here, dated, before metrics 2d and 2e are computed.

On 10 December 2026 the stand-in was amended, before metrics 2d and 2e were computed and before any ITS run. The general FASTA release has dynamic species hypotheses only (thresholds UNITE's curators set per clade, mostly 1.5%); species hypotheses at a fixed 1.0% threshold are in UNITE's QIIME release. The declaration named the 1.0% threshold by mistake. Rutger Vos chose the dynamic species hypotheses of the general release, which UNITE recommends: for Boletales, 2,437 species hypotheses, of which 445 have no genus in UNITE (these are not grafted on a genus). The order, the release and the purpose of the stand-in are unchanged.

On 18 December 2026 metric 3 was amended for the calibration groups of [#83](https://github.com/naturalis/timegraft/issues/83), after five of the six had been run (cand02, cand10, cand17, cand43, cand46; `data/calibration/results/spreads/` on the branch of [#215](https://github.com/naturalis/timegraft/pull/215)) and before cand49 was run. The backbone of one family has only three or four nodes that TimeTree dates, so a single group's share of held-out ages in the central 95% moves by about a third with each node and cannot pass or fail the band in any meaningful sense (72.5%, 100% and 96.3% for the three groups with held-out ages; cand43 and cand46 have none). Rutger Vos chose to run cand49 (Cucujiformia, 23 families) as well, and to judge metric 3 on the calibration groups **pooled**: all held-out ages of all groups together must lie between 85% and 98%, with each group's figure reported. The Iberian half of the metric is unchanged, and so is the consequence if it fails.
