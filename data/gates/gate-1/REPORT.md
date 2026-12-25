# Gate 1: report

Judgement of the metrics declared in [`GATE.md`](GATE.md) ([#147](https://github.com/naturalis/timegraft/issues/147)). Each metric is added here when the issue it rests on reports; the gate is judged when all of them are in.

## Summary

| # | Metric | Pass | Result | Judgement |
| --- | --- | --- | --- | --- |
| 1 | Release gate of the consistency layer, version 3 | every must metric of `results_108` passes again | as declared: 39 of 41 must metrics pass, 0 and 7a fail; as amended: 39 of 39 pass, 0 and 7a kept as diagnostics | **failed** under the protocol as declared; **passed** under the post hoc amendment of 25 December 2026 |
| 2a | Tree set of the Iberian run, R = 100, every source on: produced | all outputs written; every replicate assembles | 100 of 100 trees and backbones; 135,450 interval rows, all finite | **passed** |
| 2b | The same, reproducible from seeds | byte-identical `replicates/` | 403 of 403 files byte-identical between the runs with the same seed | **passed** |
| 2c | The same, point tree at the centre | (i) sources off: identical; (ii) crown sd 0.9 to 1.1, none beyond 4; (iii) backbone median ratio 0.95 to 1.05 | (i) all 100 trees equal the point tree, every interval collapses; (ii) sd of z 0.985, none beyond 4; (iii) median ratio 1.0136 over 784 nodes | **passed**, all three |
| 2d, 2e | ITS stand-in | | | deferred to the UNITE build (amendment of 22 December 2026) |
| 3 | Calibrated uncertainty | 85% to 98%, Iberian backbone and calibration groups pooled | Iberia 95.4%; groups pooled 91.3% | **passed**, with the limitations below |
| 4 | Method rule and ML trees | merged and documented | #148 (PR #200) and #149 (PR #195) merged; rule, thresholds and the ML size limit (`route.ml_max_sequences` 100) in `configuration.md` and the constants register | **passed** |
| 5 | Cost of one BOLD release on the node (#150) | at most 14 days on 1 node, after the fallbacks if needed | 0.4 days at the frozen settings (ML size limit 100, *R* = 100) | **passed**, no fallback applied |
| 6 | Per-class calibration and backbone dating free of test trees (#83, #118, #123) | merged, with no tree of the test set in their inputs, scripts or evidence | #83 (PR #215), #118 (PR #205) and #123 (PR #204) merged; none of their 137 files names a test tree; #118 and #123 changed no default | **passed** |
| 7 | Constants register | `tests/test_constants.py` passes at the frozen commit; no `next` names an open issue of #129 or #130 | the constants check passes at the frozen commit; the `next` pointers are #21, #152, #155 and #223, none of them a child of #129 or #130 | **passed**, to be confirmed at judgement |
| 8 | Test suite | passes | 644 passed, 2 skipped (lsd2 and R `ape` not installed on srv-0002), 0 failed | **passed** |
| 9 | Durations of the remaining phases | report | reported below | recorded |

**The gate, as it stands on 25 December 2026.** Every must metric of the COI decision passes: 1 (under the post hoc amendment of 25 December 2026; it failed as declared), 2a to 2c, 3, 4, 5, 6, 7 and 8. Metrics 2d and 2e are deferred, and metric 9 is recorded. Under the decision rule the gate is passed once this report is reviewed. Then `main` gets the two epic branches and the tag `gate-1` (`GATE.md`, "On passing").

The frozen commit is `2e98b4c` (head of `epic-130-sequence-handling` after #239). The runs used `7b24b81`, which differs from it only in `data/gates/gate-1/` (`git diff --name-only 2e98b4c 7b24b81`). The runs are set out in [`RUNBOOK.md`](RUNBOOK.md).

## On passing (25 December 2026)

The steps of `GATE.md`, "On passing", recorded after the tag; the tag was not moved to include this section.

1. **Merged.** The epic branches of #129 and #130 reached `main` through #242, as merge commit `87b6a8d3398c110c658aa72b6cd356a06d902daa`. Its tree differs from the frozen commit `2e98b4c` only in `data/gates/gate-1/` (`git diff --name-only 2e98b4c 87b6a8d`: 87 files, all in that folder). CI passed on it.
2. **Tagged.** The annotated tag `gate-1` (tag object `47f0a6fb41fac9e1bccb3d5fbe846244696f9d03`) points at `87b6a8d3398c110c658aa72b6cd356a06d902daa`. It was pushed from srv-0002 on 25 December 2026. The GitHub release of `gate-1` carries the frozen `config/config.yaml` and `docs/technical/constants.md`.
3. **The test set**, as it stands: the 33 trees with set `test` in `data/validation/split.tsv`, as fixed by Gate 0 and its amendments, unchanged by this gate.
4. **The metrics of Gate 2** are G2.1 to G2.4 in `GATE.md` ("The metrics of Gate 2"), unchanged by this gate, with the pre-declared variants listed there.

Anything changed in the settings after the tag is reported as a post hoc variant next to the frozen result, never in its place.

## Metrics

### 1. The release gate of the consistency layer (23 to 25 December 2026)

Run with `runs/run_metric1.sh` at frozen commit `2e98b4c` (run commit `8883fd9`). The evidence is in `evidence/metric1/`.

**Pass A** (online, untimed, 19:46 to 21:32 UTC on 23 December) is a fresh rebuild conditional on a frozen ChecklistBank cache, not a fully cold one.
- **The first attempt** (10:32 UTC) stopped on HTTP 503 from ChecklistBank's name matching. Its evidence is in `evidence/metric1/first_attempt/`.
- **The second attempt** started from the 136,233 Catalogue of Life entries of `start_cache4.json` (sha256 `a5a045c2…b556`), as amended in `RUNBOOK.md`. TimeTree, NCBI and everything else were asked afresh.
- **Merging:** 51 caches gave 147,569 answers, with no conflict. 11,204 TimeTree answers are fresh (6,184 `mrca`, 5,020 `taxon`). `fresh_cache.json.gz` has sha256 `99c7d086…10be`.
- **Live ChecklistBank questions:** 132, all NCBI lineages: 126 answered and 6 empty. The 6 still answer HTTP 200 with an empty result. No name match was needed beyond the cached ones.

**Pass B** (offline, timed, from 21:33 UTC on 23 December to 04:08 UTC on 25 December).
- **The two full runs:** neither made a request through the guard, and both caches were unchanged.
- **The rest:** the test suite passed (644 passed, 2 skipped), and every experiment build and all 14 downstream runs succeeded.
- **The verdict:** 39 of the 41 must metrics of `results_108` pass again.

| Metric | Reference (`results_108`) | This run | |
| --- | --- | --- | --- |
| 0, legacy settings reproduce main | identical | same clades; 204 of 779 node ages, 176 of 24,761 screening decisions and 4 of 312 TimeTree crowns differ | fails |
| 7a, wall time of the full run, 2 cores | 47.0 against 53.4 min (0.88) | 207.3 against 50.5 min (4.10) | fails |
| the other 39 must metrics, among them 1a to 1o, 4a and 4b, 5a to 5f, 6a to 6f, 7b to 7e, 8a and 8b | pass | pass | pass |

**Why 0 fails.** `legacy.yaml` switches off the consistency layer only. Three later changes it does not undo:
1. #210's record selection: of the 24,748 BINs in both runs, 9,154 have another representative; 134 drop out and 13 are new.
2. The query redesign of #208 and #210: 457 of 779 nodes send TimeTree other ids. The other 322 send none in either run.
3. TimeTree's own answers: 33 of 972 shared questions now answer differently, 7 of them with another age (5 have an age in only one of the caches). The other 26 differ only in the ids TimeTree found. The 4 changed crowns (*Mercuria*, *Onchidella*, *Physa*, *Unio*) were matched by hand to four of the 7. For example, the crown of *Physa* went from 64.0 to 78.4 Ma.

Of the 204 changed node ages, 40 switch between TimeTree dating and interpolation (24 to interpolation, 16 to TimeTree), 158 are interpolated in both runs, and 6 are dated by TimeTree in both. For 134 nodes neither the ids sent nor the TimeTree age changed, so their ages move through their neighbours or the records. That was not traced further.

These counts are from `evidence/metric1/metric0_causes/` (the script, its command and its output). The shares of the three causes were not measured: that would take runs with one change at a time.

**Why 7a fails.** The ML genus trees of #148 take nearly all the time of the frozen run. Metric 5 measured their cost at the scale that matters: 0.4 days for a BOLD release, against 14 allowed.

**Judgement.** There are two outcomes, and both are kept.
- **Under the protocol as declared, metric 1 failed:** 39 of 41 must metrics passed, and 0 and 7a failed against their original thresholds ("identical", and at most 1.5 times legacy). That result stands, and the gate is not said to have passed it.
- **Under the amendment of 25 December 2026 in `GATE.md`, metric 1 passes:** 39 of 39, with 0 and 7a kept as diagnostics. Rutger Vos chose the amendment after the result was known, so it is a post hoc change. The review on PR #236 (comment of 25 December 2026) gave a conditional GO for it.

**What "legacy" means in this run.** Metric 0 is retired as a historical reproduction requirement, so the comparator of the other metrics is no longer the pipeline of November (`e20fdf6`). It is a contemporary ablation: the frozen code with the consistency layer switched off by `legacy.yaml`. Every metric that compares with legacy is read that way, as what the layer adds to the current pipeline:
- error detection and repair, 1a to 1o;
- calibration residuals, 2a to 2c;
- implausible crowns, 3a to 3d;
- held-out ages, 4a and 4b;
- stability, 5a to 5f;
- diversity, 6c to 6f;
- operations, 7a and 7b;
- rooting, 8a to 8c.

None of them is a claim about the pipeline as it was. Where earlier reports (`results_108` and before) compared with `e20fdf6`, their legacy columns describe that pipeline, not this one.

**Limits of the audit of metric 0.** The three causes are counted, but their contributions to the 204 changed ages are not separated. Only the 4 changed TimeTree crowns are matched to TimeTree's 7 changed ages. The other changed node ages are not attributed to any one cause.

**Metric 7a and metric 5.** The slowdown is real: the frozen full run takes 4.1 times as long as the ablation on 2 cores. It is kept as a diagnostic because the ML genus trees that cause it are intended, and cost is judged against the absolute budget of metric 5. Metric 5 was measured on 18 December 2026, at the ML size limit of 100 and *R* = 100. That is before the record selection of #210 and the query redesign of #217 were merged, so it is qualified accordingly:
- **Consistent with it:** the tree sets of 23 December at the frozen commit took 43 min each on 96 cores with *R* = 100, against 0.97 h for the node run of metric 5. #210 only removes and shortens records.
- **Not re-measured:** the slice estimate itself, at the frozen commit.
- **A full-build cost check stays:** the BOLD build of #152 records its wall time per step, and the release report sets it against the budget of 14 days on the node. If it exceeds the budget, the fallbacks of metric 5 apply, as declared.

**Evidence.** `evidence/SHA256SUMS` lists the SHA-256 of every evidence file of metric 1 and of the tree sets, as committed. The two caches left out are listed with their checksums in `evidence/metric1/OMITTED.txt`, and they stay on srv-0002.

### 2a to 2c, 7 and 8. The tree-set runs (23 December 2026)

Run on srv-0002 (96 cores) with `runs/run_gate1.sh iberia` at the commits above, in 2 h 15 min, with every step exiting 0. The toy step before it passed 2a, 2b and 2c (i). The evidence is in `evidence/treesets/`: status, verdicts, provenance, effective configurations and environment. The tree sets themselves (about 1.5 GB) stay on the node.

| Step | Started (UTC) | Wall time |
| --- | --- | --- |
| Metric 8, the full test suite | 07:30:54 | 2 min 38 s |
| Metric 7, the constants check | 07:33:32 | 1 s |
| Tree set a, R = 100, every source on | 07:33:33 | 43 min |
| Tree set b, the same seed | 08:16:52 | 43 min |
| Tree set with every source off | 09:00:16 | 42 min |
| Checks of 2a to 2c | 09:42:35 | 3 min |

Peak memory was about 10 GB per tree set.

- **2a:** every part is present and non-empty, the replicates are exactly 1 to 100, and all 135,450 interval rows are finite.
- **2b:** all 403 files under `replicates/` are byte-identical between the two runs, with the deterministic gzip headers of #237.
- **2c (i):** with every source off, all 100 trees equal `grafted.tre`, all 135,450 intervals collapse to the point value, and each of the 300 samples has its PD point.
- **2c (ii):** the standard deviation of the crown-age z values is 0.985 (allowed 0.9 to 1.1), and none is beyond 4. 1,032 of 1,036 genera were drawn. The worst genus is *Eluma* (z = -3.23), and 3 genera lie beyond 3.
- **2c (iii):** the median of the per-node median ratios, replicate to point, is 1.0136 (allowed 0.95 to 1.05) over 784 nodes, with quartiles 0.9683 and 1.0686.

Inputs (SHA-256):
- Start cache `api_cache.json`: `a5a045c2…b556`. It was unchanged after the runs, so they asked nothing new.
- `records.tsv`: `3f959b68…6674`.
- `samples.tsv`: `7cd22f07…52da`.
- OpenTree 16.1: `annotations.json` `d3cbcc4c…f602` and `labelled_supertree.tre` `81f424eb…629b`.
- OTT 3.7.3 `taxonomy.tsv`: `b852611c…9389`.

Tools: MAFFT 7.526, VSEARCH 2.32.0, Snakemake 9.27.2 and IQ-TREE 3.1.4.

**Metric 7, the pointers.**
- #21 and #223 belong to neither epic.
- #152 (BOLD at scale) and #155 (UNITE at scale) are children of epic #131 (E3), the production builds that follow the gate. #130's body mentions them only as later work.
- #155 holds ITS-only settings, which the amendment of 22 December 2026 leaves untested by this gate.

### 4. Method rule and ML trees (#148, #149)

**Passed.**
- **Merged:** #149 (ML genus trees with model selection and bootstrap trees, PR #195) and #148 (the method rule `tree: auto`, PR #200).
- **Documented:** `docs/technical/configuration.md` describes the rule, its thresholds (`route.max_gap_cells`, `route.max_frame_breaking`, `route.max_divergence`, `route.kmer_k`) and the size above which a genus gets no ML tree (`route.ml_max_sequences`, 100). The constants register (`docs/technical/constants.yaml`, `markers.coi.route.*`) holds the same values with their origin and basis.
- **The consequence is not needed:** the BOLD build uses the method rule as declared, with ML trees up to 100 sequences.

### 6. Per-class calibration and backbone dating free of test trees (#83, #118, #123)

**Passed.** The test set is the 33 trees with set `test` in `data/validation/split.tsv` (Gate 0 and its amendments). No file of the three merged PRs names one of them, as checked at the frozen commit `2e98b4c` on 25 December 2026 by a word-bounded search for each id:
- **#83, PR #215, 77 files:** the per-class settings (Insecta `saturation` 0.133 and `saturation_cap` 0.965) were chosen on the calibration groups cand02, cand10, cand17, cand43, cand46 and cand49 only. The checked thresholds were kept.
- **#118, PR #205, 12 files:** it merged `backbone_build.reference.mode: off` as the default, so it chose no setting.
- **#123, PR #204, 48 files:** the node check stays `report`, the default before the issue. The modes it tested are experimental and were scored on the Iberian reference run only (`results_204`), which the rule above does not count as a test tree.

The consequence (revert a setting chosen with a test tree) is not needed.

### 9. Durations of the remaining phases (roadmap)

Recorded on 25 December 2026, against the plan agreed on 22 December 2026 (GitHub milestone for 15 January 2027):
- **Gate 1:** judged at the end of December. The roadmap had it in mid-January.
- **Phase 3, the BOLD build (#152) and its quality report (#153):** the first half of January. A research preview of the COI tree set, with subtree and PD tooling (#163, #65), is due by 15 January 2027, with the rest of January as contingency. Metric 5 puts the build at 0.4 days on the node, plus about a day of TimeTree and ChecklistBank queries with an empty cache. Its own cost is checked against the 14 days (metric 1, above).
- **ITS:** the UNITE tree set (#155) and metrics 2d and 2e come after the first BOLD release (amendment of 22 December 2026).
- **Later:** packaging, a public release and the validation of phase 4 come after April 2027.
- **Metric 5 of Gate 0, the licences (#140):** still pending, until TimeTree answers or 31 January 2027. Nothing with TimeTree-derived ages is released before then.

### 5. Cost of a release (#150)

Judged on 18 December 2026, from two runs on the node of `GATE.md` (srv-0002: 96 cores; `free -g` reports 1,133 GiB):

- **The node run** (`data/compute/results/`, `run_node.sh`): the Iberian reference data, 23,143 units in 1,186 genera, at the frozen settings with 100 replicates and every source of uncertainty on, in 0.97 h and 10.0 GB at peak; and the largest genera of BOLD built directly, the largest being *Megaselia* (3,457 BINs, K2P and BioNJ, 167 s, 1.1 GB).
- **The scaling slice** (`data/compute/results/slice/`, `run_slice.sh`): 176,150 units in 21,796 whole genera drawn at random from the BOLD package of 30 October 2026, with 20 replicates. It measures how the steps that run as one job grow with the size of the data (`scaling.tsv`): `place_units` with exponent 1.28 (re-timed with the leaf index of [#211](https://github.com/naturalis/timegraft/issues/211) on 18 December 2026; 1.38 with the earlier code), `screen_units` 1.28, `treeset_diversity` 0.68 per replicate. Peak memory of any single process on the slice: 3.6 GB (`memory.tsv`); scaled linearly to a release, about 12 GiB for `treeset_diversity` and 7 GiB for `place_units` (`scaling.tsv`; placement's memory was measured with the code before #211 and not again since, so it is an upper bound), far below the node's memory.

**The release predicted** (`slice/as-is/estimate.md`): 592,662 units in 62,938 genera, genus subtrees predicted genus by genus and the single-job steps with the slice's exponents.

| ML size limit | Replicates | Job hours | Days on the node |
| --- | --- | --- | --- |
| **100** | **100** | **229** | **0.4** |
| 0 (no ML trees) | 100 | 93 | 0.3 |
| 0 (no ML trees) | 50 | 87 | 0.2 |

Every combination of the gate's fallbacks fits as well, so **none is applied**: `route.ml_max_sequences` stays at 100 and *R* at 100, which is what metrics 2a to 2e use. Storage of a release with its tree set: about 14 GB. Cost per 10,000 units at the reference run's mix of genus sizes, by route and with and without replicates, is in `data/compute/results/estimate.md`.

**What the 0.4 days rest on.**

- **Placement is no longer a concern.** With the code that scanned the tree for every unit, `place_units` came to 20.3 h of a 1.2-day release. [#211](https://github.com/naturalis/timegraft/issues/211) (PR [#212](https://github.com/naturalis/timegraft/pull/212)) replaced the scan with an index of the leaves, with identical output. Re-timed on both runs: 828 s to 8 s on the reference data, 13,648 s to 105 s on the slice, and about 8 minutes predicted for a release.
- **The longest step is now the tree-set diversity, and it needs no sharding to fit.** It was expected to grow quadratically and dominate (#150, comment of 17 December 2026); it grows sublinearly and comes to 4.1 h and about 12 GiB as one job, followed by the genus subtrees (2.2 h) and screening (1.1 h). Sharded by replicate ([#152](https://github.com/naturalis/timegraft/issues/152)) the release would take 0.2 days instead of 0.4 (`slice/sharded/estimate.md`). The verdict does not depend on it.
- **Not included: the backbone's queries with an empty cache.** On the slice, `build_backbone` spent 8.5 h asking TimeTree and ChecklistBank about 21,796 genera, nearly all new to the cache; a release has about three times as many genera, so roughly a day more, once per cache, and spent waiting on the two services rather than on the node. With an empty cache this is now the largest part of a release; even so, it takes under 2 days.
- **Not included either:** the record filters of [#210](https://github.com/naturalis/timegraft/issues/210), which only remove records and so can only lower the cost; and ITS, whose cost is measured with [#201](https://github.com/naturalis/timegraft/issues/201).

### 3. Calibrated uncertainty (#145, #83)

To be judged at the frozen commit. Evidence: `data/calibration/README.md`, section "Rerun on the final Gate 1 settings", and `data/calibration/results/spreads_gate1/`. Limitations to state with the verdict, as agreed in the review of #233:

- The pass on the calibration groups rests on cand49 (Cucujiformia), which holds 96% of the held-out ages. The five small groups together come to 82.1%, over 14 nodes.
- The 6,440 held-out ages are repeated predictions of 322 distinct nodes over random halves, not independent observations.
- The pooled criterion was adopted on 18 December 2026, after five groups had been run and before cand49 was run (`GATE.md`).

The same limitations go into the description of the research preview.
