# Gate 1: report

Judgement of the metrics declared in [`GATE.md`](GATE.md) ([#147](https://github.com/naturalis/timegraft/issues/147)). Each metric is added here when the issue it rests on reports; the gate is judged when all of them are in.

## Summary

| # | Metric | Pass | Result | Judgement |
| --- | --- | --- | --- | --- |
| 1 | Release gate of the consistency layer, version 3 | every must metric of `results_108` passes again | | not judged yet |
| 2a | Tree set of the Iberian run, R = 100, every source on: produced | all outputs written; every replicate assembles | | not judged yet |
| 2b | The same, reproducible from seeds | byte-identical `replicates/` | | not judged yet |
| 2c | The same, point tree at the centre | (i) sources off: identical; (ii) crown sd 0.9 to 1.1, none beyond 4; (iii) backbone median ratio 0.95 to 1.05 | | not judged yet |
| 2d, 2e | ITS stand-in | | | deferred to the UNITE build (amendment of 22 December 2026) |
| 3 | Calibrated uncertainty | 85% to 98%, Iberian backbone and calibration groups pooled | Iberia 95.4%; groups pooled 91.3% | to be recorded (evidence merged in #233) |
| 4 | Method rule and ML trees | merged and documented | | not judged yet |
| 5 | Cost of one BOLD release on the node (#150) | at most 14 days on 1 node, after the fallbacks if needed | 0.4 days at the frozen settings (ML size limit 100, *R* = 100) | **passed**, no fallback applied |
| 6 | Per-class calibration and backbone dating free of test trees (#83, #118, #123) | merged, with no tree of the test set in their inputs, scripts or evidence | | not judged yet. If it fails, the setting goes back to its value before the issue, which is reported as a post hoc variant |
| 7 | Constants register | `tests/test_constants.py` passes at the frozen commit; no `next` names an open issue of #129 or #130 | | not judged yet. The register was tidied in #232, and the remaining pointers are #21, #152, #155 and #223, all outside #129 and #130; that is audited again at judgement |
| 8 | Test suite | passes | | not judged yet |
| 9 | Durations of the remaining phases | report | | not judged yet |

The frozen commit: to be named here. The runs are set out in [`RUNBOOK.md`](RUNBOOK.md).

## Metrics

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
