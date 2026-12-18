# Gate 1: report

Judgement of the metrics declared in [`GATE.md`](GATE.md) ([#147](https://github.com/naturalis/timegraft/issues/147)). Each metric is added here when the issue it rests on reports; the gate is judged when all of them are in.

## Summary

| # | Metric | Pass | Result | Judgement |
| --- | --- | --- | --- | --- |
| 5 | Cost of one BOLD release on the node (#150) | at most 14 days on 1 node, after the fallbacks if needed | 1.2 days at the frozen settings (ML size limit 100, *R* = 100) | **passed**, no fallback applied |

Metrics 1 to 4 and 6 to 9 are not judged yet.

## Metrics

### 5. Cost of a release (#150)

Judged on 18 December 2026, from two runs on the node of `GATE.md` (srv-0002: 96 cores; `free -g` reports 1,133 GiB):

- **The node run** (`data/compute/results/`, `run_node.sh`): the Iberian reference data, 23,143 units in 1,186 genera, at the frozen settings with 100 replicates and every source of uncertainty on, in 0.97 h and 10.0 GB at peak; and the largest genera of BOLD built directly, the largest being *Megaselia* (3,457 BINs, K2P and BioNJ, 167 s, 1.1 GB).
- **The scaling slice** (`data/compute/results/slice/`, `run_slice.sh`): 176,150 units in 21,796 whole genera drawn at random from the BOLD package of 30 October 2026, with 20 replicates. It measures how the steps that run as one job grow with the size of the data (`scaling.tsv`): `place_units` with exponent 1.38, `screen_units` 1.28, `treeset_diversity` 0.68 per replicate. Peak memory of any single process on the slice: 3.6 GB (`memory.tsv`); scaled linearly to a release, about 12 GiB for `treeset_diversity` and 7 GiB for `place_units` (`scaling.tsv`), far below the node's memory.

**The release predicted** (`slice/as-is/estimate.md`): 592,662 units in 62,938 genera, genus subtrees predicted genus by genus and the single-job steps with the slice's exponents.

| ML size limit | Replicates | Job hours | Days on the node |
| --- | --- | --- | --- |
| **100** | **100** | **250** | **1.2** |
| 0 (no ML trees) | 100 | 114 | 1.1 |
| 0 (no ML trees) | 50 | 107 | 1.0 |

Every combination of the gate's fallbacks fits as well, so **none is applied**: `route.ml_max_sequences` stays at 100 and *R* at 100, which is what metrics 2a to 2e use. Storage of a release with its tree set: about 14 GB. Cost per 10,000 units at the reference run's mix of genus sizes, by route and with and without replicates, is in `data/compute/results/estimate.md`.

**What the 1.2 days rest on.**

- **Placement is the longest step**, 20.3 h of the 1.2 days as one job. That is an upper bound: the slice ran with the placement code that scanned the tree for every unit. [#211](https://github.com/naturalis/timegraft/issues/211) (PR [#212](https://github.com/naturalis/timegraft/pull/212)) replaces the scan with an index of the leaves, which cut `place_units` on the Iberian reference data from 776 s to 17 s with identical output. Its exponent is measured again on the slice there.
- **The tree-set diversity needs no sharding to fit.** It was expected to grow quadratically and dominate (#150, comment of 17 December 2026); it grows sublinearly and comes to 4.1 h and about 12 GiB as one job. Sharded by replicate ([#152](https://github.com/naturalis/timegraft/issues/152)) it would save 0.2 days (`slice/sharded/estimate.md`). The verdict does not depend on it.
- **Not included: the backbone's queries with an empty cache.** On the slice, `build_backbone` spent 8.5 h asking TimeTree and ChecklistBank about 21,796 genera, nearly all new to the cache; a release has about three times as many genera, so roughly a day more, once per cache, and spent waiting on the two services rather than on the node. With it the release still takes under 3 days.
- **Not included either:** the record filters of [#210](https://github.com/naturalis/timegraft/issues/210), which only remove records and so can only lower the cost; and ITS, whose cost is measured with [#201](https://github.com/naturalis/timegraft/issues/201).
