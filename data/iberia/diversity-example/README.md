# Diversity measures on the Iberian run: an example

The measures asked for in [#65](https://github.com/naturalis/timegraft/issues/65) (Faith's PD, MPD, VPD, UniFrac, Rao's quadratic entropy and Dnn), each with an interval over the replicates of a tree set, on samples that were not part of the run. It shows how to get and read them. It is not a study of these faunas.

**Samples.** Six countries; a sample is the BINs of Amphipoda recorded in that country in `data/iberia/records.tsv.gz`, each counted once. The records are those of genera that occur in western Iberia, from anywhere in the world, so a sample is **not the amphipod fauna of a country**, only the part of it in those genera that has been barcoded. Sequencing effort differs between the countries. The countries were chosen before any measure was computed, for their contrast between BINs and genera.

**Trees.** Tree set A of [Gate 1](../../gates/gate-1/REPORT.md): the Iberian configuration at the frozen settings (commit `2e98b4c`), with 100 replicates. The archived reference run (`../iberia-reference.tar.gz`) has no replicates, so it can give no intervals.

## Results

Median and 95% interval over the 100 replicates. Everything is in millions of years, except VPD, which is in their square.

| Sample | BINs in the tree | Genera | Faith's PD | MPD | VPD (× 1,000) |
| --- | --- | --- | --- | --- | --- |
| Portugal | 65 | 33 | 4,733 (3,055 to 6,760) | 454 (210 to 708) | 23 (3 to 72) |
| Spain | 103 | 31 | 5,389 (3,763 to 6,941) | 413 (202 to 617) | 33 (4 to 93) |
| France | 237 | 11 | 5,388 (4,060 to 8,080) | 220 (122 to 330) | 37 (6 to 102) |
| Italy | 245 | 19 | 6,085 (4,597 to 9,113) | 217 (120 to 313) | 49 (9 to 117) |
| Slovenia | 159 | 3 | 2,610 (2,292 to 4,842) | 94 (57 to 136) | 16 (3 to 51) |
| Norway | 65 | 21 | 4,295 (2,910 to 6,425) | 444 (195 to 659) | 36 (5 to 104) |

The other measures, and the values on the point tree, are in `results/summary.tsv`.

- **More BINs is not more PD.** Slovenia has 159 BINs in 3 genera, 145 of them *Niphargus*. Norway has 65 BINs in 21 genera, and more PD in 90% of the replicates (`results/pd_ranks.tsv`).
- **Compare samples replicate by replicate.** The PD intervals of Norway and Slovenia overlap widely, and still one is larger in 90 of 100 trees, because both move with the same tree. Where the shares are near one half, as for France and Spain (45 against 55), the trees do not say which has more.
- **MPD orders the samples differently from PD.** Italy has the highest median PD and the second lowest median MPD: many BINs, most of them in one genus.
- **Between samples.** Portugal and Spain are the most alike by unweighted UniFrac (0.58, 0.48 to 0.64) and Slovenia the furthest from every other (medians 0.83 to 0.88).

## What to keep in mind

- **The intervals are those of the trees**: ages, branch lengths and placement as the replicates vary them. They say nothing on how well a country was sampled.
- **One genus carries much of this.** In the reference run TimeTree dates the stem of *Niphargus* at 23 Ma, far below its published crown age of 87 Ma, which is therefore cut to fit ([limitations](../../../docs/science/limitations.md)). An older *Niphargus* would raise PD and MPD of Slovenia, Italy and France, and Norway might then no longer exceed Slovenia; this was not computed. The replicates vary around the calibration used, not between it and the published age, so the intervals do not show this.
- **The point tree is not the middle of the replicates.** Its MPD is below their median in all six samples (France 153 against 219), always within the interval. Read the median and the interval.
- The samples are presence only, so `mpd_abundance` equals `mpd`. Weighted UniFrac, Rao's measures and weighted Dnn give every BIN of a sample the same weight.
- Six BINs are not in the tree (Italy 2, Spain 2, France 1, Portugal 1; `results/coverage.tsv`).

## Making it again

From the root of a checkout, with `ape` for R:

```bash
bash data/iberia/diversity-example/run.sh results/gate1_treeset_a results/iberia_diversity \
    config/config.yaml config/iberia.yaml data/gates/gate-1/runs/treeset_a.yaml
```

The first argument is the output folder of the tree set, which is only read; the [runbook of Gate 1](../../gates/gate-1/RUNBOOK.md) says how it is made. It took 3 min 14 s on one core on 29 December 2026, with the scripts at commit `2f2790d`. `SAMPLE_OPTIONS="--order Decapoda --countries Portugal Spain"` takes other samples.

| File | Content |
| --- | --- |
| `make_samples.py` | Makes the samples from the records |
| `run.sh` | Runs `timegraft.sample_pd` and `examples/sample_diversity.R` and makes the summary |
| `summary.py` | Puts all measures in one table |
| `results/summary.tsv` | Per measure and sample (or pair): value on the point tree, median, 95% interval, number of replicates; and the BINs and genera per sample |
| `results/pd_ranks.tsv` | Per pair of samples, the share of replicates in which each has more PD |
| `results/coverage.tsv` | Per sample, how many BINs are in the tree |

The dated trees and the ages stay on the server. The licences are those of [the folder above](../README.md).
