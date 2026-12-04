# Polytomy comparison: what genus-level subtrees add (#135)

[#135](https://github.com/naturalis/timegraft/issues/135) asks what timegraft's genus-level subtrees add over simpler trees built from the same run, before anything is built for whole databases. The backbone (Open Tree of Life topology, TimeTree ages) is shared with megatree tools such as V.PhyloMaker and U.PhyloMaker (Jin and Qian 2019, 2022); what timegraft adds is the structure and the node ages inside each genus. The answer chooses the framing of the work at Gate 0 ([#141](https://github.com/naturalis/timegraft/issues/141), metric 3 of `data/gates/gate-0/GATE.md`).

All numbers are from the reference run, `../iberia-reference.tar.gz` ([#77](https://github.com/naturalis/timegraft/issues/77)). They replace the figures of the review of 21 November 2026 (genus crowns holding 10, 16, 28 and 37% of Faith's PD at 1, 2, 5 and 20 units per genus), which came from an uncommitted script on the run before the consistency layer.

| File | Contents |
| --- | --- |
| `baseline.py` | Builds the trees below from a run archive or output folder, draws the samples and writes everything in `results/` |
| `figure.py` | `results/figure.png` from the tables |
| `results/B0.tre.gz`, `B1.tre.gz`, `B1h.tre.gz` | The baseline trees (B2 is a set of 100 random trees, rebuilt from the seed; `--write-b2` writes them) |
| `results/crown_share.tsv` | Share of Faith's PD inside genus crowns, by units per genus and tree |
| `results/correlations.tsv` | Spearman's ρ between timegraft and each baseline, per sample design and metric (for B2 the mean over 100 trees and the 2.5 and 97.5% quantiles) |
| `results/within_genus.tsv`, `within_genus_summary.tsv` | The same within single genera with at least 50 units |
| `results/run.json` | Settings, counts, running time and the result of `--check` |

## The trees

All trees are built from the run's `backbone/backbone.tre` and its genus subtrees (`subtrees/shard_*.tsv`), and differ only inside genera:

| Tree | Inside each genus | Isolates |
| --- | --- | --- |
| B0 | one tip per genus, on its stem, carrying all the genus's units | the genus list alone |
| B1 | the genus's units as a star at timegraft's crown age | crown depth, no barcode structure |
| B1h | the units as a star at half the stem age | no crown age at all, as a megatree tool attaches a genus it knows nothing about (V.PhyloMaker's scenario 2 puts added species halfway along the genus's branch) |
| B2 | 100 random pure-birth topologies, scaled to timegraft's crown age | whether barcode structure beats chance |
| timegraft | the barcode subtree | the full method |

B1h is not in the issue's ladder. It was added because B1 borrows timegraft's crown ages, which are themselves partly barcode-based (TimeTree for 262 genera, the midpoint between the barcode minimum and the stem cap for 748), so B1 alone cannot say whether the crown age or the topology carries the signal.

Single-unit genera are a tip on their stem in every tree. The trees hold the 23,150 units of the 1,039 genus subtrees and 147 single-unit genera. The 1,774 other tips of `timegraft.tre` (units set aside by screening or as rate outliers, and units without a usable genus) are left out of the samples, because a genus-level tree has no place for them; how well they are placed is a question for grafting ([#159](https://github.com/naturalis/timegraft/issues/159)), not for this comparison.

`--check` confirms that the timegraft tree rebuilt this way gives the PD of `timegraft.tre` and that the vectorised metrics agree with `timegraft.diversity` (largest difference 1e-8). Ranks treat values within 1e-9 of the largest as tied, so that pairs which are mathematically tied (for instance two pairs sharing the same number of units on a star) are not split by rounding.

## Samples

Each tree is measured on the same samples, so the comparisons are paired:

- the three designs of gate version 3 ([#104](https://github.com/naturalis/timegraft/issues/104)), drawn exactly as `consistency/benchmark/benchlib.draw_designs` draws them, with seed 6 and 1,000 samples each: 150 units at random; 100 genera, one unit each; 100 genera, five units each;
- two more: 100 genera with two units each, and 100 genera with twenty units each (drawn from the 300 genera with at least 20 units);
- within single genera: for each of the 104 genera with at least 50 units, 100 samples of 10 of its units.

Alpha metrics (Faith's PD with the path to the root, as `timegraft.diversity` defines it, and MPD) use all samples of a design; pairwise metrics (unweighted UniFrac, weighted UniFrac with equal abundances, PhyloSor) use the first 200 (19,900 pairs; 50 samples within a genus). Samples are presence only. Unweighted UniFrac and PhyloSor are both functions of shared over total branch length, so they always rank pairs alike; both are reported because the issue asks for both.

![PD inside genus crowns, and rank correlations of Faith's PD and unweighted UniFrac with timegraft](results/figure.png)

## Results

### 1. PD inside genus crowns

Mean share of a sample's Faith's PD on edges inside genus crowns (100 genera per sample; `crown_share.tsv`):

| Units per genus | timegraft | B1 | B1h | B2 (mean of 100 trees) | Review, old run |
| --- | --- | --- | --- | --- | --- |
| 1 | 8.6% | 8.6% | 19.3% | 8.6% | 10% |
| 2 | 16.8% | 18.0% | 36.2% | 16.3% | 16% |
| 5 | 31.5% | 37.2% | 59.1% | 28.3% | 28% |
| 20 | 62.1% | 72.3% | 86.1% | 52.7% | 37% |

At one and two units per genus the review's figures hold. At twenty they do not: genus crowns hold 62% of PD, not 37%. The review's sampling is not recorded, so the difference cannot be traced in detail; here the twenty-unit design can only draw from the 300 genera with at least 20 units, which are larger and older than the average genus. Either way, once samples hold several congeners, most of their PD lies inside genus crowns, and how it is split depends on the tree: a star (B1) gives the most, random topologies (B2) the least, and timegraft lies in between. A star at half the stem age (B1h) puts far more PD inside crowns, because its "crowns" are older than timegraft's: the median timegraft crown age is about a quarter of the stem age (0.26).

### 2. Rank correlations with timegraft

Spearman's ρ of each metric between timegraft and the baseline, over the samples of a design (`correlations.tsv`; B2 is the mean over 100 trees, whose 95% range is never wider than 0.04):

| Design | Faith's PD B0 | B1 | B1h | B2 | Unweighted UniFrac B0 | B1 | B1h | B2 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 150 units at random | 0.993 | 0.999 | 0.979 | 0.999 | 0.987 | 0.997 | 0.951 | 0.995 |
| 100 genera × 1 | 1.000 | 1.000 | 1.000 | 1.000 | 0.997 | 1.000 | 0.983 | 0.999 |
| 100 genera × 2 | 0.993 | 0.998 | 0.979 | 0.995 | 0.995 | 0.999 | 0.973 | 0.998 |
| 100 genera × 5 | 0.938 | 0.990 | 0.900 | 0.982 | 0.983 | 0.994 | 0.931 | 0.994 |
| 100 genera × 20 | 0.650 | 0.963 | 0.666 | 0.923 | 0.901 | 0.972 | 0.862 | 0.974 |

- **Across samples of many genera, a star at the right crown age ranks samples as timegraft does.** B1 keeps ρ at 0.96 or more for Faith's PD and 0.97 or more for UniFrac in every design. Random topologies (B2) do no better than the star, and for PD slightly worse. For ranking samples that span many genera, the barcode topology inside genera adds almost nothing.
- **What does matter is the crown age.** Without one, trees fall away as samples gain congeners: B0 and B1h reach ρ of 0.65 and 0.67 for Faith's PD at twenty units per genus, 0.90 and 0.86 for UniFrac. timegraft's crown ages are from TimeTree or bounded by the barcodes, so barcodes contribute here, through the crown age rather than through the topology.
- **MPD is 1.000 for every baseline and design**, and weighted UniFrac 0.990 or more. With the root at 750 Ma, the distances between genera swamp anything within them, so these two metrics cannot tell the trees apart on samples that span the animal tree. PhyloSor gives exactly the ranks of unweighted UniFrac.
- **With one unit per genus**, Faith's PD and MPD are identical on all trees, as they must be on ultrametric trees: each unit's path from the stem down is the same length whatever lies inside the genus.

### 3. Within single genera

For the 104 genera with at least 50 units, samples of 10 units of one genus (`within_genus_summary.tsv`):

| Metric | B0, B1, B1h | B2: median ρ over genera (interquartile range) | B1: median ρ (range) |
| --- | --- | --- | --- |
| Faith's PD | the same for every sample: no ranking | 0.00 (−0.01 to 0.01) | none |
| MPD | the same for every sample: no ranking | 0.00 (−0.01 to 0.01) | none |
| Unweighted UniFrac, PhyloSor | | 0.38 (0.33 to 0.43) | 0.69 (0.40 to 0.90) |
| Weighted UniFrac | | 0.28 (0.23 to 0.33) | 0.65 (0.34 to 0.90) |

Within a genus the picture reverses. A polytomy gives every sample of the same size the same PD and MPD, and random topologies give a ranking unrelated to timegraft's: all of the signal comes from the barcode subtree. For UniFrac, a star still captures part of timegraft's ranking through the number of units two samples share (B1 beats B2 in all 104 genera), but the agreement is only partial (median ρ 0.69). Whether timegraft's within-genus signal is right, and not only different, needs independent trees ([#24](https://github.com/naturalis/timegraft/issues/24)) and is tested in [#159](https://github.com/naturalis/timegraft/issues/159).

## Recommendation for the framing (Gate 0, #141)

**What this comparison does not show.** It measures how far the genus trees differ from simpler trees, not whether they are right. Within genera all of the signal comes from the barcode subtrees, and a random tree's ranking would be unrelated to timegraft's whether timegraft is right or wrong. Accuracy is tested against independent trees in [#24](https://github.com/naturalis/timegraft/issues/24) and [#159](https://github.com/naturalis/timegraft/issues/159). The recommendation below is therefore conditional: points 1, 2 and 4 stand on this comparison alone; point 3 holds only if #159 shows the genus subtrees to be accurate enough. If they are not, the pitch narrows to crown ages and their intervals.

The comparison supports the expectation of the review, with a sharper reason. Pitch the work on **grafting, honest intervals and beta diversity within congener-rich groups**, not on alpha PD:

1. For Faith's PD across samples that span many genera, a polytomy tree at timegraft's crown ages ranks samples almost exactly as timegraft does (ρ ≥ 0.96). A claim that timegraft gives better alpha PD rankings would not survive a referee who builds B1.
2. The crown age is what separates a good genus-level tree from a poor one (B1 against B0 and B1h). That puts the weight on crown ages and their intervals: TimeTree where it exists, barcode bounds elsewhere, and PD reported over the range ([#36](https://github.com/naturalis/timegraft/issues/36), [#42](https://github.com/naturalis/timegraft/issues/42)). Crown ages and their intervals are part of what timegraft contributes, and a megatree tool does not have them.
3. Within genera rich in congeners, polytomies say nothing about PD or MPD, and random topologies nothing either; only the barcode subtree resolves them. That is where the case studies (metabarcoding of meiofauna and soil fungi, where samples hold many congeners) and grafting of new sequences belong, and where #159 must show accuracy.
4. Absolute PD values differ between the trees even where ranks agree: inside-crown shares of 32% (timegraft), 37% (star) and 28% (random) at five units per genus. Absolute PD and its interval are worth stating, but as a property of the release, not as the headline.

The framing itself is a decision for Gate 0, taken once #159 has reported, and is recorded in its `REPORT.md` when the gate is judged.

## Limits

- Samples are random draws from the run's units, not communities; real samples are clumped by habitat and taxon, which makes congeners more frequent than in the multi-genus designs here and the within-genus case more relevant.
- Samples span animals with a root at 750 Ma. Samples restricted to one phylum or class would weigh within-genus structure more for MPD and weighted UniFrac.
- Presence only: weighted UniFrac uses equal abundances, and MPD is not abundance-weighted.
- B1 and B2 use timegraft's own crown ages, and every tree its backbone; uncertainty in either is not part of this comparison (backbone draws are [#143](https://github.com/naturalis/timegraft/issues/143)).

## Rerunning

With timegraft installed (the `timegraft` conda environment), from the repository root:

```bash
python data/iberia/baseline/baseline.py data/iberia/iberia-reference.tar.gz data/iberia/baseline/results --check
python data/iberia/baseline/figure.py data/iberia/baseline/results
```

About an hour on 2 cores, most of it the 100 B2 trees (`--replicates` sets the number). The draws are seeded, so the numbers are reproduced exactly.
