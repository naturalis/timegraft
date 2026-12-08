# Phylogenetic diversity with intervals across a tree set (December 2026)

A tree set holds many trees, each one draw from the uncertainty that the single (point) tree collapses to one value ([#129](https://github.com/naturalis/timegraft/issues/129)). [#146](https://github.com/naturalis/timegraft/issues/146) computes diversity on every tree of a set and reports it with intervals. This page asks, on the Iberian reference run: how wide are the intervals of Faith's PD, how often does the order of two samples hold, and which source of uncertainty matters for which kind of sample. Scripts and the per-replicate values are in [`data/iberia/consistency/tree-sets`](../../../data/iberia/consistency/README.md#tree-sets-diversity-across-a-tree-set-146).

In short: the PD of a sample of 100 to 150 units is known to within about ±7% (95% interval), and about half of all pairs of such samples keep their order in PD in 95% of the trees. TimeTree's ages dominate that uncertainty for samples of many genera with one unit each, as the review of the plan expected; for samples of few genera with several units each, the rate of COI matters as much as TimeTree, and crown ages add a tenth. Resolving the polytomies of the Open Tree of Life lowers PD by 4% to 10% against the point tree, which leaves every polytomy unresolved and so gives the highest PD a resolution can.

## How it was run

The reference run (`data/iberia/iberia-reference.tar.gz`) was rebuilt as a tree set of 50 replicates for each configuration below, in memory, as the workflow's replicate steps build one: replicate backbones from `backbone/node_ages.tsv`, the genus subtrees redrawn from the point shards, grafted, and the 1,774 units the point run placed after grafting placed again on every replicate tree (#146). The spreads are those calibrated in [#145](https://github.com/naturalis/timegraft/issues/145).

The samples are the three PD designs of the gate (metric 6a, seed 6), 100 samples each, drawn from the units of the final tree: 150 units at random; 100 genera with one unit each; 100 genera with five units each. They are not real samples: they stand for a sample dominated by many distantly related lineages, and one dominated by congeners.

Two things could not be drawn here, as the reference archive predates them: genus roots (`genus_roots`, which needs the root alternatives written since [#144](https://github.com/naturalis/timegraft/issues/144)), and the exact screened representatives the point placement used. A unit placed on its genus's stem is placed again on the stem of the units of its genus's subtree; that reproduces the point tree for all but 56 of the 1,774 placed units.

## Intervals, rank stability and stems

Per configuration and design: the width of each sample's 95% interval of PD relative to its median (median over the 100 samples, 90th percentile in brackets); the median PD across the replicates over the point PD; the share of the 4,950 pairs of samples of a design whose order in PD holds in at least 95% of the replicates; and the number of genera per replicate whose stem is younger than its crown's lower bound allows (lower bound over 0.9, the most a crown may be of its stem).

| Sources | Design | 95% interval / median | median / point | Pairs ordered | Stems squeezed |
| --- | --- | --- | --- | --- | --- |
| `backbone_timetree` | 150 at random | 13.5% (14.9%) | 1.037 | 64% | 8 |
| | 100 genera × 1 | 12.2% (13.6%) | 1.041 | 62% | 8 |
| | 100 genera × 5 | 11.4% (13.4%) | 1.030 | 54% | 8 |
| `backbone_interpolation` | 150 at random | 4.5% (5.7%) | 1.003 | 83% | 6 |
| | 100 genera × 1 | 3.3% (4.7%) | 1.001 | 83% | 6 |
| | 100 genera × 5 | 3.8% (5.0%) | 1.002 | 78% | 6 |
| `backbone_polytomies` | 150 at random | 3.7% (5.0%) | 0.926 | 74% | 62 |
| | 100 genera × 1 | 3.2% (4.1%) | 0.955 | 80% | 62 |
| | 100 genera × 5 | 3.7% (5.2%) | 0.905 | 70% | 62 |
| `genus_crowns` | 150 at random | 1.3% (1.8%) | 1.003 | 91% | 3 |
| | 100 genera × 1 | 0.0% | 1.000 | 100% | 3 |
| | 100 genera × 5 | 6.0% (7.4%) | 1.031 | 56% | 3 |
| `genus_rate` | 150 at random | 0.9% (1.3%) | 1.000 | 98% | 3 |
| | 100 genera × 1 | 0.0% | 1.000 | 100% | 3 |
| | 100 genera × 5 | 10.5% (12.1%) | 1.001 | 91% | 3 |
| `placement_stems` | 150 at random | 0.0% (0.4%) | 1.000 | 99% | 3 |
| | 100 genera × 5 | 1.5% (2.2%) | 1.000 | 88% | 3 |
| all backbone sources | 150 at random | 14.4% (16.1%) | 0.956 | 54% | 77 |
| | 100 genera × 1 | 12.5% (14.6%) | 0.991 | 55% | 77 |
| | 100 genera × 5 | 12.8% (14.9%) | 0.929 | 41% | 77 |
| the same, stem floor | 150 at random | 14.1% (15.7%) | 0.968 | 54% | 0 |
| | 100 genera × 1 | 12.5% (14.5%) | 0.994 | 56% | 0 |
| | 100 genera × 5 | 12.4% (14.1%) | 0.945 | 41% | 0 |
| all sources | 150 at random | 14.1% (15.9%) | 0.957 | 54% | 77 |
| | 100 genera × 1 | 12.5% (14.6%) | 0.991 | 55% | 77 |
| | 100 genera × 5 | 16.9% (19.4%) | 0.944 | 33% | 77 |
| **all sources, stem floor (the defaults)** | 150 at random | **13.8%** (15.7%) | 0.971 | **53%** | 0 |
| | 100 genera × 1 | **12.5%** (14.5%) | 0.994 | **56%** | 0 |
| | 100 genera × 5 | **16.9%** (19.3%) | 0.961 | **33%** | 0 |

(The 3 squeezed stems with only genus sources on are in the point tree itself: genera whose crown comes from the literature table. Crown and rate draws do not reach a sample of one unit per genus at all: the path from such a unit to the root runs through its genus's stem, whatever the crown.)

## Which source matters for which sample

The variance of log PD with each source on alone, as a share of their sum (the median over the samples of a design):

| Design | TimeTree ages | Interpolated ages | Polytomies | Crown ages | Rate of COI | Stem positions |
| --- | --- | --- | --- | --- | --- | --- |
| 150 units at random | 84% | 8% | 6% | 1% | 0% | 0% |
| 100 genera, one unit each | 88% | 7% | 6% | 0% | 0% | 0% |
| 100 genera, five units each | 41% | 4% | 4% | 10% | 41% | 1% |

The review of the plan expected backbone ages to dominate for samples with few units per genus and crown ages for congener-rich samples. The first holds: for samples spread over many genera, nearly all the uncertainty in PD is TimeTree's, and work on the backbone (more TimeTree studies, better calibrations) is where it pays. The second holds only in part: for congener-rich samples, the rate of COI, which moves every barcode age at once, matters as much as TimeTree, and the crowns' ranges given the rate add a tenth. The rate is one number shared by all genera in a replicate, so it does not reorder samples much (91% of pairs keep their order with it alone): it moves all congener-rich samples together.

## What this changes

**Polytomies.** Resolving them lowers PD by 4% to 10% in the median, and more for samples of congeners in large polytomies. This is not a bias of the draws but of the point tree: a polytomy gives each lineage below it its own path from the polytomy, which is the most PD any resolution can give. Any binary tree consistent with the Open Tree of Life has less. The point PD of samples whose genera sit in large polytomies is therefore an upper bound, and the tree set's median the better estimate; this is worth stating wherever point PD is reported.

**TimeTree's ages** raise the median PD by 3% to 4% against the point tree, although each age is drawn around its point value: PD is a sum of branch lengths, and a sum of log-normal draws has a higher median than the sum of their medians. Combined with the polytomies, the median PD with all sources on lies up to 4% below the point tree.

**The stem floor.** A drawn backbone can give a genus a stem younger than its barcodes allow its crown to be (stems squeezed above: 77 genera per replicate with all backbone sources, 62 of them from the polytomy resolutions). Its crown is then squeezed between its barcode age and 0.9 of that stem. #145 left open whether the backbone draws should keep every stem at least the crown's lower bound over 0.9. Measured both ways, the floor removes every squeezed stem, changes the width of the PD intervals by at most 0.4 percentage points and their rank stability by at most one, and lessens the drop of the polytomies by 1 to 2 points. It costs a dependency: the backbone draws now wait for the genus step's provenance. It is on by default (`replicates.stem_floor: true`).

**Reporting.** At ±7%, differences in PD of less than about 10% between two samples of this size should not be reported as real without the tree set: only half of the pairs of random samples of the same design keep their order across the trees, and a third of the congener-rich ones.
