# When the COI preview is fit for the first case study

Section C of [#265](https://github.com/naturalis/timegraft/issues/265) asks whether two known weaknesses of the backbone matter for the genera and samples of the first case study: stems that are too old at unresolved nodes ([#199](https://github.com/naturalis/timegraft/issues/199)) and genera forced into one clade ([#151](https://github.com/naturalis/timegraft/issues/151)). This page fixes the numbers that decide. Rutger Vos chose them on 27 December 2026, before anyone had run the check on the case study's genus list or seen its samples.

The numbers judge whether the preview is fit for exploratory use. They are no gate criteria, change nothing in a `GATE.md`, and say nothing about whether the tree is accurate.

## What counts as affected

A genus is affected if [`timegraft.genera_check`](../technical/running.md#known-weaknesses-in-a-list-of-genera) finds one of these:

- its stem starts at an unresolved backbone node, and taxonomy would group it with closer relatives there (`on_polytomy` with a taxon in `would_group`);
- a published phylogeny separates its sampled species (`not_one_clade`).

This is the row `candidates for Gate 1b` of `summary.tsv`. The wider share, the row `exposed`, also counts genera at unresolved nodes that taxonomy cannot group. It is always reported next to the narrower one, and decides nothing.

## Step 1: the genus list, before the handover

The share is that of BINs in affected genera, among the grafted BINs of the genera in the list (`bins_share`). BINs placed on the finished tree are not in it.

| Share of BINs | Provisional outcome |
| --- | --- |
| Up to 10% | GO |
| Over 10%, up to 33% | Conditional GO: every analysis is also shown without the affected genera |
| Over 33% | NO-GO for interpretation: Gate 1b ([#257](https://github.com/naturalis/timegraft/issues/257)) comes first |

The outcome is provisional, because a list says nothing about patterns between samples.

## Step 2: the samples, once they are in

Each measure is judged by itself, on the medians over the 100 replicates and not on the main tree: Faith's PD, MPD, unweighted UniFrac and weighted UniFrac.

| Test | Passes if |
| --- | --- |
| Minor: share of affected taxa | the median at every position is at most 10% of ASVs, of reads and of PD, and no sample is above 25% |
| Minor: difference between positions | the medians of the positions are at most 5 percentage points apart |
| Robust: against chance | without the affected genera, the rank correlation with the full result is at least the 5th percentile of 200 random removals |
| Robust: main comparison | without the affected genera, it has the same direction as with all taxa in at least 95% of the replicates. This is one test, on MPD, and counts for every measure |
| Enough left | at least 50% of the ASVs and 50% of the reads in the tree remain, in at least 3 replicates at each of at least 4 positions |

Each random removal takes out as many genera as are affected, with their number of ASVs within 20% of that of the affected genera.

**The main comparison** is that of MPD between the positions upstream of the farm and those below it: the median over the samples below minus the median over the samples upstream. The [case-study plan](case-studies.md) expects phylogenetic clustering below the farm, so a lower MPD there. The test asks whether the sign of this difference survives, not whether the difference is significant.

| Outcome per measure | When | What follows |
| --- | --- | --- |
| GO | both minor tests pass, or both robust tests pass | use all taxa, and state the limits |
| Conditional GO | neither pair passes, but enough is left | interpret only the results without the affected genera |
| NO-GO | neither pair passes, and too little is left | Gate 1b comes first |

## What had been seen when these were chosen

- **The archived Iberian run.** It shares 498 genera with the list of 1,834 names. In it, 5.9% of the BINs would be regrouped (#199), 5.4% are in genera that would be split (#151), and at least about 37% hang from unresolved nodes. So step 1 is not blind, and the choice between the narrower and the wider share was made knowing that the wider one would very likely give a NO-GO.
- **All genera of the BOLD build together** ([#152](https://github.com/naturalis/timegraft/issues/152)). At unresolved nodes the median replicate stem is 0.29 of the one in the main tree, and the median genus crown 0.51; at resolved nodes 1.05 and 1.01. How many genera hang from unresolved nodes was not counted.
- **Nothing** for the case study's genera in the BOLD build, nor for its samples.

The limits of 10% and 33% are conventions: one tip in ten, and a third of the tips. A fixed correlation was not used, since in a simulation with 15 made-up samples the removal of a random 10% of genera already brought the rank correlation of PD down to 0.86 (median; 5th percentile 0.57).
