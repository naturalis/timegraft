# When the COI preview is fit for the first case study

Section C of [#265](https://github.com/naturalis/timegraft/issues/265) asks whether two known weaknesses of the backbone matter for the genera and samples of the first case study: stems that are too old at unresolved nodes ([#199](https://github.com/naturalis/timegraft/issues/199)) and genera forced into one clade ([#151](https://github.com/naturalis/timegraft/issues/151)). This page fixes the numbers that decide. Rutger Vos chose them on 27 December 2026, before anyone had run the check on the case study's genus list or seen its samples. The definitions under step 2 were added on 28 December, after a review and also before any of that.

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

The outcome is provisional, because a list says nothing about patterns between samples. It holds until step 2 has been done, and the outcome of step 2 then replaces it, also where step 1 gave a NO-GO. Until then a NO-GO means that no sample is interpreted. If step 1 was not a GO, every analysis is shown without the affected genera as well, whatever step 2 says.

### Outcome of step 1: conditional GO

Run on 28 December 2026 on the first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)), with timegraft at `1fa1320`, after the numbers above had been merged. On srv-0002, from the root of the checkout:

```bash
export PYTHONPATH=src
B=~/data/bold1/repo7/results/bold_coi_1
python -m timegraft.genera_check $B --genera data/iberia/allgenus_nocf_13nov26.txt \
    --otol ~/data/bold1/repo7/resources/otol --manifest $B/manifest.json --out ~/data/accept265/genera_check
```

[`summary.tsv`](../../data/builds/bold-coi-1/acceptance/genera_check/summary.tsv) has the counts, and [`inputs.tsv`](../../data/builds/bold-coi-1/acceptance/genera_check/inputs.tsv) the checksums of the list (sha256 `9c6f5c2c…c6b4de`), of the manifest of the build (`1d548617…5b39`) and of the other files read. The table of single genera, `genera.tsv`, stays in that folder on the node.

| | Genera | Share of genera | BINs | Share of BINs | All genera of the build: share of BINs |
| --- | --- | --- | --- | --- | --- |
| **Affected (decides)** | 195 | 14.0% | 2,527 | **14.1%** | 23.0% |
| - taxonomy would group them (#199) | 142 | 10.2% | 1,467 | 8.2% | 14.6% |
| - not one clade (#151) | 83 | 6.0% | 1,584 | 8.8% | 11.0% |
| **Wider exposure (reported)** | 1,002 | 72.0% | 13,229 | **73.8%** | 69.1% |

The shares are of the 1,392 genera of the list that have grafted BINs, with 17,932 BINs. The other 442 of its 1,834 names have none. A genus can have both weaknesses. BINs that were placed after the grafting are in neither number, also those placed in one of these genera. So 14.1% is no share of the tips of the tree, and says nothing about how much of a sample is affected: that is step 2.

So every analysis is also shown without the 195 affected genera. The wider exposure says that almost three quarters of the BINs hang from backbone nodes that nobody has resolved, or are in a genus that is not one clade. For most of these taxonomy offers no better place either. Their stems tend to be too long in the main tree, and in the replicates they depend on a random resolution. Judged by this share, step 1 would have been a NO-GO.

## Step 2: the samples, once they are in

Four measures are judged, each by itself: MPD, Faith's PD, unweighted UniFrac and weighted UniFrac. MPD is the primary one: the [case-study plan](case-studies.md) expects phylogenetic clustering below the farm, so a lower MPD there. The outcome of one measure says nothing about another.

| Test | Passes if |
| --- | --- |
| Minor: share of affected taxa | the median at every position is at most 10% of ASVs, of reads and of PD, and no sample is above 25% on any of the three |
| Minor: difference between positions | for each of the three shares, the highest and the lowest position median are at most 5 percentage points apart |
| Robust: against chance | the rank correlation with the full result, without the affected genera, is at least the 5th percentile of that of 200 random removals |
| Robust: comparison of positions | the contrast of the measure has the same sign with and without the affected genera in at least 95 of the 100 tree replicates |
| Enough left | at least 3 samples at each of at least 4 positions, among them one upstream of the farm and one below it, keep at least 50% of their ASVs and 50% of their reads, and the measure exists for them after the removal |

| Outcome per measure | When | What follows |
| --- | --- | --- |
| GO | both minor tests pass, or enough is left and both robust tests pass for this measure | use all taxa, and state the limits |
| Conditional GO | no GO, but enough is left | interpret only the results without the affected genera |
| NO-GO | no GO, and too little is left | Gate 1b comes first |

The robust tests cannot give a GO on a depleted data set: without enough left they do not count. The minor tests do not depend on the measure. If no genus in the samples is affected, every measure is a GO and no test is needed.

### Definitions

"Sample" is a biological sample. Libraries of one site, position, date and `replicate` in `samples.tsv` are technical replicates and are pooled before anything is measured: their reads are summed. "Replicate" is one of the 100 trees. The main tree is not used.

**Taxa.** `genera_check` is run on all genera found in the samples, not only on those of the list. An ASV that matches a grafted BIN belongs to the genus of that BIN. An ASV that is placed, or that matches a BIN which was itself placed, belongs to the `genus` in the row of the placements (`placements.tsv` or `units_placed.tsv`), which is where it sits in the tree. An ASV without a genus is never affected and never removed, and counts in every denominator. Only ASVs in the tree count. Removing a genus removes all its ASVs from all samples.

**Shares of a sample.** For ASVs, the number of affected ones over all. For reads, the same with their reads. For PD, (PD of all - PD without the affected genera) / PD of all, both on the same replicate and both including the path to the root of the whole tree; then the median over the replicates. A sample that has lost everything has PD 0 and so a share of 100%. A sample with nothing in the tree has no share; it is left out of all tests and named.

**Order.** First the median over the replicates for each sample, then the median over the samples of a position.

**Eligible samples.** A sample is eligible for a measure if the measure exists for it both with all taxa and after the removal: MPD needs two ASVs, PD and UniFrac one. With and without the removed genera, a contrast or a correlation uses the same eligible samples, or the pairs of them, and no others. The number of samples per position and of pairs, before and after, is reported with every result, and the samples lost are named.

**Contrast of a measure**, on each replicate. Upstream samples have a negative `position` and those below the farm a positive one; samples at the farm (0) are not in it.

- MPD and Faith's PD: the median of the samples below minus the median of the samples upstream.
- Both UniFracs: the mean distance between a sample upstream and one below, minus the mean distance between two samples on the same side.

The sign on a replicate with all taxa is compared with the sign on the same replicate without the affected genera. A contrast that is zero, or cannot be computed, on either side counts as a disagreement. The test asks whether a direction survives, not whether it is significant.

**Rank correlation.** Spearman's, with average ranks for ties, between the medians over the replicates with all taxa and those after the removal. For MPD and PD the values are those of the samples; for UniFrac those of all unordered pairs of samples. Only eligible samples are used. If the correlation without the affected genera is undefined, the test is not passed.

**Random removals.** One draw takes as many genera as are affected, without replacement, from all genera with an ASV in the tree in any sample, affected ones included. The number of distinct ASVs it removes over the whole data set must be within 20% of that of the affected genera, or it is drawn again. The first 200 different sets, none of them the affected set itself, are the draws for every measure. The random seed is 265.

For a measure, a draw counts only if its correlation is defined, if enough is left after it by the test above, and if its number of eligible samples is within 10% of that after removing the affected genera. A draw that does not count is replaced, for that measure only, by the next set in the same random sequence. The number replaced, and the lowest, median and highest number of eligible samples over the 200, are reported. The 5th percentile is the 10th lowest of the 200. If a million attempts do not give 200 draws, the test is not passed, and the number found is reported.

**Readings added with the program.** [`timegraft.robustness`](../technical/running.md#do-patterns-survive-without-the-affected-genera) carries out step 2. Writing it, on 28 December and on made-up data only, showed three cases that the text above leaves open:

- An ASV whose nearest BINs are equally near and of several genera has all of them in its row. It belongs to each: it is affected if one of them is, and goes if one of them is removed.
- The measures are of the tips of the tree, as in `timegraft.sample_pd`. ASVs that match one BIN are one tip, so a sample with two such ASVs and no others has no MPD. The shares and what is kept count ASVs.
- Values that differ by less than one part in a billion are equal, for ranks and for the sign of a contrast.

The review added a fourth. A measure can be undefined although a sample keeps enough ASVs, as UniFrac is between samples whose tips have no branch length above them. No sample or pair is left out for that. If the measure is undefined for any eligible sample or pair on any replicate, with all taxa or without the affected genera, too little is left of it: the outcome is NO-GO. A minor share remains a GO as long as the measure is defined with all taxa.

## What had been seen when these were chosen

- **The archived Iberian run.** It shares 498 genera with the list of 1,834 names. In it, 5.9% of the BINs would be regrouped (#199), 5.4% are in genera that would be split (#151), and at least about 37% hang from unresolved nodes. So step 1 is not blind, and the choice between the narrower and the wider share was made knowing that the wider one would very likely give a NO-GO.
- **All genera of the BOLD build together** ([#152](https://github.com/naturalis/timegraft/issues/152)). At unresolved nodes the median replicate stem is 0.29 of the one in the main tree, and the median genus crown 0.51; at resolved nodes 1.05 and 1.01. How many genera hang from unresolved nodes was not counted.
- **Nothing** for the case study's genera in the BOLD build, nor for its samples.

The limits of 10% and 33% are conventions: one tip in ten, and a third of the tips. A fixed correlation was not used, since in a simulation with 15 made-up samples the removal of a random 10% of genera already brought the rank correlation of PD down to 0.86 (median; 5th percentile 0.57).
