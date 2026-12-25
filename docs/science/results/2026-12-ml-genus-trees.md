# Maximum-likelihood genus trees against BioNJ on K2P (December 2026)

Genus trees have been built with BioNJ on K2P distances. K2P has no rate variation among sites, and a referee will ask whether the saturation of barcodes within genera ([dating results](2026-11-dating.md), section 4) is partly a property of that model. [#149](https://github.com/naturalis/timegraft/issues/149) adds maximum-likelihood genus trees (`tree: ml`: IQ-TREE with ModelFinder and 1,000 ultrafast bootstrap replicates) and compares them with BioNJ on the Iberian reference run. Scripts and per-genus results are in [`data/iberia/ml-trees`](../../../data/iberia/ml-trees/README.md).

In short: saturation within genera is partly the model, but not mostly. ML distances are 1.9 times the K2P distances (median), more so in older genera, and the slope of log distance on log TimeTree age rises from 0.21 to 0.35, far from the 1 of a clock: a twenty-fold range of ages still gives a three- to four-fold range of distances. Barcode ages therefore stay a lower bound. ML trees differ from BioNJ trees in a quarter of their splits, and their bootstrap trees in a sixth, but crown ages vary little across bootstrap trees. The crown age settings were set on K2P distances and do not carry over: under ML, 9 TimeTree crowns that K2P rejected as too old are accepted, and 6 that K2P accepted are rejected as too young, some on implausible distances. IQ-TREE costs about 0.05 × *n*^1.76 seconds for *n* sequences, against milliseconds for BioNJ.

## How it was run

The genus inputs of the reference run (`genera/shard_<i>.tsv` of `data/iberia/iberia-reference.tar.gz`: units, outgroup units and stem ages) were built twice with the configuration of the run (`config/config.yaml` and `config/iberia.yaml`, MAFFT alignment, tolerant outgroup rooting, mean path length dating, TimeTree crowns of the run): once with `tree: bionj`, once with `tree: ml`. Everything after the tree (rooting, long-branch screening, crown age, dating) is the same code.

The genera are those of the saturation analysis: TimeTree gives a crown age below 0.9 of the stem. Of the 286 such genera, the 267 with at most 80 units were built (11 to 88 sequences with the outgroup); the 19 larger ones were left out for run time, and the 753 genera without a usable TimeTree crown, whose crown is a midpoint of the barcode age and an upper bound, were not built. IQ-TREE 2.0.7, one thread per genus, two genera at a time.

## Saturation under ML

Median root-to-tip distance of the rooted genus tree, by TimeTree crown age, and the rate it implies (distance over age):

| TimeTree crown age (Ma) | Genera | K2P, BioNJ | ML | ML / K2P | Implied rate, K2P | Implied rate, ML |
| --- | --- | --- | --- | --- | --- | --- |
| below 5 | 25 | 0.037 | 0.050 | 1.33 | 0.0113 | 0.0151 |
| 5 to 10 | 26 | 0.061 | 0.078 | 1.51 | 0.0084 | 0.0108 |
| 10 to 20 | 89 | 0.068 | 0.112 | 1.71 | 0.0048 | 0.0079 |
| 20 to 40 | 73 | 0.088 | 0.180 | 2.06 | 0.0033 | 0.0068 |
| 40 to 80 | 35 | 0.106 | 0.273 | 2.57 | 0.0017 | 0.0044 |
| above 80 | 19 | 0.093 | 0.186 | 2.04 | 0.0007 | 0.0015 |

Over all 267 genera, the slope of log distance on log age is 0.21 under K2P and 0.35 under ML, and the rank correlation is the same (0.42 and 0.42). ModelFinder chose a model with rate variation among sites (+G or +R) for 265 of the 267 genera, mostly TPM2, TIM2, GTR and HKY.

So the model accounts for part of the flattening: the ML distance grows more with age, and the implied rate falls ten-fold from the youngest to the oldest genera rather than sixteen-fold. It does not remove it. Under either model a constant rate gives crown ages several times too young for old genera, and the conclusion of the dating results stands: barcodes bound crown ages from below. The rates of the youngest genera under ML (0.015 per lineage per Myr) are still within the published COI rates from young splits (0.007 to 0.026; [dating results](2026-11-dating.md)).

## Crown ages and diversity

| ML over K2P/BioNJ | Median | 10th to 90th percentile |
| --- | --- | --- |
| Root-to-tip distance, and so barcode age | 1.88 | 1.16 to 3.31 |
| Crown age | 1.00 | 1.00 to 1.00 |
| PD within the genus (length of the dated subtree) | 0.90 | 0.70 to 1.17 |

For these genera the crown is mostly TimeTree's age, which does not depend on the tree, so it moves in only 27 of 267 genera. Where it moves, it moves a lot, because the crown age settings were set on K2P distances (the default rate, `crown_age.rate`, and the plateau of the plausibility test, `crown_age.plausibility.saturation`, 0.15). Under K2P 1.5% of these genera have a root-to-tip distance of 0.15 or more; under ML half do.

- 9 genera whose TimeTree crown K2P found too old for the barcodes (demoted to an upper bound, #54) keep it under ML: sponges (*Cliona*, *Haliclona*, *Tethya*), *Hydra*, *Caryophyllia*, *Chimaera*, *Illex*, *Margaritifera* and *Mimachlamys*. Their crowns go from 5 to 60 Ma to TimeTree's 21 to 444 Ma. Here the saturation of K2P made the test reject ages that the barcodes, read with a better model, can account for.
- 6 genera whose TimeTree crown K2P accepted lose it as too young (*Cepaea*, *Ephydatia*, *Lepadogaster*, *Parvicardium*, *Pleurobranchaea*, *Seriola*), and 2 midpoints are capped. Some of these rest on ML distances that are not believable for a genus: a mean root-to-tip distance of 1.38 substitutions per site in *Ephydatia* and 0.72 in *Cepaea*, where the gamma model turns a few divergent sequences into very long branches.

Within-genus PD at the same crown age is 10% lower under ML (median). That fits the longer distances being stretched most along the longest paths: mean path length then dates internal nodes younger relative to the crown, which shortens the tip branches. This was not checked node by node.

## Topology and bootstrap trees

The normalised Robinson-Foulds distance between the BioNJ and ML trees of a genus (unrooted, over the most it can be) has a median of 0.26 over the 218 genera with at least four units; 52 are identical. A bootstrap tree lies at a median of 0.16 from its ML tree (0.12 for genera of 4 to 9 units, 0.18 for 10 to 29, 0.14 for 30 to 99). So topological uncertainty within genera is real, and BioNJ's single tree hides it.

Its effect on crown ages is small. Each bootstrap tree is rooted by the rule of the ML tree and dated at its own crown; for the 16 genera whose crown comes from the barcodes the coefficient of variation of the crown across the 100 trees has a median of 4.5%, well below the spread that `genus_crowns` draws. Tree sets can draw these trees (`replicates.sources.genus_topologies`).

## Run time

| Sequences (units and outgroup) | Genera | Median | Longest |
| --- | --- | --- | --- |
| up to 20 | 142 | 6 s | 28 s |
| 21 to 40 | 82 | 16 s | 82 s |
| 41 to 80 | 40 | 57 s | 263 s |
| 81 to 88 | 3 | 172 s | 190 s |

A power law fits the time as 0.053 × *n*^1.76 seconds for *n* sequences, which predicts 3 minutes for 100 sequences, 50 minutes for 500 and nearly 3 hours for 1,000. The prediction is optimistic for large genera: a trial on a genus of 163 sequences had not finished ModelFinder after 20 minutes, and a fixed model (GTR+F+I+G4) without bootstrap took 4.5 minutes for the tree search alone. BioNJ took 1.3 seconds for all 267 genera. The 267 genera took 1.7 hours of IQ-TREE time.

## What this means

- `tree: bionj` stays the default. `tree: ml` is an option, and is not to be used with the crown age settings as they are: `crown_age.rate` and `crown_age.plausibility.saturation` were set on K2P distances and would have to be set again on ML distances, per class, which is [#83](https://github.com/naturalis/timegraft/issues/83).
- Which genera get an ML tree, by size and alignment quality, is the rule of [#148](https://github.com/naturalis/timegraft/issues/148). Run time sets a size threshold, and alignments that give very long ML branches need a check before their distances are used.
- What a release costs with ML trees on the bare-metal node is measured in [#150](https://github.com/naturalis/timegraft/issues/150), which can also build the genera left out here (the 753 midpoint genera, where the 1.9-fold longer distances would move the crown, and the 19 largest).

## What this cannot tell

- The crown ages of midpoint genera, three quarters of all genera, were not computed under ML. Their crown is the geometric mean of the barcode age and an upper bound, so with the bound unchanged a barcode age 1.9 times older moves the crown about 1.37 times older; the bound itself can change where it is the barcode cap (#79).
- IQ-TREE 2.0.7 was used, from the Ubuntu archive; the conda environments take the current bioconda version, whose trees and run times may differ.
- PD of whole samples was not compared: the genus subtrees were built outside the workflow and not grafted.
