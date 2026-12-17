# A per-genus rule for the tree-building method (December 2026)

[#148](https://github.com/naturalis/timegraft/issues/148) asks for a fixed rule that chooses, per genus, how its tree is built: a maximum-likelihood tree where the sequences align well and the genus is small enough ([#149](https://github.com/naturalis/timegraft/issues/149)), alignment-free k-mer distances where they do not align, and K2P with BioNJ as a fallback. This page reports what the alignments of the Iberian reference run look like, the alignment changes made before the rule, the rule, and what it changes on the 1,039 genera of that run. Scripts and per-genus results are in [`data/iberia/method-rule`](../../../data/iberia/method-rule/README.md).

In short: the COI alignments were worse than they needed to be, for two reasons that are now fixed (`align: codon`, `trim`): whole-gene records made them twice the barcode's length and half gaps, and MAFFT put gaps inside codons in 12% of ingroup units, none of which has a stop codon. With codon-aware alignment and trimmed ends, 987 of 1,039 genera take the ML route, 34 are too large and take K2P, and 18 have gappy alignments and take k-mers. With ML topologies and K2P branch lengths, crown ages hardly move (median ratio 1.000, 10th to 90th percentile 0.98 to 1.01) and within-genus PD rises by 0.8% (median), while the topology differs from the BioNJ tree in a quarter of its splits. The k-mer route moves crown ages a lot in a few genera, because k-mer distances are not on the K2P scale the crown age tests were set on; COI therefore has no k-mer route (decisions below).

## The alignments

Every genus of the reference run (`genera/shard_<i>.tsv`: its units and its outgroup units) was aligned with MAFFT as the run aligns it. Medians over genera, with the 10th and 90th percentiles:

| Alignment | Columns | Gap cells | Genera with a frame-breaking ingroup unit |
| --- | --- | --- | --- |
| MAFFT, as the run | 1,502 (683 to 1,554) | 44% (6% to 57%) | 215 |
| MAFFT, ends trimmed at half cover | 658 (652 to 663) | 2.1% (0.5% to 5.5%) | 181 |
| Codon-aware, trimmed (`align: codon`, `trim: 0.5`) | about 657 | 2.1% (90th percentile 5.5%) | 0 |

None of the 23,435 ingroup units has a stop codon in its best reading frame (the record filter already requires an open frame), so a gap whose length is not a multiple of 3 is the aligner's, not the sequence's. On average 12% of the ingroup units of a genus had such a gap.

**Codon-aware alignment** (`src/timegraft/alignment.py`) translates every sequence, aligns the proteins with MAFFT, and puts the codons back, so gaps fall between codons. A first version, which read every sequence in its own best frame, misaligned some genera (largest ingroup p-distances of 0.7 in *Synodus*, *Holothuria* and *Ophiothrix*): under a mitochondrial code with only TAA and TAG as stops, a barcode can have two open frames, and the wrong one was chosen. The frame of each sequence is now the open frame that agrees with the nucleotide alignment (the column phase of the sequences with a single open frame), and short fragments are added to the alignment of the longer sequences afterwards (MAFFT `--addfragments`). On every Iberian genus the codon alignment was made; none fell back to nucleotides.

**Trimming** (`trim`) cuts the leading and trailing columns that fewer than half the sequences cover, in whole codons. It removes the overhangs of whole-gene records (about 1,540 bp) next to barcodes (658 bp), which most genera have, mostly in their outgroup.

## The rule

With `tree: auto`, per genus, on the trimmed alignment (`build.route`), with the thresholds as measured here (for COI the k-mer route was then turned off, below):

1. more than `route.max_gap_cells` (0.10) gap cells, or more than `route.max_frame_breaking` (0.05) of the ingroup units with a frame-breaking gap: **k-mer** distances (k = 8) and BioNJ, on the unaligned sequences;
2. otherwise, at most `route.ml_max_sequences` (100) sequences, outgroup included: **ML** (IQ-TREE, ModelFinder, ultrafast bootstrap);
3. otherwise: **K2P** and BioNJ.

A genus whose largest ingroup p-distance is above `route.max_divergence` (0.30) is flagged (`divergence_flag`); its route does not change. The route, the reason and the measures are written to `provenance.tsv`.

**Branch lengths of ML trees.** ML branch lengths are about twice the K2P distances on COI ([ML genus trees](2026-12-ml-genus-trees.md)), and the crown age settings (`crown_age.rate`, the plausibility plateau) were set on K2P. With `ml.lengths: k2p`, the default, the lengths of the ML topology, and of each bootstrap tree, are fitted again to the K2P distances of the alignment by non-negative least squares (`src/timegraft/edgefit.py`). The ML tree thus gives the topology and the bootstrap trees, and the dating stays on the K2P scale until [#83](https://github.com/naturalis/timegraft/issues/83) sets the crown age settings per distance scale. `ml.lengths: ml` keeps IQ-TREE's lengths.

**The size limit** of 100 sequences is provisional (about 3 minutes per genus on one thread, from #149) until [#150](https://github.com/naturalis/timegraft/issues/150) measures the cost of a release.

## What it changes on the reference run

Every genus was built twice from the reference shards, with the configuration of the run: as the run was made (MAFFT, K2P, BioNJ) and by the rule (`align: codon`, `trim: 0.5`, `tree: auto`, `ml.lengths: k2p`; IQ-TREE without bootstrap, which does not change the point tree).

| Route | Genera | Crown age, rule over current, median (10th to 90th percentile) | Crown moved by more than 1% | Crown source changed | Within-genus PD, rule over current | Normalised RF to the current tree |
| --- | --- | --- | --- | --- | --- | --- |
| ML | 987 | 1.000 (0.980 to 1.012) | 288 | 6 | 1.008 (0.984 to 1.096) | 0.27 (186 of 761 identical) |
| K2P | 34 | 1.000 (0.999 to 1.007) | 7 | 0 | 1.000 (0.983 to 1.007) | 0.08 (none identical) |
| k-mer | 18 | 1.003 (0.294 to 1.116) | 15 | 3 | 1.013 (0.294 to 1.154) | 0.31 |
| all | 1,039 | 1.000 (0.979 to 1.013) | 310 | 9 | 1.007 (0.983 to 1.097) | 0.25 (190 of 807 identical) |

RF is over genera of at least 4 units. 23 genera are flagged as divergent (*Acartia*, *Ephydatia*, *Eunice*, *Gammarus*, *Leucothoe*, *Munidopsis* and others). The ML route took 4.6 hours of IQ-TREE time on one thread for 987 genera (median 7 s per genus), without bootstrap; with 1,000 bootstrap replicates it would be about three times as long.

- **ML route.** Crown ages barely move, as the dating uses K2P lengths and most crowns come from TimeTree or the midpoint rule. The topology changes in a quarter of the splits, and within-genus PD rises slightly. Six genera change crown source, through the plausibility tests on the new root-to-tip distances (for instance *Lobianchia* and *Polycheles*, whose TimeTree crowns are now demoted, and *Mimachlamys*, whose TimeTree crown is now accepted).
- **K2P route.** The 34 largest genera keep BioNJ on K2P; only the alignment changed, and their trees change little (RF 0.08).
- **k-mer route.** 18 genera have more than 10% gap cells after trimming: sponges (*Aaptos*, *Cladorhiza*, *Chondrocladia*, *Myxilla*), echinoderms (*Holothuria*, *Ophiothrix*, *Psolus*, *Coscinasterias*, *Marthasterias*), and some crustaceans. Their gaps come from short and partial records, which K2P with pairwise deletion handles, not from sequences that cannot be aligned. k-mer distances are not on the K2P scale: in *Holothuria* the TimeTree crown that K2P demoted is accepted, and the crown goes from 46 to 209 Ma (PD 4.6 times); in *Aaptos* and *Cladorhiza* TimeTree crowns are demoted and the crowns fall to a third.

## Decisions

Taken on 10 December 2026, on this evidence:

1. **COI has no k-mer route.** For COI, a gappy alignment after codon alignment and trimming means short or partial records, which K2P with pairwise deletion handles, and the k-mer route would change crown ages through a distance scale the crown tests were not set on. `route.max_gap_cells` and `route.max_frame_breaking` are 1 for COI, so the 18 genera above take ML or K2P. The thresholds of 0.10 and 0.05 remain the code's defaults for other markers with `tree: auto`; for ITS, where k-mers are the main route, they are to be checked on fungal data before `tree: auto` is used there.
2. **`tree: auto` with `align: codon` and `trim: 0.5` is the COI default**, to be frozen at Gate 1 ([#147](https://github.com/naturalis/timegraft/issues/147)). `config/iberia.yaml` follows it. The reference run (#77) was made with the method before #148, so the release gate of Gate 1 (metric 1) is run on the new default.
