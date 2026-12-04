# cand56: Neogastropoda

| | |
| --- | --- |
| Article | Fedosov et al. 2026, Zoological Journal of the Linnean Society 207(3): zlag058, doi:10.1093/zoolinnean/zlag058 (`fedosov2026neogastropoda`) |
| Deposit | Zenodo doi:10.5281/zenodo.17379154 (all supplementary data) |
| Licence | CC BY 4.0 |
| Downloaded | 4 December 2026, from the Zenodo API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `SData6.5_Final_Neo900_mcmctree_dated.tre` | as deposited | `cc1bf751575596a12fbda56bc000480ec8fb4022eec83001d3537ae73d512b1c` | 140 | 176.5 |
| `SData6.4_Final_Neo200_mcmctree_dated.tre` | as deposited | `aa9878b6c87ff3353cb0c066cfdac20554c7ecfa64eb5b3ebbf7a9fcd19a1e0a` | 140 | 180.9 |
| `SData6.3_topology_w_calibrations.tre` | as deposited | `0e72ae954e4cd7c627851f4e866f8f97c4d98e30e07cc57f1cc436ca589b4b3b` | 140 | (MCMCTree input) |
| `SData6.1_allNEO_calibrations_ed.txt` | as deposited | `5d7970df9fe1030961eac0ed987ed23c69b83cff3f37c7030f4dc6f9c59c4d37` | | (calibration list) |
| `input_to_dated_tips.tsv` | made here | | | |

## Units

Ages in Ma (MCMCTree); root 176.5 Ma (900 loci) or 180.9 Ma (200 loci). The article reports the 900-locus tree first; it is the one mapped and checked. Each tree is the 140-taxon subsample of the 677-taxon phylogeny, dated on a fixed IQTREE-PMSF topology from amino-acid alignments of 1,094 exon-capture loci (900 or 200 kept). No mitochondrial data, so no COI in the dated matrix.

## Calibrations

18 soft bounds B(min, max) on family crowns, each the stage range of the earliest fossil of the family as re-evaluated in the article (taxonomic section, "Earliest records"), and a root bound B(100.5, 200). The root maximum of 200 Ma is secondary: the divergence of *Alviniconcha strummeri* and *Concholepas concholepas* in a genome-based dating (Chen et al. 2025). The first split of Neogastropoda is deliberately left uncalibrated. The tree is tier A all the same (decision of 4 December 2026): every node calibration is a fossil.

## Tip labels

Dated tips are the sample code of the input tree, a batch digit and `_Family_Genus_epithet` (`IM-2019-38703_Capulidae_Capulus_danieli`); `input_to_dated_tips.tsv` links the two (140 of 140, each unique).

## Notes for scoring

- Ingroup: Neogastropoda (125 tips); Tonnoidea, Capulidae, Ficidae and Triviidae are outgroups.
- Many tips are MNHN specimens named only to genus (`sp`, `cf`); they stay at genus rank.
