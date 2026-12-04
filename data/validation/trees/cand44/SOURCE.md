# cand44: Bibionomorpha

| | |
| --- | --- |
| Article | Lim et al. 2026, Systematic Entomology, doi:10.1111/syen.70041 (`lim2026bibionomorpha`) |
| Deposit | Dryad doi:10.5061/dryad.vq83bk472, `Analysis_n_scripts.zip` (SHA-256 `24343a63b55884048b2662e6bbf2a86c9c2a672cbbee0ccf7ca2165499bfa6e3`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `FigTree_AA_BSS1.tre` | `Analysis_n_scripts/7.MCMCtree/AA_Sub_RF_Mixture/BSS_1/FigTree.tre` | `47f0c5bea968727d9a09b42cec56ffb743dc67261aacc4727d2d33c5a60f11e9` | 32 | 245.3428 |
| `FigTree_AA_BSS2.tre` | `Analysis_n_scripts/7.MCMCtree/AA_Sub_RF_Mixture/BSS_2/FigTree.tre` | `85ef050f264963740470bd4b723e6b2e933163a96819598735e41ed2578a34e6` | 32 | 251.5544 |
| `FigTree_NT2_BSS1.tre` | `Analysis_n_scripts/7.MCMCtree/NT2_Sub_RF_Mixture/BSS_1/FigTree.tre` | `c5574cc19245a33c64fd2c562b5e5c7c50d0cb3bc473587a3049a21850e6d9dc` | 32 | 257.3544 |
| `FigTree_NT2_BSS2.tre` | `Analysis_n_scripts/7.MCMCtree/NT2_Sub_RF_Mixture/BSS_2/FigTree.tre` | `e61107e77387e67b2aaaa2abb92f0d51d7d3a4611f8148f37dceeb62250546e5` | 32 | 264.873 |
| `mcmctree_input_AA_BSS1.nwk` | `Analysis_n_scripts/7.MCMCtree/AA_Sub_RF_Mixture/BSS_1/sorted_alignment_399genes_RF_Bibio.fa.rooted.nwk` | `923a46407ad2c2f172a9f650250e66f45c182f4d658375de93eebdeae448b8a5` | 32 |  |

## Units

Ages in Ma (MCMCTree); root 245 to 265 Ma depending on the run.

## Notes for scoring

- MCMCTree on a 399-gene subsample, amino acids (AA) and nucleotides (NT2), two runs each.
- 32 tips.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Calibrations

`mcmctree_input_AA_BSS1.nwk` is the MCMCTree input tree of the amino acid run BSS_1, added on 3 December 2026 (the earlier pass read the top-level input tree of the IQ2MC pipeline, which has no calibrations). It carries five data-driven priors from fossil counts (rootBBB): skew-t priors on crown Bibionidae, Sciaridae, Keroplatidae and Cecidomyiidae and a skew-normal prior on Bibionomorpha s. str., in Ma; the control file sets `RootAge = <269.55`. The deposited BSS_1 and BSS_2 inputs, trees and control files, are identical, although the README describes two calibration sets. The comparison with TimeTree is in `../../calibrations/cand44.tsv`.
