# cand39: Scorpiones

| | |
| --- | --- |
| Article | Santibáñez-López et al. 2022, Systematic Biology, doi:10.1093/sysbio/syac021 (`santibanezlopez2022scorpiones`) |
| Deposit | Dryad doi:10.5061/dryad.m0cfxpp25, `Datasets_Santibanez_et_al_2022.zip` (SHA-256 `90fc798842ade5fb7750768de1820adc1ffcce28b1fc6dcdc7d6f160bb4e0969`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `mcmc_correlated.tre` | `Datasets_Santibanez_et_al_2022/Trees/mcmc_correlated.tre` | `eeb62a4885cef517117bbef00567c31a4a9dc8394feaf733ce09e5616c828ac1` | 120 | 5.3111 |
| `tip_key.tsv` | built by timegraft from Table S1 (see below) | `395dfa15c221ae10f3f4ec4b3c0ca40dc0a9720ef76588395ad9b23280455e8f` |  |  |
| `Table_S1_taxa.tsv` | Supplementary_Tables_S1-6.xlsx, sheet Table S1 (as TSV) | `53eb3611d01b3beec8b01d737e559017953875728114617a97c8a6a88d9ca4c2` |  |  |
| `Table_S5_calibrations.tsv` | Supplementary_Tables_S1-6.xlsx, sheet Table S5 (as TSV) | `2331e6fbea210ca6e5f73850807a77eb57fd2c1b56f6831a3f99e6a4a380394f` |  |  |

## Units

Ages in units of 100 Myr (MCMCTree, correlated rates); root 5.31, i.e. 531 Ma.

## Notes for scoring

- 120 tips including non-scorpion arachnid outgroups.
- Tip labels abbreviate the names (`Sboyerae`, `Cagilis`, `LquiE`). `tip_key.tsv` maps all 120 to the 120 terminals of the article's Table S1, which is in version 2 of the Dryad deposit (9 November 2020, `Supplementary_Tables_S1-6.xlsx`, SHA-256 `f2880ece4dce623bb02b1bf53f3e3106285a6a38f53ab949d522412749eeeaf5`, CC0) and was dropped from later versions. 96 labels match exactly one species by their form (genus initial or start of genus, then the start of the epithet); the other 24 were paired by hand, each with its reason in the `basis` column. Two pairs rest on elimination only (`Tarc` with *Tityus maranhensis*, `Hweberi` with *Hormurus waigiensis*) and, like the *cf.*, *aff.* and *sp.* identifications, are mapped to genus only: 104 tips to species, 16 to genus.
- Calibrations (Table S5): a root maximum of 550 Ma, nine arachnid fossil minimum ages, and five scorpion calibrations with a fossil minimum and a maximum (Scorpiones stem 435.15 to 514 Ma; crown scorpions, Iurida stem and Scorpionoidea crown 112.6 to 313.7 Ma; Chaerilidae stem 98.17 to 313.7 Ma; Buthoidea crown 49.26 to 313.7 Ma). Only the Scorpiones stem window is narrow in the sense of `calibration_overlap.py`.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Calibrations

`calibrations.tsv` places the nodes of Table S5 on the dated tree (3 December 2026): by named tips (since 4 December 2026 every node of more than one tip lists its tips explicitly, because COL places 23 tips in no order). Stem Iurida is the crown scorpion node (Buthida + Iurida). Scorpionoidea is taken as Scorpionidae, Hormuridae and Diplocentridae, Bothriuridae left out. Crown Liphistiidae cannot be placed: the tree has one liphistiid. The comparison with TimeTree is in `../../calibrations/cand39.tsv`.
