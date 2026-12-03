# cand40: Orthoptera

| | |
| --- | --- |
| Article | Song et al. 2020, Nature Communications, doi:10.1038/s41467-020-18739-4 (`song2020orthoptera`) |
| Deposit | Dryad doi:10.5061/dryad.qjq2bvqc6, `Supplementary_Archive_3.zip` (SHA-256 `200d3820c0d0b599ae608f9f06992e5be4af4d6b41d18524d96b1ac5055093d5`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |
| Supplementary data | `41467_2020_18739_MOESM5_ESM.xlsx` (Supplementary Data 1 to 12) from the article's page at nature.com, SHA-256 `5967cebc442f6c4cfdb88f538086c4d320eaa5cf74d8688c2fe3fe1751807110`, downloaded 3 December 2026 (article licence CC BY 4.0) |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `FigTree_C80_run1.tre` | `Supplementary Archive 3/dated_trees/FigTree_C80_run1.tre` | `3128a019feb6b1a321bbfd67ca48bb4e7ed0f5872bbab38f9d8a88dd8b3dff1e` | 60 | 4.2838 |
| `FigTree_C80_run2.tre` | `Supplementary Archive 3/dated_trees/FigTree_C80_run2.tre` | `9df5d1eba5e4e9c80e6c27f47a23066bd698cfbe9c13cf0926a44c23ca617389` | 60 | 4.2891 |
| `FigTree_C80_run3.tre` | `Supplementary Archive 3/dated_trees/FigTree_C80_run3.tre` | `89d67f6ccf680172f8dc307ea1aa779c390f4f829bb6ecf214698b0f2889cb9b` | 60 | 4.2916 |
| `FigTree_C80_run4.tre` | `Supplementary Archive 3/dated_trees/FigTree_C80_run4.tre` | `65cf1e00ab9bdc1fcc2538bf43acca40fe256543a53f22dd627cb701048fbeae` | 60 | 4.286 |
| `Orthoptera_calibrations.tre` | `Supplementary Archive 3/Orthoptera_calibrations.tre` | `9b12e37f7bd1a75865a8e22fd9413ea7299c43e5521fb4c7ad1f5b3f35c346ba` | 60 |  |
| `Orthoptera_mcmctree.ctl` | `Supplementary Archive 3/Orthoptera_mcmctree.ctl` | `10431d177e362ee0e2d182b037e6fcfe9680aa9fe9c5600fea7b3922cd5f8849` |  |  |

| `tip_key.tsv` | built from Supplementary Data 1 (below) | | 60 | |
| `Supplementary_Data_1_taxa.tsv` | sheet `Supplementary Data 1` of the xlsx, as TSV | | | |
| `Supplementary_Data_12_calibrations.tsv` | sheet `Supplementary Data 12` of the xlsx, as TSV | | | |

## Tip key

51 of the 60 tips are 1KITE library identifiers (`INSjdsTAQRAAPEI_46`, some with an `R` prefix, `RINSinlTDFRAAPEI_84`); the other nine are binomials. Supplementary Data 1 lists every transcriptome with its `Library identifier` (`INSjdsTAQRAAPEI-46`), genus, epithet, family and NCBI accessions. `tip_key.tsv` pairs each tip with its species: the hyphen becomes an underscore and a leading `R` is dropped. All 60 tips match. As a check, every species in the key appears by name in the authors' 249-tip tree (`Supplementary Archive 4/BAMM_Files/Orthoptera_bigtimetree.tre`), apart from *Tachycines asynamorus*, which that tree calls *Diestrammena asynamora*.

The eleven tips identified to genus only (*Gryllotalpa* sp., *Ceuthophilus* sp. and others) have the genus as `name_for_mapping` and are mapped at genus rank, as for cand39.

The dated matrix (`C80_D_aa_trans_strict.phy`, `seqtype = 2` in the control file) is amino acids from transcriptomes only, so there is no COI in it.

## Calibrations

Supplementary Data 12 lists eleven fossil calibrations (ages in units of 100 Myr); the input tree carries ten, each a fossil minimum with a common soft maximum of 4.12 (412 Ma). Three of them are narrow windows (upper bound at most twice the lower), because their fossils are old: the Dictyoptera stem (306.9 to 412 Ma), the Eukinolabia crown (258.6 to 412 Ma) and the crown of Orthoptera, the Ensifera and Caelifera split (271.8 to 412 Ma). Calibration 10 (Tridactylidae + Ripipterygidae) sits on the crown of the two *Xya* tips, as no ripipterygid is in this tree. With the key, TimeTree dates 9 of the 10 calibrated splits, 6 of them inside their window (`calibrations/cand40.tsv`). Of the three narrow windows, TimeTree falls inside one, the crown of Orthoptera (289.9 Ma; the tree has 359.7 Ma), which is therefore a weak-evidence node; at the other two TimeTree is just below the fossil minimum (302.9 and 253.6 Ma).

## Units

Ages in units of 100 Myr (MCMCTree); root about 4.29, i.e. 429 Ma.

## Notes for scoring

- Four MCMCTree runs; `Orthoptera_calibrations.tre` is the input tree with the calibration bounds and `Orthoptera_mcmctree.ctl` the settings.
- 60 tips including outgroups.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.
