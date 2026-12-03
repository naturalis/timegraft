# cand29: Cicadidae

| | |
| --- | --- |
| Article | Stukel et al. 2026, preprint, bioRxiv doi:10.1101/2025.11.08.687401 (`stukel2026cicadidae`) |
| Deposit | Dryad doi:10.5061/dryad.d51c5b0hf, `output.zip` (SHA-256 `5b10100f8e9395e7020c6c903537c05d3ee9b9c9946612fb9c15050453b45082`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `backbone_div_fbd.tree` | `output/beast2/backbone/div_fbd/bb_50gene_annotated.tree` | `d59f62a7f8455ce529c13a0fd4f1d7b1da4a12b46582f07ce70e0fe2616ad385` | 20 | 177.7158 |
| `backbone_constant_fbd.tree` | `output/beast2/backbone/constant_fbd/bb_50gene_post_nosky_annotated.tree` | `6d8191228744fe26b39e1faf09d7ff01db3f91d5fed8dfb06589ef4be632632a` | 20 | 195.6478 |
| `backbone_div_fbd_alternativefossil.tree` | `output/beast2/backbone/div_fbd_alternativefossil/bb_50gene_tetti_annotated.tree` | `72261329f84ed09879ae76d40ef21d89a46331ab9a91c278f7833d9766ad0088` | 20 | 180.4932 |
| `backbone_skyline_div_fbd.tree` | `output/beast2/backbone/skyline_div_fbd/bb_50gene_3e_annotated.tree` | `ab365f349547c389fce8b16c142bd368165c3ae173a27a6370b4d540b4a7e709` | 20 | 170.1218 |
| `cicadettinae.tree` | `output/beast2/cicadettinae/cicadettinae_50gene_annotated.tree` | `06d54639d16fbb67bb54c51c23645f5c2f3d69585704c2e2158cee777d7bfc4c` | 53 | 72.6308 |
| `other_cicadinae.tree` | `output/beast2/other_cicadinae/other_cicadinae_50gene_annotated.tree` | `cf3438bbd93f1f9e5db196e8a20fa9e51627cac25001ba6ce2d2b640ab0a72e0` | 57 | 72.6983 |
| `tacuini.tree` | `output/beast2/tacuini/tacuini_50gene_annotated.tree` | `f5b1318fba8c524d43c2b1abc7c1edb3d50b3028f6f7804adf23366b3426869b` | 11 | 40.5588 |
| `tettigomyiinae.tree` | `output/beast2/tettigomyiinae/tettigomyiinae_50gene_annotated.tree` | `678b38e494fb42810e89728ba436a90aad2967d6fdec34c4fbb515cf0be261e2` | 19 | 65.4084 |
| `tibicininae.tree` | `output/beast2/tibicininae/tibicininae_50gene_annotated.tree` | `30ed0755a561d3eb6448dfd8915b10c730742b7ebcbd168e6eb9ba27f1e5a55d` | 17 | 65.7496 |

## Units

Ages in Ma (StarBEAST3 with the fossilized birth-death prior); backbone root about 170 to 196 Ma depending on the run; subfamily trees 40 to 73 Ma.

## Notes for scoring

- Annotated MCC species trees with the fossil tips already pruned by the authors (extant species only).
- The backbone trees (20 tips) were dated under four tree priors: constant and diversified FBD, FBD with an alternative fossil, and skyline FBD. Each subfamily (Cicadettinae, other Cicadinae, Tacuini, Tettigomyiinae, Tibicininae) has its own tree.
- Dated on 50 nuclear AHE genes; the mitochondrial genomes in the deposit were used only for maximum-likelihood trees.
- The article is still a preprint; tier B until it is published.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Calibrations

`calibrations.tsv` records the priors of the StarBEAST3 runs, read from the BEAST 2 input files in the code deposit on Zenodo (doi:10.5281/zenodo.19323803, `scripts/beast2/`, 3 December 2026). The fossils enter as dated tips under the fossilized birth-death prior, so they calibrate no node directly; the table lists the origin and crown priors per run, with the number of fossil tips. The source of the subfamily priors is not stated in the deposit. The Cicadinae crown prior has a malformed mean (`19.7.0`) in the deposited file. The comparison with TimeTree is in `../../calibrations/cand29.tsv`.
