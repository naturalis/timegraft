# cand53: Agaricomycetes

| | |
| --- | --- |
| Article | Varga et al. 2019, Nature Ecology & Evolution, doi:10.1038/s41559-019-0834-1 (`varga2019agaricomycetes`) |
| Deposit | Dryad doi:10.5061/dryad.gc2k9r9, `Species_name_match.csv` (SHA-256 `8e786a058b4e212f65723fc5e9f9188fac335713e8e6a6b6710b95aab1fdb533`), `Varga_2019_NEE_Genome_MolecularClock.zip` (SHA-256 `f2237f0ac7b03a5ea8a601d44d4c03cf2293cf992ed77d65cad34db417cbc710`), `Varga_2019_NEE_PhyloBayes_FastDate.zip` (SHA-256 `d64d7797019748f43dc4035906537bca34a02e2d621590d3b6a796fbf666e58a`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `fb_8.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_8.chain_sample.chronogram` | `4aa1faf1aa4029db2389cafe094a167cff30f8ffd8158fd6c5cb6b58bef5a9b2` | 543 | 521.715 |
| `fb_12.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_12.chain_sample.chronogram` | `1a5a43c5f43a23ebfdad3f974ae96332246aba421495bb995a0de54485c23b1b` | 543 | 558.1762 |
| `fb_16.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_16.chain_sample.chronogram` | `99125744cee432dbd08e9444cf78aaf0be473d92833a39b816c254aab8748bb8` | 543 | 557.4205 |
| `fb_53.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_53.chain_sample.chronogram` | `603eb7869a0e548e8ab52cfb2594b58ccb508865e756a96ca6532a10495e47f2` | 543 | 547.5451 |
| `fb_88.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_88.chain_sample.chronogram` | `8d2a6ecd180819ac63ae7e63d1db60d06528e4f28e0b8e81b0798a3c7cd7600a` | 543 | 523.9123 |
| `fb_165.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_165.chain_sample.chronogram` | `8fc0880f68cf107bbc31b6c417df5ba2c229e995c28cf4760b864878966d0c20` | 543 | 530.8308 |
| `fb_170.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_170.chain_sample.chronogram` | `9d58ff5a7bfbddd2d5b96229da6517bb39f198171f5ad7e3e24f121a2a489a41` | 543 | 549.8212 |
| `fb_188.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_188.chain_sample.chronogram` | `d04e41ca1acc503f4f0ffa84daa680ed8b209ae60e5c2ff726eeddc400135da8` | 543 | 479.354 |
| `fb_216.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_216.chain_sample.chronogram` | `20995e1554bba77342edaf6d8312ede4d5256299480b3bdd134c59d312dce060` | 543 | 541.1875 |
| `fb_222.chain_sample.chronogram` | `PhyloBayes_FastDate/PhyloBayes_output/fb_222.chain_sample.chronogram` | `d43a3823b3c1201a43eba3d6ba90b2ec4ee02fbba1a452adf8a4c58919082cfc` | 543 | 543.1069 |
| `r8s_default_calibration_scheme.tre` | `Genome_chrono/r8s_default_calibration_scheme.tre` | `7dff8f6049c3a4c0f1bb34ae979f80003b5be4e76a827cb4adb6527cd509c691` | 105 | 600.0 |
| `r8s_kohler_etal_calibration_scheme1.tre` | `Genome_chrono/r8s_kohler_etal_calibration_scheme1.tre` | `b57d8a8b95e6276b792db16b5335d44240bf547a4255dbc21b89eada61932a35` | 105 | 600.0 |
| `r8s_kohler_etal_calibration_scheme2.tre` | `Genome_chrono/r8s_kohler_etal_calibration_scheme2.tre` | `0ce349fbb16466458360a0b6603ee255e134daec8082c4df16097621baa51432` | 105 | 600.0 |
| `Genome_MolClock_mcmctree_input_tree.tree` | `Genome_chrono/Genome_MolClock_mcmctree_input_tree.tree` | `e952de0939aeb6f07b7835642aae7263ae00ef6e8762634ca68a00989edb88ae` |  |  |
| `Species_name_match.csv` | `(as deposited)` | `8e786a058b4e212f65723fc5e9f9188fac335713e8e6a6b6710b95aab1fdb533` |  |  |
| `Genome_MolClock_mcmctree_FigTree.tre` | `Genome_chrono/Genome_MolClock_mcmctree_output.out (extracted)` | `01f9ae7b9857e16d8cff6db3bbd49371c94251bc7b2f2dd008ca0e58170a21d6` | 105 | 4.5881 |

## Units

Genome tree: units of 100 Myr (MCMCTree), root 4.59, i.e. 459 Ma. FastDate trees: Ma, root about 480 to 560 Ma. r8s trees: root set to 600 by the calibration scheme.

## Notes for scoring

- `Genome_MolClock_mcmctree_FigTree.tre` was extracted from the MCMCTree output file in the deposit (the dated tree with 95% intervals); it is the genome-scale chronogram, 105 genomes, and the tree to score under tier B.
- `fb_*.chain_sample.chronogram`: ten FastDate chronograms of 543-species subsamples of the multigene tree. Whether ITS is in the multigene matrix is still to be checked; if so, these are tier P.
- `Species_name_match.csv` maps the tip codes to species names.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.
