# cand15: Crinoidea (calibration inputs only)

| | |
| --- | --- |
| Article | Rouse et al. 2026, R Soc Open Sci 13: 251924, doi:10.1098/rsos.251924 (`rouse2026crinoidea`) |
| Deposit | Dryad doi:10.5061/dryad.xksn02vvq (`rouse2026crinoidea_data`), file `dating.zip` (SHA-256 `4fcc66f32f85689193e6f272aa593351508b0ce24123e55e52aea9bcc7bcbc8d`) |
| Licence | CC0 1.0 |
| Downloaded | 1 December 2026, through the Dryad API |

**No dated tree is deposited.** `dating.zip` holds the MCMCTree inputs only: two input trees with calibration priors, two small amino acid alignments (clock-like and random loci) and eight control files. The chronogram itself is only in the paper's figures.

## Files

| File | SHA-256 | Content |
| --- | --- | --- |
| `crinoid_MCMCtree_final_uniform.tre` | `40d7592714c99986212cf68dd44084f30f7dd66ea70a367ef0c432c137524454` | Input topology (119 tips) with calibrations as uniform MCMCTree bounds, e.g. `B(1.265,2.442,0.025,0.025)`, in units of 100 Myr |
| `crinoid_MCMCtree_final_cauchy10.tre` | `8773b0c4f85ea7a4ad792d46120857687078597435bda8325576a112aadcf8be` | The same topology with truncated Cauchy calibration priors |
| `mcmctree_uni_clock_autocorr.ctl` | `5b2c9c93616e13ac5b917047fa3badb9803fbdf8fccdbbc05474c015f79e6789` | One of the eight control files, for the settings (uniform priors, clock-like loci, autocorrelated rates) |

## Options

1. Ask the authors for the dated tree.
2. Rerun MCMCTree from the deposited inputs (PAML is on Bioconda; the alignments are small). That reproduces their analysis rather than taking their result, and should be recorded as such.

Until then, this tree cannot be scored; its calibrations are kept here for the calibration-overlap check.
