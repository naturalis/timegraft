# cand35: earthworms

| | |
| --- | --- |
| Article | Anderson et al. 2017, BMC Evolutionary Biology, doi:10.1186/s12862-017-0973-4 (`anderson2017crassiclitellata`) |
| Deposit | Dryad doi:10.5061/dryad.n7n71, `dating.zip` (SHA-256 `e5536b18928a5f0a39cf346423ab8de565df6108f2c0cdfb99338034886313fa`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `75-noHap-allsites-chain1.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/all_sites/75-noHap-allsites-chain1.chronogram.tre` | `1775347723e581a3916f0ab35f7a2433903c31f3e51e7625ba55108de373531b` | 39 | 408.7436 |
| `75-noHap-allsites-chain2.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/all_sites/75-noHap-allsites-chain2.chronogram.tre` | `777782298cbcad08d6f7a355e27e5937122db5b57494581d838a9d98f7f2cb3a` | 39 | 407.5663 |
| `75-noHap-allsites-chain3.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/all_sites/75-noHap-allsites-chain3.chronogram.tre` | `a2f8c0e2cc4f9f2b3eddc8347b7e699685fda52f283d86b600e3a41d9410711a` | 39 | 403.775 |
| `75-noHap-allsites-chain4.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/all_sites/75-noHap-allsites-chain4.chronogram.tre` | `37b22b25d0a452c58ff40378376d6df0b358e022e55a14c6be1ec6020078aa91` | 39 | 402.8032 |
| `75-noHap-gapsremoved-chain1.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/gappy_sites_removed/75-noHap-gapsremoved-chain1.chronogram.tre` | `5c134086024a6bdc53c0f51d6f7cc8138715ef44daac0f1aadc3e41411f3093f` | 39 | 399.452 |
| `75-noHap-gapsremoved-chain2.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/gappy_sites_removed/75-noHap-gapsremoved-chain2.chronogram.tre` | `fe1355c3b2be35931ff77dfea283b2d313ada725db8ff12dc2d3f79cc671c6f6` | 39 | 402.82 |
| `75-noHap-gapsremoved-chain3.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/gappy_sites_removed/75-noHap-gapsremoved-chain3.chronogram.tre` | `195649b5f2fe4d8b6efc962a93db59811d12d97527d264df4072268b9d1bb3f0` | 39 | 393.9081 |
| `75-noHap-gapsremoved-chain4.chronogram.tre` | `dating/75_no_?Haplotaxidae_sp_PB_dating_output/gappy_sites_removed/75-noHap-gapsremoved-chain4.chronogram.tre` | `4a460c1505815a68aa15530afe1cff016f153a347a20f8423ef5a394f99435e8` | 39 | 395.5172 |
| `75-unfilt-chain1.chronogram.tre` | `dating/75_unfilt_PB_dating_output/75-unfilt-chain1.chronogram.tre` | `3c59707c17352a4d3007417607e839ceccf8a9d140a35c9b571d7247944b76db` | 40 | 295.0423 |
| `75-unfilt-chain2.chronogram.tre` | `dating/75_unfilt_PB_dating_output/75-unfilt-chain2.chronogram.tre` | `3dd9e163018b6638809f771af796d5a3a40d6cfa666eba3b11c9d9780bc0e0bb` | 40 | 301.5585 |
| `75-unfilt-chain3.chronogram.tre` | `dating/75_unfilt_PB_dating_output/75-unfilt-chain3.chronogram.tre` | `9ed9d1868976c38ea05c9bc61cdc259ae3142c135548a0204d39800afaef97d3` | 40 | 298.0623 |
| `75-unfilt-chain4.chronogram.tre` | `dating/75_unfilt_PB_dating_output/75-unfilt-chain4.chronogram.tre` | `90f98e5cf0ac543c867b6873683d937e0cdaa5d79343cfccff867146c3ea360a` | 40 | 299.5764 |

## Units

Ages in Ma (PhyloBayes); root about 300 to 410 Ma depending on the matrix.

## Notes for scoring

- Four chains for each of three matrices (75% occupancy unfiltered, and without the unidentified Haplotaxidae, with all sites or gappy sites removed). The matrix the paper prefers has to be read from the paper before scoring.
- Calibrations to be read from the paper (`DetailedMethods.docx` in the deposit).
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Calibrations

`calibrations.tsv` transcribes the three calibrations from the Methods of the article (3 December 2026). The Methods describe the leech cocoon calibration both as a minimum age and as a hard upper bound; it is recorded as the 201 Ma minimum with a truncated Cauchy prior, as PhyloBayes implements it. The comparison with TimeTree is in `../../calibrations/cand35.tsv`.
