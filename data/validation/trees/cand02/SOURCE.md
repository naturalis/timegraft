# cand02: Manticorini tiger beetles

| | |
| --- | --- |
| Article | Gustafson et al. 2026, Proc R Soc B 293: 20260866, doi:10.1098/rspb.2026.0866 (`gustafson2026manticorini`) |
| Deposit | Zenodo record 19239119, doi:10.5281/zenodo.19239119 (latest version of 10.5281/zenodo.17517531) |
| Licence | CC BY 4.0 |
| Downloaded | 1 December 2026, from `https://zenodo.org/api/records/19239119/files/<name>/content` |

## Files

| File | SHA-256 | Content |
| --- | --- | --- |
| `Manticorini_time_tree.tre` | `00059d7df51386ac502d9d0bb1775a0d51f1f4d0ca5483a75f433ed09e58d85b` | BEAST maximum clade credibility chronogram, 50 tips, with 95% HPD node heights. Byte-identical to the deposit's `Manticorini_8PartsPF2mss5000MF_8URLC_BD_6FCLogN_MCC_Resampled.tre`: 8 partitions, uncorrelated relaxed clock, birth–death prior, 6 fossil calibrations with lognormal priors, as encoded in the file name (`6FCLogN`). The authors' preferred dated tree and the one to score against |
| `Manticorini_8PartsPF2mss5000MF_8URLC_BD_6FCExp_MCC_Resampled.tre` | `82cbc2af45b8189ba637d7a99648b662d66f41bfc430a410c7cba2cec6a0d64e` | The same analysis with exponential calibration priors; kept as a sensitivity check on calibration priors |

Tip labels combine a voucher code and a species name (for example `CBX0151_manticora_tuberculata`). Outgroups from other tiger beetle tribes are included and must be pruned before scoring.

## Calibrations

`calibrations.tsv` transcribes Table S4 of the supplementary spreadsheet `rspb20260866_si_001.xlsx` (supplied on 3 December 2026). The lognormal settings (mean 20.0, stdev 13.47, offset five million years below the fossil minimum) are read as real-space mean and SD: the 2.5% quantile then falls on the fossil minimum, as it does for the exponential settings. Crown Nebriini cannot be placed: the tree has one nebriine. Harpalinae is taken as *Brachinus*, *Chlaenius* and *Pterostichus*. The comparison with TimeTree is in `../../calibrations/cand02.tsv`.
