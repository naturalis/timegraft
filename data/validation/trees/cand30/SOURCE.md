# cand30: Paraneoptera

| | |
| --- | --- |
| Article | Johnson et al. 2018, Proceedings of the National Academy of Sciences, doi:10.1073/pnas.1815820115 (`johnson2018hemipteroids`) |
| Deposit | Dryad doi:10.5061/dryad.t4f4g85, `Supplementary_Archive_7_divgergence_date_analyses.tar.gz` (SHA-256 `c6be2d6b84de057663d5108771bc591676522903b086d0174e3a339340da2109`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `Acer_FigTree_Long.tre` | `Supplementary_Archive_7_divgergence_date_analyses/Acer_FigTree_Long.tre` | `a8fc5fcaee29d8a361953cebd1eb0a98312ae1c981cde777b4c5e1786f93d148` | 193 | 4.3701 |
| `RootedNucleotideDatingTree.calib.tre` | `Supplementary_Archive_7_divgergence_date_analyses/RootedNucleotideDatingTree.calib.tre` | `1d44420211441cc1e179232e1dd0c50da9d3c9214870d082544d25dbaf54e7cb` | 193 |  |
| `mcmctree.ctl` | `Supplementary_Archive_7_divgergence_date_analyses/mcmctree.ctl` | `0270a537acde90a79d07d5cab0bc808767df7b0e6aa3d398f656e22edab8d4b3` |  |  |

## Units

Ages in units of 100 Myr (MCMCTree); root 4.37, i.e. 437 Ma.

## Notes for scoring

- Dated on the nuclear protein-coding genes (`Acer_trim.cat.fasta`, not committed) with 23 fossil calibrations; `RootedNucleotideDatingTree.calib.tre` is the input tree with the calibration bounds, `mcmctree.ctl` the settings.
- 193 tips including outgroups; score Hemiptera, Thysanoptera and Psocodea separately and prune everything outside Paraneoptera.
- Deep nodes only: most tips stand for families or suborders.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.
