# cand49: Cucujiformia

| | |
| --- | --- |
| Article | Wang et al. 2026, none yet (`wang2026cucujiformia`) |
| Deposit | Zenodo record 24530241, `Cucujiformia_Zenodo_data.zip` (SHA-256 `29f34e70a5d24ab9ca6eee76b5cd221e99d92cd7bb7de8a50b9a81e91cf7aa24`) |
| Licence | CC BY 4.0 |
| Downloaded | 2 December 2026, through the Zenodo API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `FigTree_run1.tre` | `Cucujiformia_Zenodo_data/MCMC/3-divergence/run1/FigTree.tre` | `ab37b823120ca85aa4f1d9e6756068bebac785ee778c5b9ccf7e441bd8b48914` | 137 | 2.3458 |
| `FigTree_run2.tre` | `Cucujiformia_Zenodo_data/MCMC/3-divergence/run2/FigTree.tre` | `240f2e43b9dde90f6ad2210bb7a7cd2f53c562bb83dacb6d44740dfc9b018b89` | 137 | 2.3451 |
| `mcmc-input-cucujoidea-10.11.txt` | `Cucujiformia_Zenodo_data/MCMC/mcmc-input-cucujoidea-10.11.txt` | `18d63d7d3b805427d6aa3303c665a5f68f8db3ad293d3a3f19d8e142d34fe544` |  |  |
| `mcmctree.ctl` | `Cucujiformia_Zenodo_data/MCMC/mcmctree.ctl` | `7f50e45c3028e4a2250205329e3aa4c02ebea57c4db39d6d370fc9e3ca6c1e34` |  |  |
| `Cucujiformia_134tips_dated_tree_Ma.nwk` | `Cucujiformia_Zenodo_data/LTT_MiSSE/input/Cucujiformia_134tips_dated_tree_Ma.nwk` | `9e454fbf174c7918ecaec927d4c4adf977aacd861aa8313ea8fbcb87165e7cc9` | 134 | 234.2505 |

## Units

`FigTree_run*.tre`: units of 100 Myr (MCMCTree), root 2.35, 137 tips. `Cucujiformia_134tips_dated_tree_Ma.nwk`: Ma, root 234 Ma, 134 tips.

## Notes for scoring

- The 134-tip tree in Ma is the one the authors used downstream. Its labels run genus and epithet together (`Byturusochraceus`); the MCMCTree trees label tips as family, abbreviated genus and epithet (`Cle_Byt_ochraceus`). Mapping needs both.
- `mcmc-input-cucujoidea-10.11.txt` is the input tree with calibrations.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.
