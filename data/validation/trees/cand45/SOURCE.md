# cand45: Sphingidae

| | |
| --- | --- |
| Article | Couch et al. 2026, Royal Society Open Science, doi:10.1098/rsos.251697 (`couch2026sphingidae`) |
| Deposit | Dryad doi:10.5061/dryad.m37pvmdg3, `mcmctree_calibrated_tree.tre` (SHA-256 `f6282ceec156cbe40729653253a7c1d2ee9f9f92cad06358744defb3bb9542c1`), `mcmctree_config_step2.ctl` (SHA-256 `120cb7dba878d580219b3b8aac92b25a0f255a4bcf16d031296c50ddcd2be203`), `mcmctree_dated_tree.tre` (SHA-256 `f011c59a6572b5b4c3204c4beed9bd6df8727771590175e368d7cd7989a0cb7e`), `mcmctree_dated_tree_tips_renamed.tre` (SHA-256 `dfa93e855c6fa1657e4c5cc40ee65f373558bfcc33f4f6966001d22964749df9`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `mcmctree_dated_tree.tre` | `(as deposited)` | `f011c59a6572b5b4c3204c4beed9bd6df8727771590175e368d7cd7989a0cb7e` | 338 | 87.4876 |
| `mcmctree_dated_tree_tips_renamed.tre` | `(as deposited)` | `dfa93e855c6fa1657e4c5cc40ee65f373558bfcc33f4f6966001d22964749df9` | 338 | 87.4876 |
| `mcmctree_calibrated_tree.tre` | `(as deposited)` | `f6282ceec156cbe40729653253a7c1d2ee9f9f92cad06358744defb3bb9542c1` |  |  |
| `mcmctree_config_step2.ctl` | `(as deposited)` | `120cb7dba878d580219b3b8aac92b25a0f255a4bcf16d031296c50ddcd2be203` |  |  |

## Units

Ages in Ma (MCMCTree); root 87.5 Ma.

## Notes for scoring

- `mcmctree_dated_tree_tips_renamed.tre` has the cleaned tip names; `mcmctree_calibrated_tree.tre` is the input tree with calibration bounds; `mcmctree_config_step2.ctl` the settings.
- 338 tips.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Dropped (3 December 2026)

The Dryad README describes `mcmctree_calibrated_tree.tre` as the tree "with secondary calibrations included at select nodes": the tree is calibrated on secondary ages only, which fails the calibration criterion of #24 (tier C). The deposited input also cannot be the one run: it holds five distinct windows, repeated, and the root window (76.05 to 102.5 Ma) sits as well on an internal node that the dated tree puts at 41 Ma; 6 of the 9 dated ages lie outside their own windows. The `step1` and `step2` control files differ only in `usedata` and `sampfreq`. cand45 is dropped from the calibration set (Gate 0 file).
