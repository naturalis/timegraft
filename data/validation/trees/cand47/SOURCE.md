# cand47: Formicidae: Crematogastrini

| | |
| --- | --- |
| Article | Blaimer et al. 2018, Insect Systematics and Diversity, doi:10.1093/isd/ixy013 (`blaimer2018crematogastrini`) |
| Deposit | Dryad doi:10.5061/dryad.121b453, `Treefiles.zip` (SHA-256 `6613a98bf479ec80fce99f939748f0580edd7baa50d2f011e2f919eb82a93f86`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `UCE-50-best-CP_MCC_tree.tre` | `Treefiles/Crematogastrini_BEAST2_UCE-50-best-CP_MCC_tree[Figure_S3]tre.tre` | `385c6f6147c92acfb759acdfcc47a365462c41b3ef0d7213ac62c2dafbb8cfc9` | 155 | 85.7738 |
| `UCE-50-best-ST_MCCtree.tre` | `Treefiles/Crematogastrini_BEAST2_UCE-50-best-ST_MCCtree[Figure_S4].tre` | `da2340a9d125eb9a89ffc1dd944594e912fcd5715d7bc5c159f3436aa4622508` | 155 | 86.2904 |
| `UCE-50-random1_MCC_tree.tre` | `Treefiles/Crematogastrini_BEAST2_UCE-50-random1_MCC_tree[Figure_S5].tre` | `c08bfc64e1ad5d1f81fa2c65bd19845db18214753000b8699f82e9090ed86b51` | 155 | 81.8443 |
| `UCE-50-random2_MCC_tree.tre` | `Treefiles/Crematogastrini_BEAST2_UCE-50-random2_MCC_tree[Figure_S6]..tre` | `c7bdb31528e15fe2a7074cdd3ad1b469efc72e731c42e36c6966c3e5b7386697` | 155 | 86.1759 |

## Units

Ages in Ma (BEAST 2); root about 82 to 86 Ma.

## Notes for scoring

- Four MCC trees, each from a different set of 50 UCE loci (best clock-like by two criteria, and two random sets).
- 155 tips.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Calibrations

The calibrations are read from the BEAST 2 input of the run scored here, `Crematogastrini_BEAST2_50best-CP_37part.xml` in `SequenceDataMatrices.zip` of the Dryad deposit (4 December 2026; not committed). Six of the seven priors have `useOriginate="true"` and so sit on the stem of their genus. The comparison with TimeTree is in `../../calibrations/cand47.tsv`.
