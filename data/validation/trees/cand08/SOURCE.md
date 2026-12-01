# cand08: *Triepeolus* and other Epeolini (Apidae)

| | |
| --- | --- |
| Article | Onuferko, Cardinal & Packer 2026, Syst Entomol 51: e70023, doi:10.1111/syen.70023 (`onuferko2026triepeolus`) |
| Deposit | Dryad doi:10.5061/dryad.qv9s4mwtj (`onuferko2026triepeolus_data`), file `Files_for_BioGeoBEARS_analysis.zip` (SHA-256 `2bd44281695130acc11c4b24efb397fb40ef6dcbee141fbcb6d61aea0cf07305`) |
| Licence | CC0 1.0 |
| Downloaded | 1 December 2026, through the Dryad API |

## Files

| File | SHA-256 | Content |
| --- | --- | --- |
| `BEAST_2_tree_for_BioGeoBEARS.newick` | `fe382cb2c234973b5cfe67ccc6c08d1a200d56a257530f0a2f882efd9949688a` | Dated BEAST 2 tree as read into BioGeoBEARS, unchanged. 86 tips with species names; ages in Ma (root 58.1 Ma) |

The deposit's README places this tree in `BEAST_2_analysis_files.zip`, but that archive holds only the BEAST input, log and matrix; the tree is in `Files_for_BioGeoBEARS_analysis.zip`.

## Notes for scoring

- Point ages only: this Newick has no HPD intervals. The BEAST log (353 MB, in `BEAST_2_analysis_files.zip`) holds the parameter samples, not the trees, so intervals cannot be rebuilt from the deposit.
- It is the version used for biogeography, so check against the paper's Figure 2 that no tips were pruned or renamed for that analysis.
- Outgroups (other epeoline genera; *Brachynomada* at the root) must be pruned.
