# cand21: Fungi (kingdom-wide timetree)

| | |
| --- | --- |
| Article | Szánthó et al. 2025, Nat Ecol Evol 9: 1989–2001, doi:10.1038/s41559-025-02851-z (`szantho2025fungi`) |
| Deposit | figshare "Supplementary Data Files: 'A timetree of Fungi dated with fossils and horizontal gene transfers'", article 28046594, file `Data.zip` (SHA-256 `6ad0c25f3c6184a291e11267ff0aa0e9b1059523d3fea4ae1d59e11992b7c28a`) |
| Licence | CC BY 4.0 |
| Downloaded | 1 December 2026, through the figshare API |

## Files

All from `Data/Chronograms/Four_chronogram_sets/` in `Data.zip`, unchanged. The analyses ran in MCMCDate; ages are in Ma.

| File | SHA-256 | Content |
| --- | --- | --- |
| `default.timetree.tree.combined` | `c4630f5ac510910dfa84b21c35766bc8210120001a2b8072e261bd2c2b11dac0` | NEXUS chronogram of the 'Default' analysis, with mean ages as branch lengths and `age_95%_HPD` per node. The main tree to score against |
| `default.timetree.ages.summary` | `e2d8431a52562325a970361a1b28bf2e04050d21e87cbe2213f270b322c54dd8` | Per-node mean, variance, range and 95% interval of the 'Default' ages |
| `short_toFull_speciesNames.tsv` | `9a8a9ceb3ea2003bc64ee4ec2740f9294ab059feaf4644c291fe420368cbc4e8` | Key between species names and the four-letter tip codes. Column 1 is the species name (`Laccaria_bicolor`), column 2 the code used in the trees (`Lbic`); no header. Look codes up in column 2. Identical across the four sets |
| `PSEconstraintA.timetree.tree.combined` | `248c4325b232266fc93f21ca011a95e267ce8f4698622591c1e7c8574c285f93` | Chronogram with gene-transfer constraint A |
| `PSEconstraintsBC.timetree.tree.combined` | `1192e78e21b0fd5576cf53dd5b332a78457f23a985219bbca563e1355f15a9ea` | Chronogram with gene-transfer constraints B and C |
| `PSEA_calib.timetree.tree.combined` | `b94ca17d127efec9dd5cda569ba884651030283320e443426eea660b2955722f` | Chronogram with constraint A plus an extra calibration |

The three constraint sets are the authors' sensitivity analyses; together with 'Default' they bracket the ages the paper reports.

Not committed: alignments, gene trees, model adequacy tests and the per-node probability tables, which are only needed to rerun or reanalyse.

## Notes for scoring

- Tips are genome species across all of Fungi, with plants, animals and other eukaryotes as outgroups (e.g. `Atha`, *Arabidopsis thaliana*). Prune everything outside Fungi.
- Useful for class and order depths only (see `candidates.tsv`); within-family sampling is a handful of genomes at most.
- This study is in OpenTree's phylesystem (`ot_3138`) but not in synthesis 16.1.

## Calibrations

`calibrations.tsv` transcribes the calibrations of the 'Default' analysis from Supplementary Information 1 of the article (MOESM4, 3 December 2026): each node is the MRCA of the two species the source names; calibrations on the same node (5 and 6, 7A and 7B, 22A and 22B, 24A and 24B) are joined into one window; 7A and 7B name different pairs that resolve to the same node in the dated tree. The 17 relative constraints from gene transfers are not node ages and are not listed. The comparison with TimeTree is in `../../calibrations/cand21.tsv`.
