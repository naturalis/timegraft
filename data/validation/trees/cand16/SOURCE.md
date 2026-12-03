# cand16: Gobiiformes

| | |
| --- | --- |
| Article | Thacker, McCraney & Alfaro 2026, Syst Biol, doi:10.1093/sysbio/syag044 (`thacker2026gobies`) |
| Deposit | Dryad doi:10.5061/dryad.c59zw3rq8 (`thacker2026gobies_data`), file `BEAST.zip` (SHA-256 `965ce3e7568efc12f7522ddebce210f09f70a4d51e34e7496a7d8b78f48f7590`) |
| Licence | CC0 1.0 |
| Downloaded | 1 December 2026, through the Dryad API |

## Files

| File | SHA-256 | Content |
| --- | --- | --- |
| `Gobiiformes270UCE10combined.con` | `c97adc6970808de5063579b152b88ac60f04a470e1b67125805eb1bc2c407299` | Fossil-calibrated BEAST tree combined from three runs on non-overlapping sets of 10 UCE loci; NEXUS with HPD annotations. 270 tips (species name plus voucher, e.g. `Acanthogobius_flavimanus_LACMT000295`); ages in Ma (root 112.8 Ma). The deposit README states it is the same tree as `Gobiiformes75p270calibrated.nwk` used in the paper |

## Notes for scoring

- Dated on 3 x 10 UCE loci with a topology from the full UCE analysis; the root prior is secondary (see `candidates.tsv`).
- Prune any tips outside Gobiiformes before scoring.
