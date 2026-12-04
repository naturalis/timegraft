# cand41: Phasmatodea

| | |
| --- | --- |
| Article | Simon et al. 2019, Frontiers in Ecology and Evolution, doi:10.3389/fevo.2019.00345 (`simon2019phasmatodea`) |
| Deposit | Dryad doi:10.5061/dryad.65492qt, `Supplementary_Archive_2.zip` (SHA-256 `ef216ac4373b90663376f1f820716ee3b7357733f633ee018d1c0545471ed1ec`) |
| Licence | CC0 1.0 |
| Downloaded | 2 December 2026, through the Dryad API |

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `Phas_beast.61.all.me.reduced.tre` | `Supplementary_Archive_2/Phas_beast.61.all.me.reduced.tre` | `2a088f4df06422a80c1cac619104f40f1161f5f45d6169eebbc9b480b2c4e040` | 61 | 211.2262 |

## Units

Ages in Ma (BEAST); root 211.2 Ma.

## Notes for scoring

- 61 tips: 38 Phasmatodea and polyneopteran outgroups. Prune the outgroups before scoring.
- Calibrations to be read from the paper and the archive README.
- Selected in the repository scan of 1 December 2026; see `candidates.tsv` for tier, data and calibrations.

## Calibrations

`calibrations.tsv` is read from the deposited BEAST 1 input file `Phas_beast.61.xml` (Supplementary Archive 2, from the Zenodo copy of the Dryad deposit, record 4008604, 3 December 2026), not from the article: two calibrations sit on other nodes than Table 1 of the article says (*Echinosomicus* on crown Phasmatodea rather than Euphasmatodea, *Eophyllium* on *Bacillus* + *Phyllium*). Windows are the central 95% of the exponential priors. The comparison with TimeTree is in `../../calibrations/cand41.tsv`.
