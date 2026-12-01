# cand03: *Lathrobium* (Staphylinidae)

| | |
| --- | --- |
| Article | Tokareva, Hansen & Żyła 2027 (online September 2026), Mol Phylogenet Evol 226: 108737, doi:10.1016/j.ympev.2026.108737 (`tokareva2026lathrobium`) |
| Deposit | figshare "MCMCTree dating analysis runs files", doi:10.6084/m9.figshare.33140054.v1 |
| Licence | CC BY 4.0 |
| Downloaded | 1 December 2026, through the figshare API |

## Files

| File | SHA-256 | Content |
| --- | --- | --- |
| `lathrobium_dated_r1.nwk` | `792de65e996fabd96d5e5e84ddecf1cece3a5f2e3a3aca7c2a32f6dc994ac724` | Dated tree of run 1: the "Species tree for FigTree" line (line 291) of `lathrobium_dating.mcmctree-r1.out`, unchanged. 85 tips; branch lengths are posterior mean times, nodes carry `[&95%HPD={lower, upper}]` |
| `lathrobium_dated_r2.nwk` | `c251933ddb7938db4ac32db02c56a64901c8ca5e309665c642f21e9bb59b428d` | The same from run 2. Same topology as run 1; root age 1.627 against 1.626 |
| `lathrobium_dating.mcmctree-r1.out` | `71bd7a4732eb08f44ebb0530cfcc6b0be1bdd0630b8838dee2e90a6ef96b4c61` | Full MCMCTree output, run 1 (node ages with equal-tail and HPD intervals) |
| `lathrobium_dating.mcmctree-r2.out` | `2590b5393664b7be0a64f78def9a63eafe4d1274c90f28ddcf54ecff90e463e9` | Full MCMCTree output, run 2 |
| `lathrobium_dating.mcmctree.ctl` | `f415bf1867ae69c7851b26b280a2bd5a42bea1877b84512cbf7dbfd109550fe1` | Control file: approximate likelihood, independent rates, birth–death prior |
| `lathrobium_dating.rooted.nwk` | `144438db1d04dae695c90ba3189a0d747893b762138ca0a8e28096e3ad114904` | Input tree with the calibrations as MCMCTree bounds, e.g. `'B(0.943,0.997,0.025,0.025)'` |

**Time unit: 100 million years.** The control file sets `RootAge = 1.65`, and the calibration bounds in the input tree are in the same unit. Multiply ages by 100 for Ma.

Not committed: the two MCMC logs (1.3 GB each) and the Hessian, which are only needed to rerun the analysis.

## Notes for scoring

- This is the UCE chronogram. The paper also dated COI trees from it; those must not be used (see `candidates.tsv`).
- Tips are phased UCE alleles, with a `_0` suffix on every label, and many carry specimen codes (`l_geminum_d221_0`). Mapping them to species and BINs needs the specimen table of the paper; the COI barcodes of the same specimens are in BOLD project DS-LATHRO.
- Outgroups (other genera; the root is the Paederinae–Staphylininae split) must be pruned.
