# cand10: Vespidae

| | |
| --- | --- |
| Article | Zheng et al. 2026, Syst Entomol, not yet in Crossref (`zheng2026vespidae`) |
| Deposit | Dryad doi:10.5061/dryad.ns1rn8q7w (`zheng2026vespidae_data`), file `Supplementary.zip` (283 MB, SHA-256 `b4d60d3c02652652e6e70db4b70be8ea2d8b814bfa3c30215828622991b81bba`) |
| Licence | CC0 1.0 |
| Downloaded | 1 December 2026, through the Dryad API |

## Files

All from `Supplementary/` in `Supplementary.zip`, unchanged apart from the two renamed tables.

| File | SHA-256 | Content |
| --- | --- | --- |
| `Figtree_run1.tre` | `935bb3538322f106a69143ec368de5ad3d6cea8392b53c0580bfeafb53fc6942` | MCMCTree chronogram, run 1 (the dated tree to score against). 85 tips coded between `G01` and `G89`, with `G10`, `G46`, `G60` and `G74` unused (the USCO name table has the same 85 codes; the UCE table has 64, up to `G66`); the outgroups are `G63` to `G66`; branch lengths are posterior mean times, nodes carry `[&95%HPD={lower, upper}]` |
| `Figtree_run2.tre` | `369694b0186fdc96ab39a2fffa0fe77685d0eb5922370b3b71e34da3c6f33bab` | Run 2, for convergence; same root age (1.673) as run 1 |
| `FigTree_excluding_node1.tre` | `898088b770374f0a14f45ed489383aff3e57d254a03c4bb373e6e214454985f7` | Leave-one-out sensitivity run without calibration 1 |
| `FigTree_excluding_node2.tre` | `efd63cf996797eff419b0136bb81801b8e5a1be16b04583a13ac57d4ee4f17dd` | Leave-one-out sensitivity run without calibration 2 |
| `FigTree_excluding_node3.tre` | `46628f9103719f8f2516689db360311e881fe10dc3a15a8405560f7c2475f50a` | Leave-one-out sensitivity run without calibration 3 |
| `FigTree_excluding_node4.tre` | `8ff6968f30dbe75bae0c54421ed192b9ef927671ff7e0eb5e1918e1f2790466f` | Leave-one-out sensitivity run without calibration 4 |
| `FigTree_excluding_node5.tre` | `3162e68f0c7caf33c25c027780f5e86ca70a81323cdf8f5bbd2d8afb5dd64f86` | Leave-one-out sensitivity run without calibration 5 |
| `FigTree_excluding_node6.tre` | `1a7fb952d4019bf27e86eda40e515e95dced6ecc598c3f51534151b12f1d76ba` | Leave-one-out sensitivity run without calibration 6 |
| `FigTree_excluding_all_node.tre` | `44e9112fc0d4e0e3c063e4009e8343c14d9128286455d8a34bbd01bb46d77e34` | Sensitivity run keeping only the root calibration |
| `species_names_USCOs.txt` | `a03114fe79b9eabf1076d3e38b14e0066cab111ce0ebfc225ff90f3cd471c496` | Key from tip codes to species for the USCO data set (85 rows); the dated trees use these codes. Renamed from `Species names corresponding to USCOs.txt` |
| `species_names_UCEs.txt` | `d3aee376025f6cc50cf66ab321a83c24f8ac5c32ded9c771a262778e3d4f3474` | The same for the UCE data set (64 rows), for reference. Renamed from `Species names corresponding to UCEs.txt` |

**Time unit: 100 million years** (root 1.673, about 167 Ma with the four bee outgroups). Multiply by 100 for Ma.

Not committed: the alignments, undated ML and ASTRAL trees, and concordance factors in the same archive.

## Notes for scoring

- The name table writes codes without zero padding (`G1`), the trees with it (`G01`); normalise before matching.
- The seven sensitivity runs show how far ages move with each calibration left out, which is the spread to expect when timegraft's own calibrations differ.
- The four bee outgroups must be pruned: `G63` *Andrena bicolor*, `G64` *Apis mellifera*, `G65` *Andrena camellia* and `G66` *Megachile ligniseca* (Andrenidae, Apidae, Megachilidae). Match on the codes the tree contains rather than assuming a contiguous range.

## Calibrations

`calibrations.tsv` transcribes the calibrations from the article (PDF supplied on 3 December 2026). The comparison with TimeTree is in `../../calibrations/cand10.tsv`.
