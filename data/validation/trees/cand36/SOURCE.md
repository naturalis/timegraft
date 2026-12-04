# cand36: Anthozoa

| | |
| --- | --- |
| Article | McFadden et al. 2021, Systematic Biology, doi:10.1093/sysbio/syaa103 (`mcfadden2021anthozoa`) |
| Dated tree | Quattrini et al. 2020, Nature Ecology & Evolution, doi:10.1038/s41559-020-01291-1 (`quattrini2020anthozoa`): the same 238-taxon BEAST analysis, deposited with that article |
| Deposit | figshare doi:10.6084/m9.figshare.12363953.v1, `FinalTrees.zip` (SHA-256 `1a3512727c877b15b7ef244bfd45dbfc6a840addb11ea4b94d76b238e924af2f`) and `BEAST_xml.zip` (SHA-256 `48d801b15991dc0c3c46456c64d9ed259ac3f01f93ccc260f30854f6ddd266dd`) |
| Licence | CC BY 4.0 (DataCite record; the figshare API gives none) |
| Downloaded | 4 December 2026, from figshare |

McFadden et al.'s own Dryad deposit (doi:10.5061/dryad.d51c5b00j) holds figures and tables only; its Table S1 says that all trees are in Quattrini et al. (2020) or on this figshare record. Both articles report the same dating (Anthozoa 648 to 894 Ma; MCC root 794 Ma), so the tree is recorded under cand36 and not as a new candidate.

## Files

| File | From | SHA-256 | Tips | Root height |
| --- | --- | --- | --- | --- |
| `MCC.withlabs.final.nex` | `FinalTrees/MCC.withlabs.final.nex` | `88b2c8823d9555de42a10234cb74fb4a834c7df14e420f9ab28826990999ab79` | 238 | 794.4 |

## Units

Ages in Ma (BEAST 2, 25 clock-like loci); root 794.4 Ma.

## Calibrations

`BEAST_xml/clockloci_final2.xml` (not committed) holds seven MRCA priors, all exponential with an offset, on monophyletic taxon sets of sample codes (`ANT13a`, `amilmask`). The dated tree has species names instead, and the deposit has no table from codes to names. Each taxon set is a monophyletic clade of the same size in the MCC tree, found from one member named in the authors' R code (Acropora, Caryophylliidae, Dendrophylliidae, *Heliopora*, Keratoisidinae, *Oculina*); `calibrations.tsv` lists those clades by tip name, with each prior's central 95% (2.5th to 97.5th percentile), as `beast_window()` gives for a parsed XML. The XML names no fossils. Quattrini et al. (2020, Methods) state that the six node offsets (55.8, 160, 127, 136, 16, 56 Ma) are fossil calibrations listed in their Supplementary Table 5, chosen only where diagnostic characters other than sclerites tie the fossil to an extant lineage, and that the root offset (520 Ma) is the earliest confirmed Cambrian cnidarian. Prior means are 10% of the offset, 20% for Keratoisidinae; the article gives 11% for the root (57.2 Ma), the XML 60 Ma.

## Tip labels

Misspelt labels are corrected before name resolution (`CAND36_FIXES` in `map_tips.py`): *Alicia sansibarensis*, *Sagartia troglodytes*, *Porites divaricata*, *Siderastrea siderea*, *Agaricia lamarcki*, *Meandrina meandrites*, *Pocillopora damicornis*, *Discosoma sanctaehelenae*, *Ceriantheomorphe brasiliensis*; `n._sp.` labels are kept at genus.

## Notes for scoring

- Ingroup: Anthozoa (Octocorallia and Hexacorallia, 234 tips); four medusozoans are the outgroup.
- 25 UCE and exon loci were dated; no mitochondrial genes, so no COI in the dated matrix.
