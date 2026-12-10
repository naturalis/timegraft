# Boletales from UNITE, fungal ITS, December 2026

The first real fungal ITS run ([#113](https://github.com/naturalis/timegraft/issues/113)), and the ITS stand-in of Gate 1 (`data/gates/gate-1/GATE.md`, metrics 2d and 2e): all species hypotheses (SHs) of the order Boletales in a UNITE release, run with `marker: its` and a backbone built from the Open Tree of Life and TimeTree. It has no samples: it builds the dated tree, not diversity.

**Licences.** The records come from UNITE and stay under UNITE's terms; cite the release (below) and Abarenkov et al. (2024), *Nucleic Acids Research* 52: D791–D797, https://doi.org/10.1093/nar/gkad1039. TimeTree material (`timetree_cache.json.gz`, TimeTree's ages in the archive and the dated trees derived from them) is **not offered under any licence** and is kept only so that the run can be repeated, as for the Iberian runs ([licences and rights](../../docs/technical/licences.md), #140). Scripts stay under the repository's licence, Apache-2.0.

| File | Contents |
| --- | --- |
| `records.tsv.gz` | The record table the UNITE reader made (`units/records.tsv` of the run): 2,437 records, one per SH; 1,992 of them in 128 named genera, 445 without a genus in UNITE |
| `timetree_cache.json.gz` | The TimeTree and ChecklistBank answers of the run (991); unpacked to `resources/api_cache.json` the run asks neither service again |
| `boletales-reference.tar.gz` | The output folder of the run, without `units/records.tsv` and `units/filtered.tsv`, which the workflow rebuilds. Holds `diagnostics/rooting/` (below) |
| `kmer/` | The choice of the k-mer length for ITS: `compare_k.py`, `genera.tsv` and `summary.tsv` (below) |

## The run

- **Inputs**: UNITE general FASTA release for Fungi of 19 February 2025 (version 10.0), dynamic SHs with singletons, the untrimmed file `sh_general_release_dynamic_s_19.02.2025_dev.fasta` (SHA-256 in `units/source.tsv` of the archive), taxa `order: [Boletales]`; OToL synthesis 16.1 and OTT 3.7.3 (`backbone_build.context: Fungi`); `data/crown_ages/literature.tsv`.
- **Configuration**: `config/config.yaml` with `config/boletales.yaml`, at the ITS defaults: ITSx extraction of ITS2, de novo chimera check, the ITS filter (at least 100 bp, at most 1% ambiguous bases), k-mer distances with k = 8, no unit screening, tolerant outgroup rooting, crown ages from TimeTree or half the stem age.
- **Made** on 10 December 2026 from commit `82d2fa1` of `epic-130-sequence-handling` (#197 merged), on Linux with 2 cores: Snakemake 9.27.2, Python 3.13.18, DendroPy 5.1.3, MAFFT 7.505, VSEARCH 2.30.0, ITSx 1.1.3 with HMMER 3.4. The whole run, backbone included, took about 15 minutes.

To repeat it, place the UNITE file in `resources/unite/` and `timetree_cache.json.gz`, unpacked, as `resources/api_cache.json`, then:

```bash
snakemake --cores 2 --use-conda --configfile config/config.yaml config/boletales.yaml
```

## What came out

**Records and units.** ITSx found ITS2 in 2,428 of the 2,437 records (9 rejected, `no_ITS2`) and the 5.8S in 2,422. The de novo chimera check flagged none, as expected for a curated set with one sequence per SH. The filter rejected 81 more (44 shorter than 100 bp, 37 with too many ambiguous bases), leaving 2,347 records. Of these, 1,925 SHs have a genus (128 genera) and 422 have none in UNITE; of those, nearest-neighbour placement put 222 in the tree and left 200 unplaced.

**Backbone coverage.** Of the 128 genera, 68 are nodes of the synthesis, 9 are attached at the most recent common ancestor of their species, 30 are attached at an enclosing taxon, and 21 are not in OTT 3.7.3 at all, mostly genera described or split off in the last few years (*Suillellus*, *Porphyrellus*, *Hemiaustroboletus* and others); these 21 are left out of the backbone (`genera/missing_from_backbone.tsv`), which has 107 genera. Of the 37 backbone nodes, 13 are dated by TimeTree (10 by the fit, 2 through higher taxa, 1 an outlier of the fit) and 24 by interpolation (16 by pure birth, 8 unresolved in TimeTree).

**Where the backbone fails for fungi.** 28 of the 30 genera attached at an enclosing taxon, all Boletaceae (*Butyriboletus*, *Caloboletus*, *Imleria*, *Neoboletus*, *Rubroboletus*, *Xerocomus* and others), are attached at the class Agaricomycetes, because Boletaceae is not a clade of the synthesis. Their stem age is the age of the backbone root, 159 Ma, and with no TimeTree crown their crown is half of it, about 80 Ma. These ages are artefacts of the attachment, not estimates: in all, 55 genera share the stem age of 159 Ma. The consistency layer's anchoring was developed on animals, where a family that is not a clade of the synthesis is rarer; this is the first thing part 3 of #113 has to look at.

**Crown ages.** 83 genera have a subtree and 24 a single unit. TimeTree gave a crown age for 16 genera (`backbone/crown_ages.tsv`); 7 are used. The other 9 are older than 0.9 of their stem (the upper bound of a crown), in 7 of them older than the stem itself, which points at the stems, not at TimeTree. The other 76 subtrees take half their stem age. So for these fungi the default rule of #42 (TimeTree, else the stem fraction) gives a stem fraction for 92% of genera.

## The k-mer length (`kmer/`)

Within a genus ITS can still be aligned, so the K2P distance on a MAFFT alignment of the genus, with its BioNJ tree, is the reference that k-mer distances stand in for. `compare_k.py` compares k = 6, 7, 8, 10, 12 and 14 with it on the 61 genera with at least 4 units. Rank correlations average the ranks of tied distances, such as pairs at the cap. #113 asked for 8, 10, 12 and 14; 6 and 7 were added because 8, the smallest of those, came out best. Medians over genera:

| k | Rank correlation with K2P | Normalised RF to the K2P tree | Pairs at the cap (mean) |
| --- | --- | --- | --- |
| 6 | 0.84 | 0.49 | 0.0% |
| 7 | 0.85 | 0.46 | 0.0% |
| 8 | 0.84 | 0.48 | 0.2% |
| 10 | 0.83 | 0.50 | 1.4% |
| 12 | 0.81 | 0.55 | 3.7% |
| 14 | 0.80 | 0.59 | 8.0% |

k = 6, 7 and 8 form a plateau: they differ by at most 0.01 in correlation and 0.03 in RF, and none of them is best in every stratum (k = 7 overall and in genera of 30 units or more, k = 6 in genera of 10 to 29 units, k = 8 in genera with a median K2P of 0.05 to 0.15, RF 0.37 against 0.44 and 0.45). Above 8 the agreement falls, most in large and divergent genera: for genera of 30 units or more the RF is 0.54 at k = 8 and 0.69 at k = 14, and 13% of pairs reach the cap at k = 14, as longer k-mers lose their shared words first in the pairs that matter most. Below 8 the within-genus comparison shows no gain, and it cannot show the cost: with 4,096 possible words at k = 6, a 250-bp ITS2 holds a few hundred of them, so unrelated sequences share many by chance, which compresses the larger distances between a genus and its outgroup. **The default stays at k = 8.** Two limits: no genus has a median K2P below 0.05, so the stratum of closely related genera is empty; and 49 of the 61 genera have a median K2P above 0.15, where the reference alignment is itself uncertain, so the comparison says which k agrees best with the alignment, not that either is right.

**The medoid of a unit** (`units.medoid`, k = 8 for every marker) does not matter here: UNITE's general release has one sequence per SH, so every unit is a single record. It stays at k = 8, which is also the marker's k.

## Outgroup signal (`diagnostics/rooting/` in the archive)

`python -m timegraft.rooting_diagnostics --run results/boletales --configfile config/config.yaml config/boletales.yaml --no-variants` on the 83 genus subtrees. The share of ingroup-to-outgroup distances at the cap (`frac_capped_in_out`) has a median of 0 and a mean of 0.8%, and no genus has more than half its outgroup distances capped: the k-mer distances of the outgroup units carry signal (median ingroup-to-outgroup distance 0.34). **No setting for capped outgroups is added.**

The outgroup is not a split with respect to the genus in 40 of the 83 genera (48%), more often the larger the genus (85% of genera with more than 27 units). The tolerant rooting rule roots these on the edge with the fewest units on the wrong side; that so many UNITE genera of Boletales are not clades in their ITS2 trees reflects both the genera (*Boletus* and *Xerocomus* in the broad sense are known not to be monophyletic) and the limits of ITS2 distances between genera. It bears on the screening calibration of part 4.
