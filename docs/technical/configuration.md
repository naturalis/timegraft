# Configuration

All settings live in `config/config.yaml`, which runs the toy example as shipped. For your own runs, keep that file and put the settings that differ in a second file:

```bash
snakemake --cores 8 --configfile config/config.yaml my_run.yaml
```

Nested blocks are merged, so a second file only needs the keys it changes.

Many defaults were set by judgement and checked only on the Iberian COI run. The [constants register](constants.md) lists every numeric setting with its value, its origin (literature, measured, convention or technical), whether it was set before or after the first Iberian results, and whether it shapes the default tree ([#137](https://github.com/naturalis/timegraft/issues/137)). Calibrating thresholds per class on groups set aside for calibration is [#83](https://github.com/naturalis/timegraft/issues/83).

## Inputs

| Key | Meaning |
| --- | --- |
| `records` | Record table, tab-separated: `record_id`, `unit_id`, `genus`, `sequence`; optionally `family`, `order`, `class`, `phylum` (used by the validation and the genetic code) and `genetic_code` (an NCBI table number that overrides the lookup for that record) |
| `bcdm.path` | A BOLD data package (BCDM, TSV or Parquet). When set, it replaces `records` |
| `bcdm.marker`, `bcdm.taxa`, `bcdm.countries` | Filters applied to the BOLD package: marker code, `rank: [names]`, `country/ocean` values |
| `unite.path` | A UNITE release: the general FASTA release (plain, gzipped or a zip holding one FASTA file; [#113](https://github.com/naturalis/timegraft/issues/113)). When set, it replaces `records`; not together with `bcdm.path`. Species hypotheses (SH) become units, accessions records, and UNITE's classification fills the ranks; ranks UNITE leaves open (`Incertae_sedis`, `unidentified`) are left empty, so such units have no genus. For ITS extraction use the untrimmed file (`..._dev.fasta`), which still has the flanks ITSx finds the regions by |
| `unite.taxa`, `unite.max_per_unit`, `unite.release` | Filters on UNITE's ranks (`rank: [names]`, all must match), at most this many records per SH (UNITE's general release has one per SH), and the release written to `units/source.tsv` (default: the date in the file name) |
| `backbone` | A dated, ultrametric Newick tree in millions of years with one tip per genus. Ignored when `backbone_build.enabled` is true |
| `crown_ages` | Optional table of known crown ages (Ma), the place for literature values: `genus` and any of `crown_age` (a point age, used as given), `crown_age_min` and `crown_age_max` (bounds on the crown age); other columns, such as a reference, are ignored. See [crown ages and rates](#crown-ages-and-rates). A starting table is in `data/crown_ages/literature.tsv` |
| `samples` | Optional table `sample`, `unit_id`, `abundance`; enables diversity metrics |
| `asvs`, `asv_table` | Optional ASV sequences (FASTA) and table `sample`, `asv_id`, `reads`, instead of `samples` |
| `validation.reference_tree` | Optional trusted tree whose tips are unit ids; enables the validation step |

## Building the backbone

| Key | Default | Meaning |
| --- | --- | --- |
| `backbone_build.enabled` | `false` | Build the backbone instead of reading `backbone` |
| `backbone_build.source` | `static` | `static`: OToL release files; `api`: OToL web API |
| `backbone_build.synthesis`, `.taxonomy` | `opentree16.1`, `ott3.7.3` | Release versions |
| `backbone_build.context` | `Metazoa` | Taxon to match genera in, to avoid homonyms (`Fungi` for ITS) |
| `backbone_build.per_side` | 2 | Taxa per child clade sent to TimeTree for each node, one per genus. Since [#210](https://github.com/naturalis/timegraft/issues/210) every candidate id is first asked on its own, and only taxa TimeTree holds (or an ancestor it holds in their place, where NCBI lineages show it stays within the side) are sent |
| `backbone_build.species_per_genus` | 3 | Species of a genus tried before the genus itself |
| `backbone_build.max_genera` | 25 | Genera of a child clade tried before its enclosing taxa stand in ([#210](https://github.com/naturalis/timegraft/issues/210)) |
| `backbone_build.crown_ages_from_timetree` | `true` | Estimate genus crown ages from TimeTree species |
| `backbone_build.root_age` | | Root age in Ma, only needed if TimeTree cannot date the root |
| `backbone_build.interpolation` | `pure_birth` | Ages for nodes TimeTree does not date: `pure_birth`, by the number of genera in the full clade in the synthetic tree (static source only; otherwise `even`), or `even`, spaced evenly as in BLADJ ([results](../science/results/2026-11-interpolation.md)) |
| `backbone_build.synthesis_support` | `true` | Static source only: record per backbone node how many source trees of the synthesis support or conflict with it; downloads the synthesis `annotations.json` ([provenance](provenance.md)) |
| `backbone_build.upgrade_cache` | `true` | Ask TimeTree again for the evidence behind answers cached by versions before #47, keeping the cached ages ([provenance](provenance.md)) |
| `backbone_build.col.enabled` | `true` | Resolve genera in the Catalogue of Life and derive NCBI and OTT ids from it ([provenance](provenance.md#catalogue-of-life-as-identifier-hub), #48) |
| `backbone_build.col.release` | `316691` | ChecklistBank dataset key of the COL release (COL26.10 XR); an alias such as `3LXR` follows the latest release |
| `backbone_build.col.join` | `col` | `col`: send a genus to TimeTree with COL's NCBI id where it is one of the ids OTT holds for it, or OTT has none; `ott`: always OTT's |
| `backbone_build.col.species` | `false` | Also resolve every species name of the records (`backbone/col_species.tsv`) |
| `backbone_build.col.workers` | 4 | Concurrent requests to ChecklistBank |
| `backbone_build.ages.method` | `fit` | Resolving conflicting TimeTree ages: `fit` (all together, weighted by their evidence, ages decreasing towards the tips) or `precedence` (drop an age not younger than its dated ancestor; before #52) ([provenance](provenance.md#backbone-ages-from-a-weighted-fit)) |
| `backbone_build.ages.fit.sigma_floor` | 0.1 | Smallest uncertainty of a calibration (standard deviation of its log age) |
| `backbone_build.ages.fit.sigma_single` | 0.5 | Uncertainty of an age from a single study estimate |
| `backbone_build.ages.fit.higher_taxa_factor` | 2.0 | Uncertainty multiplier for ages through enclosing taxa |
| `backbone_build.ages.fit.taxonomy_only_factor` | 1.5 | Uncertainty multiplier for nodes no source tree of the synthesis supports |
| `backbone_build.ages.fit.huber_k` | 1.5 | Calibrations further than this many sigma from the fit are down-weighted |
| `backbone_build.ages.fit.outlier_z` | 3.0 | ... and reported as outliers beyond this |
| `backbone_build.ages.fit.min_gap` | 0.01 | Smallest step in age per edge between calibrated nodes, as a share of the older age |
| `backbone_build.ages.requery.mode` | `classify` | Re-query conflicting nodes with disjoint picks and classify the conflict: `classify`, a diagnostic for reviewers on which no age depends; `off`. (`apply`, which let a re-query age replace the first, was removed in #86: the fit already discounts the calibrations it replaced; see [provenance](provenance.md#re-querying-conflicting-nodes), #53) |
| `backbone_build.ages.requery.z_trigger` | 2.0 | Re-query calibrations this many sigma or more from the fit |
| `backbone_build.ages.requery.ratio_trigger` | 1.5 | ... and both nodes of a precedence conflict of this ratio or more |
| `backbone_build.ages.requery.move` | 1.25 | A re-query age within this factor of the first counts as the same |
| `backbone_build.ages.requery.attempts` | 3 | Disjoint pick sets to try until TimeTree finds taxa on two sides |
| `backbone_build.ages.timetree_time.use` | `replace` | Which of TimeTree's two times a calibration uses: `replace` (its summary over studies, but its adjusted time where the two differ by more than `factor`), `raw` (the summary; before #108), `adjusted` (the adjusted time throughout) or `downweight` (the summary, with less weight where they differ) ([provenance](provenance.md#backbone-ages-from-a-weighted-fit), #108) |
| `backbone_build.ages.timetree_time.factor` | 1.5 | `replace`, `downweight`: the two times differ by more than this factor |
| `backbone_build.ages.timetree_time.sigma_factor` | 3.0 | `downweight`: multiply the calibration's sigma by this |
| `backbone_build.ages.node_check.mode` | `report` | Whether each TimeTree answer dates the intended node, from NCBI lineages: `report` (only record the outcome in `node_ages.tsv`), `reject` (answers dating a wider or narrower node are not used; the node is interpolated; it makes ages depend more on which genera are sampled, so it is not the default) or `off` ([provenance](provenance.md#backbone-ages-from-a-weighted-fit), #108) |
| `backbone_build.reference.mode` | `off` | Date backbone nodes by matching a dated reference tree, such as TimeTree's, by content (#118; [provenance](provenance.md#backbone-ages-from-a-reference-tree)): `match` (a node the reference holds with the same genera takes its time; the others are queried as before), `only` (the others are interpolated, with the reason as their source) or `off` |
| `backbone_build.reference.raw`, `.adjusted` | none | The reference tree as Newick, branch lengths in Ma, species or genus names as tips: `raw` with the summary times, `adjusted` (optional) the same tree smoothed to be ultrametric, whose time of a matched node is its adjusted time under `ages.timetree_time` |
| `backbone_build.ages.node_check.probes` | 3 | Genera to add, one at a time, to test an unnamed TimeTree answer |
| `backbone_build.crown_query.basis` | `sampled` | TimeTree crown ages of the species sampled in the run (`sampled`) or of the whole genus in OTT (`global`; before #54) ([provenance](provenance.md#crown-ages-from-the-sampled-species)) |
| `backbone_build.crown_query.min_sampled` | 2 | Sampled species with an NCBI id needed; with fewer, the global crown |
| `backbone_build.crown_query.single_species` | `none` | A genus sampled with one species: no TimeTree crown (`none`) or the global one (`global`) |
| `backbone_build.anchoring.rule` | `majority` | Genera that are not a node of the synthesis: `majority` (smallest clade with more than `share` of their species) or `mrca` (MRCA of all; before #51) ([provenance](provenance.md#anchoring-genera-that-are-not-a-node-of-the-synthesis)) |
| `backbone_build.anchoring.share` | 0.5 | Share of the species the anchor clade must hold, more than; at least 0.5 and below 1 |
| `backbone_build.anchoring.min_species` | 3 | Fewer species in the synthesis: the MRCA |
| `backbone_build.anchoring.prefer_sampled` | `true` | Anchor on the species in the run's records rather than all species in OTT |
| `backbone_build.anchoring.min_sampled` | 2 | Sampled species needed in the synthesis to use them |
| `backbone_build.concordance.enabled` | `true` | Placement concordance: `backbone/concordance.tsv`; needed for re-anchoring ([provenance](provenance.md#placement-concordance), #49) |
| `backbone_build.concordance.flag_level` | `class` | A lineage or merged-id check fails when the lineages part at this rank or higher: `family`, `superfamily`, `order`, `class`, `phylum`, `kingdom` |
| `backbone_build.concordance.max_share` | 0.0 | The barcode-neighbour check fails when at most this share of the cross-genus hits is in a phylum of the backbone sisters |
| `backbone_build.concordance.min_hits` | 5 | Hits needed for the barcode-neighbour check |
| `backbone_build.concordance.min_flags` | 2 | Failed checks needed to flag a genus |
| `backbone_build.concordance.lineage_alone_level` | `class` | The lineage check flags a genus on its own when the lineages part at this rank or higher; `off` keeps the two-check rule. In the gate of #56 the lineage check failed for all 240 injected errors, and in the clean Iberian run it fails at class level or above only for *Onchidella*; most wrong matches that leave no second NCBI id behind can fail no other check. With `class`, all 120 name-only errors of the gate are flagged (29 with `off`) and no other genus is ([provenance](provenance.md#placement-concordance), [#71](https://github.com/naturalis/timegraft/issues/71)) |
| `backbone_build.reanchor.mode` | `apply` | Move genera that placement concordance flags, before dating: `apply`; `report` (decide and record only); `off` ([provenance](provenance.md#re-anchoring-flagged-genera), #50) |
| `backbone_build.reanchor.min_severity` | `class` | Only move genera whose lineages part at this rank or higher |
| `backbone_build.reanchor.check_ids` | `true` | Date a moved genus only with NCBI ids whose NCBI lineage agrees with its new place below `min_severity`; the others (such as species of another animal that OTT merged into the genus) are dropped ([provenance](provenance.md#re-anchoring-flagged-genera), #69) |
| `backbone_build.reanchor.within_target` | `majority` | Where within the target taxon a moved genus is attached: `majority`, at the majority clade of its species that the synthesis places inside the target (with the `anchoring` settings; the target's node where there are none); `off`, at the target's node, as before ([provenance](provenance.md#re-anchoring-flagged-genera), #70) |
| `backbone_build.reanchor.species_by_name` | `true` | Where none of the species under a moved genus's matched taxon is inside the target, use the species named after the genus that OTT places within the target, for the attachment and for the NCBI species ids it is dated with (with or without `check_ids`); `false`: the target's node, as with #70 alone ([provenance](provenance.md#re-anchoring-flagged-genera), #101) |
| `backbone_build.reanchor.overrides` | | Curated table (`genus`, `action` `reanchor` or `keep`, `target`, `source`, `note`), e.g. `config/placement_overrides.tsv` |
| `backbone_build.cache` | `resources/api_cache.json` | Cache of TimeTree answers; keep it between runs |

## General settings

| Key | Default | Meaning |
| --- | --- | --- |
| `marker` | `coi` | Which block under `markers` to use |
| `outdir` | `results/toy` | Output directory |
| `n_shards` | 4 | Parallel jobs for the genus subtrees |
| `rooting.rule` | `tolerant` | `tolerant`: root on the edge with the fewest units on the wrong side; `strict`: the genus must be a clade with respect to the outgroup, else the fallback is used |
| `rooting.n_outgroup` | 10 | Outgroup units per genus. A top-level `n_outgroup` (the setting before #19) still overrides it |
| `rooting.outgroup_choice` | `spread` | `spread`: in turn from the genera of the nearest sister clades, longest sequences first; `sister`: the first units by id of the sister genus (before #19) |
| `rooting.outgroup_levels` | 3 | `spread`: how many sister clades to draw from, going up the backbone |
| `rooting.fallback` | `mad` | Without an outgroup, or when the strict rule fails: `mad` (minimal ancestor deviation) or `midpoint` |
| `rooting.uncertainty` | `true` | Record per genus how uncertain the root is and how much the crown age and PD depend on it (the `root_*`, `crown_age_min`/`_max` and `pd_rel_range` columns of `provenance.tsv`, [#34](https://github.com/naturalis/timegraft/issues/34)). Off leaves those columns empty and saves the extra dating of each alternative root |
| `rooting.misplaced_action` | `keep` | Units of a genus that the root puts among the outgroup (`misplaced` in `provenance.tsv`): `keep` them in the subtree, or `set_aside`: build the subtree once more without them, list them in `misplaced_set_aside` and place them later like units set aside by screening (reason `screen_root_misplaced`). Units misplaced in the rebuilt tree are kept, and so are all units of a genus that would be left with fewer than two. On the Iberian run, `set_aside` would rebuild 164 of the 188 genera with such units (24 would keep them), change 37 crown ages by more than 10% (7 by more than a factor 1.5, mostly younger), and leave 1 of those 18 crowns that depend strongly on the root ([analysis](../../data/iberia/consistency/README.md#rooting-75), [#75](https://github.com/naturalis/timegraft/issues/75)) |
| `max_records_per_unit` | 50 | Records considered when choosing a unit's representative |
| `genus_agreement` | 0.8 | Share of a unit's records that must agree on its genus |
| `prune_empty` | `true` | Drop backbone genera without units |
| `place_unassigned_units` | `true` | Place units without a usable genus next to their nearest unit |
| `replicates.n` | 0 | Number of replicate trees of a tree set ([#142](https://github.com/naturalis/timegraft/issues/142), epic [#129](https://github.com/naturalis/timegraft/issues/129)). 0 builds the point tree only, and every output is as before. With n > 0 the point tree is still built and stays the default output; the replicates are stored by parts under `replicates/` ([outputs](running.md#tree-sets)) |
| `replicates.seed` | 1 | Run seed. Each replicate, and each genus within it, derives its own seed from it, so that one genus can be redrawn without changing any other and a replicate does not depend on the order genera are processed |
| `replicates.sources` | `{}` | Sources of uncertainty to sample, each `true` or `false`; a source that is off gives its central value, so with none on every replicate equals the point tree. Backbone ([#143](https://github.com/naturalis/timegraft/issues/143)): `backbone_timetree` (per calibration, TimeTree's raw or adjusted time and an age around it; all ages refitted; needs a built backbone and `ages.method: fit`), `backbone_interpolation` (the age of each node TimeTree does not date, around its pure-birth position; needs a built backbone), `backbone_polytomies` (a random resolution of each polytomy). Genus subtrees ([#144](https://github.com/naturalis/timegraft/issues/144)): `genus_crowns` (each crown age between its bounds, or around TimeTree's crown), `genus_roots` (one of the other plausible roots of each genus, all equally likely), `genus_rate` (one factor on every genus's substitution rate per replicate), `genus_topologies` (one bootstrap tree of each genus built with `tree: ml`, in place of `genus_roots` for that genus; [#149](https://github.com/naturalis/timegraft/issues/149)). Placement ([#146](https://github.com/naturalis/timegraft/issues/146)): `placement_stems` (where along its genus's stem a unit placed there after grafting branches off, uniformly, instead of halfway). A name that is not a known source is refused. Values may be given as text (`"2"`, `"true"`), as Snakemake's `--config` passes them ([what each draws](provenance.md#tree-sets-draws-and-seeds)) |
| `replicates.timetree_crown_sigma` | 0.4 | `genus_crowns`: standard deviation of the log of a crown age drawn around a TimeTree crown, cut at `cap_fraction` of the stem and symmetrically below. TimeTree gives no interval for a genus crown, so this is the median draw spread of the backbone calibrations younger than 30 Myr, as calibrated on held-out ages ([#145](https://github.com/naturalis/timegraft/issues/145)) |
| `replicates.crown_distribution` | `exponential` | `genus_crowns`: how a midpoint crown is drawn between the barcode age and the bound the midpoint is taken against. `exponential`: offset at the barcode age and cut at the bound, its mean solved so that its median is the point crown (the offset exponential BEAST users give a calibration with a hard minimum; Ho and Phillips 2009). `log_uniform`: every factor of the range equally likely. Both have the point crown as median. Where TimeTree's genus crowns fall in that range fits the exponential far better (AIC 24.7 lower, [#145](https://github.com/naturalis/timegraft/issues/145)) |
| `replicates.rate_range` | 1.9 | `genus_rate`: the factor on every genus's rate is drawn log-uniformly between 1 / `rate_range` and `rate_range`; 1.9 around 0.0115 gives 0.0061 to 0.0219 per lineage per Myr, spanning published arthropod COI rates ([#145](https://github.com/naturalis/timegraft/issues/145)) |
| `replicates.stem_floor` | `true` | Backbone draws give no genus a stem younger than its crown's lower bound over `crown_age.cap_fraction`, so that a drawn backbone leaves room for the crown the barcodes allow; the backbone draws then wait for the genus step. On the reference run this ends the squeezing of 77 genera per replicate and changes PD intervals by under half a percentage point ([#146](https://github.com/naturalis/timegraft/issues/146)) |
| `replicates.sigma_scale` | 1.0 | `backbone_timetree`: every calibration's draw spread times this ([#145](https://github.com/naturalis/timegraft/issues/145)) |
| `replicates.interval_sigma_factor` | 1.75 | `backbone_timetree`: the draw of a calibration whose fitted sigma comes from TimeTree's confidence interval is this much wider, as that interval treats the studies behind it as independent ([#145](https://github.com/naturalis/timegraft/issues/145)) |
| `replicates.higher_taxa_sigma_factor` | 1.0 | `backbone_timetree`: replaces, in the draws, the fit's factor 2 on ages from enclosing taxa ([#145](https://github.com/naturalis/timegraft/issues/145)). The fit, and so the point tree, keeps its own sigmas |
| `replicates.interpolation_sigma` | 0.39 | `backbone_interpolation`: standard deviation of the log of an interpolated age around its pure-birth position; from the median error factor 1.30 of pure-birth interpolation on held-out TimeTree ages ([#16](https://github.com/naturalis/timegraft/issues/16)), kept after calibration ([#145](https://github.com/naturalis/timegraft/issues/145)) |

Runs before #19 rooted with `rooting: {rule: strict, n_outgroup: 2, outgroup_choice: sister, fallback: midpoint}`. Why the defaults changed is in the [first results](../science/results/2026-11-iberia.md#why-rooting-fails).

## Marker plug-ins

Everything that differs between markers sits in `markers.<name>`:

| Key | COI default | ITS default | Meaning |
| --- | --- | --- | --- |
| `filter.min_length` | 500 | 100 | Minimum sequence length without gaps. For COI, BOLD's barcode standard ([#210](https://github.com/naturalis/timegraft/issues/210)): mini-barcodes from opposite ends of the region share no site, and BINs known only from them (0.6% of BOLD's) are left out |
| `filter.max_ambiguous` | 0.01 | 0.01 | Maximum share of ambiguous bases |
| `filter.orient` | `reject` | | COI: a record with no open frame on its forward strand but one on its reverse complement is rejected as `reverse_complement` (rather than `stop_codon`), or with `flip` turned round and kept ([#210](https://github.com/naturalis/timegraft/issues/210)) |
| `representative` | `longest` | `medoid` | The representative of a unit: `longest`, the record with the most unambiguous bases counted up to 700 (so a whole-gene record does not beat a barcode on bases trimming removes), then the fewest ambiguous bases, then the fewest bases beyond 700 (a barcode before a whole-gene record), then the record id ([#210](https://github.com/naturalis/timegraft/issues/210)); or `medoid`, the record with the smallest summed k-mer distance to the others among the first `max_records_per_unit` ([#112](https://github.com/naturalis/timegraft/issues/112)). ITS keeps the medoid, since its length varies naturally |
| `filter.genetic_code` | 5 | | Default translation table for the reading-frame check (COI only); see [genetic codes](#genetic-codes) |
| `filter.genetic_codes` | `{}` | | Overrides, `rank: {name: code}` |
| `filter.genetic_code_table` | | | Your own name-to-code mapping instead of the shipped one |
| `extraction.enabled` | | `true` | ITS only: cut the unit sequence out of each record with ITSx before the filter ([#113](https://github.com/naturalis/timegraft/issues/113)). Records in which ITSx finds no such region are rejected (`no_ITS2` and so on). The 5.8S of each record goes to `units/5_8S.fasta`, for coarse placement |
| `extraction.region` | | `ITS2` | `ITS1`, `ITS2` or `full` (ITS1, 5.8S and ITS2, only where ITSx finds both complete). Match the region the ASVs' primers cover; the filter's `min_length` then applies to the region |
| `extraction.taxa` | | `F` | ITSx's profile set (`-t`): `F` for fungi |
| `chimera.enabled` | | `true` | ITS only: look for chimeras with UCHIME as VSEARCH implements it; chimeras are rejected (`chimera`) |
| `chimera.method` | | `denovo` | `denovo`: against more abundant sequences of the same set, identical sequences counting as abundance; finds little in a curated reference set where most sequences occur once. `reference`: against `chimera.reference`, a FASTA of non-chimeric sequences such as UNITE's UCHIME reference data set |
| `align` | `codon` | `none` | `none` (input already aligned), `mafft`, or `codon` (coding markers: MAFFT, then each sequence translated in the frame that agrees with that alignment, the proteins aligned, and the codons put back, so gaps fall between codons; short fragments are added to the alignment of the longer sequences; where a sequence has no open frame the nucleotide alignment is kept; [#148](https://github.com/naturalis/timegraft/issues/148)) |
| `trim` | 0.5 | 0 | Cut leading and trailing alignment columns covered by fewer than this share of the sequences, in whole codons; 0: none ([#148](https://github.com/naturalis/timegraft/issues/148)). Whole-gene COI records next to barcodes make alignments about twice the barcode's length and half gaps; at 0.5 they come back to the barcode |
| `trim_max_length` | 700 | 0 | Count the cover that `trim` asks for over the sequences of at most this many bases, where there are any, so that whole-gene COI records are cut to the barcode even where they are the majority of a genus; 0: over all sequences ([#210](https://github.com/naturalis/timegraft/issues/210)) |
| `distance.method` | `k2p` | `kmer` | `k2p` needs aligned sequences; `kmer` takes `k` (8 for ITS, kept on a comparison of k = 6 to 14 against within-genus alignments of Boletales, `data/boletales/README.md`) |
| `tree` | `auto` | `bionj` | How a genus tree is built: `bionj` on the distances above; `auto`, per genus by the route below ([#148](https://github.com/naturalis/timegraft/issues/148)): k-mer distances where the alignment is poor, an ML tree where it is good and the genus small enough, K2P and BioNJ otherwise; or `ml`, a maximum-likelihood tree by IQ-TREE on the alignment, with ModelFinder and ultrafast bootstrap ([#149](https://github.com/naturalis/timegraft/issues/149)). `ml` needs aligned sequences (`align: mafft`, or aligned input) and IQ-TREE on the path (in the conda environments); genera with fewer than four sequences, outgroup included, get BioNJ. Rooting and dating are the same for both. See [ML genus trees](#ml-genus-trees) |
| `alignment_check.min_overlap` | 300 | | After trimming, before any distance or tree ([#210](https://github.com/naturalis/timegraft/issues/210)): an ingroup unit whose median number of sites shared with the other ingroup units is below this is set aside (`no_overlap`) and placed afterwards, like units set aside by screening. Leave `alignment_check` out for no check |
| `alignment_check.max_columns` | 860 | | A trimmed alignment longer than this (1.3 times the 658 bp barcode) means staggered fragments: a codon alignment is made again on nucleotides, and if that is still too long, ingroup units with fewer than `min_overlap` sites in the main block (the columns at least half the sequences cover) are set aside (`staggered`) |
| `alignment_check.action` | `set_aside` | | Units that fail are removed before any tree is inferred, and the rest aligned and checked again until none fails. Or `flag`: only list them (`overlap_flagged` in `provenance.tsv`). Under either, pairs without a site in common never reach K2P or IQ-TREE: an outgroup unit goes first, then the ingroup unit with fewer sites (#210 review) |
| `route.ml_max_sequences` | 100 | | `tree: auto` ([#148](https://github.com/naturalis/timegraft/issues/148)): genera with more sequences (outgroup included) get K2P and BioNJ instead of an ML tree, for run time; kept at 100 by [#150](https://github.com/naturalis/timegraft/issues/150), where a BOLD release takes 0.4 days on the node at 100 and 0.3 with no ML trees at all |
| `route.max_gap_cells` | 1.0 | | `tree: auto`: a trimmed alignment with a larger share of gap cells takes alignment-free k-mer distances; 1 turns the k-mer route off. Off for COI: after codon alignment and trimming a gappy COI alignment means short or partial records, which K2P handles, and k-mer distances are not on the K2P scale the crown age tests were set on ([results](../science/results/2026-12-method-rule.md)). The code's default, for other markers with `tree: auto`, is 0.10 |
| `route.max_frame_breaking` | 1.0 | | `tree: auto`: so does one where a larger share of ingroup units has an internal gap that is not whole codons (with `align: codon` there are none); 1: never. The code's default is 0.05 |
| `route.max_divergence` | 0.30 | | `tree: auto`: a genus whose largest ingroup p-distance is above this is flagged (`divergence_flag`); its route does not change |
| `route.kmer_k` | 8 | | `tree: auto`: k of the k-mer route |
| `ml.lengths` | `k2p` | | `k2p`: least squares to the K2P distances in timegraft ([#148](https://github.com/naturalis/timegraft/issues/148)), the scale the crown age settings were set on. An IQ-TREE model (`K80`, `HKY+G4`, ...): IQ-TREE fits the branch lengths of the ML topology and of its bootstrap trees again under that model, with the topologies fixed (`-te -n 0`, and `-z` for the bootstrap trees; [#210](https://github.com/naturalis/timegraft/issues/210)). Even `K80` lengths are not on the K2P scale: on the #150 slice they grow with the units of a genus, by a median 2% at three units or fewer and 45% at 11 to 30 (data/compute/results/audit/slice_rerun), so any model needs the crown age settings recalibrated ([#220](https://github.com/naturalis/timegraft/issues/220)). `best`: every genus tree in substitutions per site under the model of the ML search (`ml.model`, with `ml.mset` for ModelFinder); ML trees keep IQ-TREE's lengths, and BioNJ trees (`tree: bionj` with an aligned distance, `tree: auto` genera of more than `route.ml_max_sequences` sequences, and genera of fewer than 4) get theirs from IQ-TREE on their own topology, seeded per genus and checked to keep tips and splits. Kept on K2P lengths, and said in `length_scale`, with fewer than 3 sequences or where the fit fails; the alignment-free k-mer route is not refitted (`length_scale` `kmer: alignment-free, not refitted`); `tree: bionj` with an alignment-free distance is refused. `ml`: IQ-TREE's own lengths under the model it searched with, about twice as long on COI ([#149](https://github.com/naturalis/timegraft/issues/149)); using them needs the crown age settings recalibrated on that scale. |
| `ml.model` | `MFP` | | `tree: ml`: ModelFinder Plus, the best model by BIC with rate heterogeneity, or a fixed model such as `GTR+F+I+G4` |
| `ml.mset` | | | Restrict ModelFinder to these base models (IQ-TREE `-mset`), e.g. `HKY,TN,GTR` |
| `ml.bootstrap` | 1000 | | Ultrafast bootstrap replicates; 1000 is IQ-TREE's minimum; 0: none |
| `ml.bootstrap_trees` | 100 | | Of those, how many are kept per genus, rooted and dated, for tree sets (`genus_topologies`) |
| `ml.threads` | 1 | | IQ-TREE threads per genus; genera run in parallel over the shards. The workflow gives IQ-TREE the threads Snakemake allocates to a shard, which `--cores` can lower |
| `ml.seed` | 1 | | Combined with the genus name into IQ-TREE's seed: a genus gets the same tree whatever shard or run it is in |
| `ml.executable` | | | The IQ-TREE program; by default the first of `iqtree3`, `iqtree2` and `iqtree` on the path |
| `screening.enabled` | `true` | `false` | Set aside units that do not fit their genus before subtrees are built; see [screening units](#screening-units) |
| `screening.margin` | 0.02 | | A unit at least this much more similar (identity) to another genus than to any congener is set aside |
| `screening.min_identity` | 0.80 | | A unit with no congener at this identity is set aside, if the genus has units that do |
| `screening.query_cov` | 0.7 | | Share of a representative that must align in the search |
| `screening.deep_maxaccepts` | 100 | | VSEARCH keeps the first ten hits of each unit. Where all ten are of its own genus, or all of other genera, the unit is searched again with this many, so that the other side is not crowded out (#55) |
| `screening.deep_congener_cap` | 20 | | Which of those are searched again (#85): every unit whose ten hits hold no congener, and of those whose hits hold congeners only, at most this many per genus, spread over its units in the order of their ids; `null` searches them all, as #55 did. A congener-only list almost never hides a hit that changes the unit's own decision, but its second search finds the unit's nearest other genus, which the placement check counts per genus; a sample serves that ([provenance](provenance.md#screening-units)) |
| `screening.mutual_pairs` | `both` | | Two units of different genera, each the other's nearest unit of another genus and both `other_genus`: set aside `both`, or only the `further` from its own genus; see [mutual pairs](#mutual-pairs) |
| `screening.classes` | `class` | | Rank for thresholds per taxon and for `units/screening_calibration.tsv` |
| `screening.thresholds` | `{}` | | `margin` and `min_identity` per taxon at that rank, e.g. `{Copepoda: {min_identity: 0.82}}`; see [thresholds per class](#thresholds-per-class) |
| `screening.threshold_table` | | | The same as a table (`class`, `margin`, `min_identity`); `thresholds` wins where both name a class |
| `screening.reference.path` | | | A wider reference: a table of sequences from outside the run (`genus`, `sequence`, ranks; `unit_id` optional); see [a wider reference](#a-wider-reference) |
| `screening.reference.scope` | `family` | | Use the reference sequences in a `genus`, `family`, `order`, `class` or `phylum` of the run, or `all` |
| `screening.translation.enabled` | `true` | | Compare each unit codon by codon with its nearest relative (COI only); see [codon comparison](#codon-comparison) |
| `screening.translation.min_changed_codons` | 8 | | `numt_like` needs at least this many changed codons ... |
| `screening.translation.max_nonsynonymous_share` | 0.5 | | ... of which more than this share change the amino acid |
| `screening.translation.action` | `flag` | | `flag`: report only; `set_aside`: set `numt_like` units aside like the others |
| `screening.rate_outlier_z` | 3.5 | | Genus subtrees: list units whose root-to-tip distance lies this many robust standard deviations above the median (`rate_outliers` in `provenance.tsv`); 0 turns it off |
| `screening.rate_outlier_action` | `set_aside` (COI); `flag` (ITS) | | `set_aside`: leave them out of the genus subtree and place them like units set aside by screening; `flag`: list only (the default before [#73](https://github.com/naturalis/timegraft/issues/73), and still for ITS, whose screening is off). Where the setting is left out, it is `set_aside` if `screening.enabled` is true for the marker and `flag` otherwise; see [relative rates](#relative-rates-within-a-genus) |
| `crown_age.method` | `rate` | `fraction` | How to set a genus crown age when no better source exists |
| `crown_age.rate` | 0.0115 | | Default substitution rate, per site per Myr, per lineage; sets the lower bound of the crown age, see [crown ages and rates](#crown-ages-and-rates) |
| `crown_age.rates` | `{}` | | Rate per taxon, `rank: {name: rate}` |
| `crown_age.rate_table` | | | The same as a table (`rank`, `name`, `rate`), as written by `timegraft.calibrate` |
| `crown_age.fraction` | | 0.5 | Crown age as a fraction of the stem age |
| `crown_age.cap_fraction` | 0.9 | 0.9 | A crown age never exceeds this fraction of the stem age |
| `crown_age.timetree_bound` | `max` | `max` | `max`: a TimeTree crown age is an upper bound on the crown age; `none`: TimeTree crown ages are not used |
| `crown_age.plausibility.enabled` | `true` | | Test a TimeTree crown against the barcodes, and demote it to an upper bound when they cannot account for it ([#54](https://github.com/naturalis/timegraft/issues/54); see [crown ages and rates](#crown-ages-and-rates)) |
| `crown_age.plausibility.rate_factor` | 10 | | How much slower than the rate a genus may evolve |
| `crown_age.plausibility.saturation` | 0.15 | | Root-to-tip distance at which COI distances within genera level off |
| `crown_age.plausibility.saturation_cap` | 0.9 | | From this fraction of the plateau on, the saturation factor stays at its value there (2.56 for 0.9), so it is finite and both the "too old" test and the barcode cap also apply to genera at or beyond the plateau ([#136](https://github.com/naturalis/timegraft/issues/136)); between 0 and 1. A convention, not chosen by the data: to be derived from a per-class plateau in [#83](https://github.com/naturalis/timegraft/issues/83) |
| `crown_age.plausibility.young_factor` | 3 | | A TimeTree crown more than this many times younger than the barcode age is not used at all |
| `crown_age.plausibility.barcode_cap` | `true` | | Where only the stem bounds a crown, bound it also by the barcode age times the allowance (`rate_factor` and the saturation factor), and keep the midpoint below that bound, unless the units lump species ([#79](https://github.com/naturalis/timegraft/issues/79)); `false`: the stem alone, as before |
| `crown_age.estimate` | `timetree_midpoint` | `timetree_midpoint` | The age between the bounds: `timetree_midpoint` (TimeTree where available, otherwise the midpoint, or for ITS the fraction of the stem age), `minimum` or `midpoint` (COI only); see [crown ages and rates](#crown-ages-and-rates) |
| `dating.method` | `mpl` | `mpl` | `mpl` (mean path length), `lsd2`, or `chronos` (penalised likelihood; see [dating within a genus](#dating-within-a-genus)) |
| `dating.seq_length` | 658 | 500 | Barcode length, for LSD2's variance model |
| `dating.model`, `dating.lambda` | | | `chronos` only: `correlated` (default), `relaxed`, `discrete` or `clock`, and the smoothing parameter (default 1) |
| `placement.match_identity` | 0.97 | 0.97 | At or above: an ASV counts as the unit it matches |
| `placement.place_identity` | 0.80 | 0.80 | At or above: attached near its nearest unit; below: unplaced |
| `placement.query_cov` | 0.9 | 0.8 | Share of the query that must align |
| `placement.height` | `rate` | `terminal` | How to set the attachment age |
| `placement.rate` | 0.0115 | none | Per lineage per Myr on p-distance: a placed sequence is attached at age (1 - identity) / (2 × rate). Kept apart from `crown_age.rate`, whose scale follows `ml.lengths`, so that recalibrating that (#220) does not move placement heights ([#222](https://github.com/naturalis/timegraft/pull/222)); empty: `crown_age.rate`, as before |
| `placement.stem_fraction` | 0.5 | | Units set aside by screening that match nothing: joined to the stem of their own genus, this fraction of the way from crown to stem node |

### Screening units

**What acts and what only reports.** "Set aside" means taken out of the genus subtree: the unit no longer shapes the subtree or the crown age of its genus, but it is still placed on the tree (next to its nearest unit, or on the stem of its genus) and still counts in diversity. Nothing in screening deletes a unit from the output. At the defaults, two checks set units aside and the others only report:

| Check | Default | To make it act, or act more | Iberian run (24,882 units) |
| --- | --- | --- | --- |
| Nearer to another genus (`other_genus`) | Sets aside | Lower `margin` | 695 set aside; 989 at `margin: 0.01`, 1,519 at `margin: 0` |
| No congener at `min_identity` (`isolated`) | Sets aside | Raise `min_identity`, for all or per class (`thresholds`) | 444 set aside; 3,007 at `min_identity: 0.85` (with the first check, 3,702 units or 15%, against 1,139 or 4.6%) |
| Wider reference (`reference.path`) | Off | Give a table of sequences | More evidence, so more units set aside where the run lacks close relatives |
| Mutual pairs (`mutual_pairs`) | Both set aside | `further` sets aside fewer, not more | 91 fewer units set aside |
| Codon comparison, `numt_like` | Reports | `translation.action: set_aside` | 265 units flagged |
| Codon comparison, `frameshift` | Reports | Cannot act: the pair does not tell which sequence has the indel | 245 units flagged |
| Long branches in the genus subtree (`rate_outliers`) | Sets aside (since #73) | `rate_outlier_action: flag` | 432 units in 244 genera; set aside, 178 crown ages change, 10 by more than a quarter (#76), and rooting improves (#73) |
| Thresholds suggested per class (`screening_calibration.tsv`) | Reports | Copy them into `thresholds` | |

Whatever acts, a genus never loses all its units, and every decision and flag is written with its reason ([provenance](provenance.md#screening-units)). The settings and their evidence are below; the effect of each on mislabelled units is in the [Iberian record](../../data/iberia/consistency/README.md#screening-55).

Within-genus barcode distances set the lower bound of a genus's crown age, so a unit that does not belong in its genus (a misidentification, a contaminant, or a genus that is not a natural group) can make the genus look much older. Before genus subtrees are built, `screen_units` searches all representatives against each other with VSEARCH and sets a unit aside when:

- **`other_genus`**: it is at least `margin` more similar to a unit of another genus than to any unit of its own genus; or
- **`isolated`**: no unit of its own genus reaches `min_identity`, while other units of the genus do.

Genera with one unit are not screened, and a genus never loses all its units: if every unit would be set aside, all are kept (`kept_whole_genus`). Set-aside units are not discarded. They are placed like units without a usable genus: next to their nearest unit, at the age implied by their distance to it, or, if nothing reaches `placement.place_identity`, on the stem of their own genus (`stem_fraction` of the way from its crown to its stem node). They stay in the tree and in diversity, but do not shape the genus subtree or its crown age. `units/screened.tsv` gives every decision with its evidence: the nearest unit of the same genus and of another genus with their identities and where they came from (`run` or `external`), the thresholds that applied and the class they belong to, and the reason in words ([provenance](provenance.md#screening-units)). No unit is set aside without a row that says why.

The thresholds are judgements. On the Iberian data the search takes about three minutes for 25,000 units on two cores with `deep_congener_cap: 20` (four and a half with every one-sided unit searched again, as in #55; one and a half without any second search), and these settings set aside 4.6% of units ([results](../science/results/2026-11-screening.md), [evidence](../../data/iberia/consistency/README.md#screening-55)).

#### Mutual pairs

When a unit carries the name of the wrong genus, it is nearer to another genus than to its own, but its nearest true congener is often nearer to it than to any of its own congeners too: a pair of units, each the other's nearest unit of another genus, cannot tell which of the two has the wrong name. By default both are set aside. With `mutual_pairs: further`, only the one with the larger excess of the other-genus identity over its best congener is, and the other is kept with a reason that names the pair.

On the Iberian data, with units given the name of another genus of their family, `further` cuts the correct units set aside along with them from 112 to 25 per 333 errors, at the cost of one in a hundred errors no longer caught, and sets aside 91 fewer units without any injected error (1,048 instead of 1,139). The default stays `both` until the benchmark of [#56](https://github.com/naturalis/timegraft/issues/56) has judged what it does to the trees ([evidence](../../data/iberia/consistency/README.md#screening-55)).

#### Thresholds per class

Identities between congeners differ between groups: congeneric sponges are closer than congeneric copepods. `screen_units` writes `units/screening_calibration.tsv`, which summarises per class (or the rank in `classes`) the identity of each kept unit to its nearest congener, how many units are nearer to another genus, how many were set aside, and how often codon changes alter the amino acid. It suggests a `min_identity` per class: the 1% quantile of congener identity among kept units, rounded down to a percent, between the search cut-off and 0.95, for classes with at least 50 such units. The suggestions are not applied: copy the ones you accept into `thresholds` or `threshold_table`. A class threshold below `min_identity` sees nothing new, because the search does not report hits below `min_identity`; the log warns about it.

On the Iberian data, the suggested thresholds range from 0.80 to 0.89 (sponges). With them, mislabelled units are caught as often as with 0.80 in every class (a few more teleosts), while slightly more units are set aside without any injected error, so the defaults stay as they were ([evidence](../../data/iberia/consistency/README.md#screening-55)). A higher `min_identity` for all classes catches a few more errors but sets aside far more: 7.2% of units at 0.82 and 15% at 0.85, against 4.6% at 0.80.

#### A wider reference

Screening only sees the units in the run. A unit of a genus that is rare in the run, or misidentified as a genus whose relatives are not in it, may have nothing to be nearer to. `reference.path` adds sequences from outside the run, for instance BOLD records of the same families from other regions. They are searched with the units, within `reference.scope` (by default, only sequences of families that occur in the run), and count as evidence: a closer congener, or a closer unit of another genus. They are never decided on and do not enter the tree. Each best hit in `units/screened.tsv` says whether it came from the run or the reference, and `reference_scope` records the setting. The table needs `genus` and `sequence`, and the rank named in `scope`; rows whose `unit_id` is in the run are skipped.

#### Codon comparison

For COI, each unit is compared codon by codon with its nearest congener (or, without one, its nearest unit of another genus), in its own genetic code (see [genetic codes](#genetic-codes)) and its reading frame: the forward frame with the fewest stops, and among equals the one in which the differences are most often silent. Mitochondrial copies that diverge change mostly third positions, which rarely change the amino acid; a nuclear copy (NUMT), or a sequence with many errors, changes the amino acid at about three of four changed codons. A unit is:

- **`numt_like`**: at least `min_changed_codons` codons differ, and more than `max_nonsynonymous_share` of them change the amino acid;
- **`frameshift`**: the alignment with its relative is out of frame over a stretch, because of an indel whose length is not a multiple of three. The pair cannot tell which of the two has the indel, so this is reported only;
- **`ok`**, or **`not_assessed`** when the unit has no relative at `min_identity` or its alignment was not kept.

By default this only reports (`action: flag`). With `action: set_aside`, `numt_like` units are set aside like the others, under the same whole-genus rule. The reading-frame filter removes copies with stops, but most recent copies have none: on the Iberian sequences, three quarters of copies with 2% random substitutions still pass it, and this comparison flags 97% of them.

#### Relative rates within a genus

When the genus subtrees are built, the root-to-tip distance of each unit in the rooted tree, before dating, is compared with those of its congeners: units more than `rate_outlier_z` robust standard deviations (1.4826 times the median absolute deviation) above the median are listed in `rate_outliers` in `provenance.tsv`, with the largest score in `rate_outlier_z`. A long branch in a genus stretches its crown age; it may be a fast lineage, a poor sequence, a nuclear copy or a misidentification that screening did not catch. By default (`rate_outlier_action: set_aside`, since [#73](https://github.com/naturalis/timegraft/issues/73)) the subtree is built again without them, and they are placed on the finished tree like units set aside by screening (reason `screen_rate_outlier` in `units_placed.tsv`); with `flag`, nothing is done with them and the list only says where to look. `rate_outlier_action` in `provenance.tsv` says which happened. End to end on the Iberian run, setting them aside improves every measure of rooting (genera with units on the wrong side of the root 386 to 346, units among the outgroup 314 to 248, crowns that depend strongly on the root 19 to 11) and leaves PD nearly unchanged; of the 432 units, 386 are placed next to their nearest units, 44 on their genus's stem and 2 not at all ([evidence](../../data/iberia/consistency/README.md#options-73)). At least two units are always kept. Genera with fewer than four units are not assessed. On the Iberian run, with the corrected screening, setting them aside takes 432 units out of 244 subtrees; mean root-to-tip distance in those genera falls by a median of 4%, and 178 crown ages change (the others come from TimeTree or the literature), by a median of 2% and by more than a quarter in 10 genera (*Sphaerocoryne* 45 to 19 Ma, *Bathytoshia* 16 to 8 Ma). The sum of all crown ages falls by 1.1% ([figures](../../data/iberia/consistency/README.md#screening-55), [#76](https://github.com/naturalis/timegraft/issues/76)).

#### Screening ITS

Screening is off for ITS. Identities across fungal genera are lower and less comparable than for COI, alignment of ITS across genera is poor, and there is no reading frame for the codon comparison. Before turning it on for a data set, calibrate it:

1. Run with `screening.enabled: true` and `margin: 1` (nothing is set aside as `other_genus`), with `min_identity` at the lowest identity at which you trust ITS alignments (0.80 is a start).
2. Read `units/screening_calibration.tsv`: congener identities per class, and the share of units nearer to another genus.
3. Run the injection part of `data/iberia/consistency/screening/benchmark.py` on the representatives and records of the run, to measure how many mislabelled units each `margin` and `min_identity` catches, and what else changes.
4. Turn it on when, at the chosen thresholds, units given the name of another genus of their family are caught about as well as for COI on the Iberian data (0.89 at the defaults; at least 0.85), no more than about 10% of the units of any class with 200 units or more are set aside without injected errors (the highest COI class, Gymnolaemata, is at 15%; most are below 5%), and the classes that need their own thresholds have them in `thresholds`.

Set `translation.enabled` to false for ITS: it is not coding, and `screen_units` marks the units `not_coding` regardless.

**ITS as decided in [#113](https://github.com/naturalis/timegraft/issues/113).** The `its` marker block reads: ITSx extraction of ITS2 with a de novo chimera check (`extraction`, `chimera`), the ITS filter on the extracted region (at least 100 bp), k-mer distances with k = 8 (kept on a comparison of k = 6 to 14 against within-genus alignments of Boletales, `data/boletales/README.md`), `tree: bionj`, crown ages from TimeTree or half the stem (`method: fraction`), and screening off. The calibration above has not been done yet: it, coarse placement of units without a genus, and a decision on `rate_outlier_action` for ITS (now `flag`) are [#201](https://github.com/naturalis/timegraft/issues/201). The first fungal run, Boletales from UNITE, is `config/boletales.yaml`.

### Crown ages and rates

The crown age of a genus lies between two bounds, and both are recorded ([#36](https://github.com/naturalis/timegraft/issues/36)):

1. A point age for the genus in the `crown_ages` table is used as it is (if it is not below the stem age, it is cut to `cap_fraction` of it).
2. Otherwise the **upper bound** is the smallest of `cap_fraction` of the stem age, the TimeTree crown age of the genus (`timetree_bound: max`), and `crown_age_max` of the table, which replaces TimeTree for that genus.
3. The **lower bound** (`method: rate`) is the age from the barcodes: the mean root-to-tip distance of the rooted genus tree divided by the substitution rate. Barcode distances saturate, also within genera, so with a rate from young calibrations this is a minimum, not an estimate. `crown_age_min` of the table raises it. With `method: fraction` there is no rate and no lower bound.
4. `estimate` picks the age between the bounds. `timetree_midpoint` (the default, [#42](https://github.com/naturalis/timegraft/issues/42)) takes the TimeTree crown age wherever it is the upper bound, that is, below `cap_fraction` of the stem age and with no table bounds for the genus, even when the barcode minimum is older; for the other genera it takes the midpoint, the geometric mean of the two bounds (or, with `method: fraction`, which has no lower bound, the fraction of the stem age). TimeTree aggregates published timetrees and is the best estimate there is where it covers a genus. The midpoint is the best estimate without it: it has the smallest worst-case relative error when only the bounds are known, and on the Iberian genera it was within a factor of two of TimeTree's crown age for three quarters of genera, the minimum for a quarter ([results](../science/results/2026-11-dating.md)). `minimum` takes the age from the barcodes, or `fraction` of the stem age, moved to the nearest bound it violates; `midpoint` uses the midpoint for every genus.

5. **Plausibility** (`method: rate`, `crown_age.plausibility`, [#54](https://github.com/naturalis/timegraft/issues/54)). A TimeTree crown that the barcodes cannot account for is an upper bound only: with `timetree_midpoint` the age is then the midpoint between the barcode age and the TimeTree crown (`crown_source` `midpoint_timetree_demoted`). The barcode age is a minimum for two reasons: the genus may evolve more slowly than the rate, by up to `rate_factor` (10; COI rates differ by about an order of magnitude between sponges or anthozoans and insects), and distances saturate. With saturation as d = s(1 - exp(-D/s)) for a plateau s (`saturation`, 0.15, about where the root-to-tip distances of the oldest Iberian genera level off), a distance d hides a true distance up to D = -s ln(1 - d/s), so a factor D/d: 1.05 at d = 0.013, 1.6 at 0.09, 2.3 at 0.13. Near the plateau this factor grows without bound, and was infinite from it on until [#136](https://github.com/naturalis/timegraft/issues/136), which switched the test off for the oldest, most divergent genera. It now stays at its value at `saturation_cap` (0.9) of the plateau, -ln(1 - 0.9)/0.9 = 2.56, from d = 0.135 on: a genus at or beyond the plateau shows that the plateau, fitted to the Iberian genera, is not its own, and is treated as if it sat at 0.9 of its own plateau. Over the last tenth of the curve the factor depends more on the plateau chosen than on the data (4.7 at 0.99 of it). The 0.9 itself is a convention: on the Iberian reference run caps from 0.8 to 0.99 change no crown age. Once the plateau is estimated per class with an uncertainty ([#83](https://github.com/naturalis/timegraft/issues/83)), the cap is to follow from it, for example by holding the factor flat from the lower confidence limit of the plateau. The TimeTree crown is implausible when it is more than `rate_factor` times that factor older than the barcode age, so at most 25.6 times: at low divergence saturation cannot hide a crown tens of times older, while near saturation much older crowns are possible. The other way round, a TimeTree crown more than `young_factor` (3) times younger than the barcode age is implausible too (`implausible_young`): the barcode age can only be too old if the genus evolves faster than the rate, and the default rate is already a fast one, so TimeTree knew too few of the species asked about and they do not span the crown. Such a crown is not used at all, not even as a bound; this matters more with the sampled species, where TimeTree may know 4 of 184 (*Gammarus* in Iberia, crown 1.1 Ma against 13.8 Ma from the barcodes; there the literature table decides instead). `provenance.tsv` records the test (`crown_plausibility`, `timetree_ratio`, `ratio_allowed`) and the decision in words (`crown_decision`), which ends in `saturation factor at its cap` where the test or the barcode cap used the capped factor. With `method: fraction` (ITS) there is no barcode age, and no test.

6. **Barcode cap** (`method: rate`, `crown_age.plausibility.barcode_cap`, [#79](https://github.com/naturalis/timegraft/issues/79)). Where the stem is the upper bound (no usable TimeTree crown below it, and no table bounds), the same allowance bounds the crown too: the upper bound is the smaller of `cap_fraction` of the stem age and the barcode age times `rate_factor` and the saturation factor (`crown_upper_source` `barcodes`), which is finite at any distance since [#136](https://github.com/naturalis/timegraft/issues/136). The midpoint is still taken between the barcode age and the stem bound, and only moved down to the barcode bound where it lies above it (`crown_source` `midpoint_barcode_max`). Centring the midpoint on the barcode bound instead would make every such crown about 3.2 times its barcode age, and on the 67 Iberian genera where that would apply and TimeTree has a plausible crown for the species sampled, it was further from TimeTree (60% within a factor 2, against 69%) and too young (median factor 0.93); the barcode bound is a worst case, not a typical age.

   The reasoning is the one of #54. The crown dated is that of the sampled units, not of the whole genus: a genus whose full crown is old can have closely related units, and then the age of their ancestor is young. Under-sampling explains why a genus is older than its sampled ancestor, but cannot make that ancestor old. The stem, in contrast, bounds the whole genus and is often a loose bound: on the Iberian run, *Marthasterias* (two units of *M. glacialis*, barcode age 1.3 Ma) sits in an unresolved node of starfish from two orders, interpolated at 366 Ma, and its midpoint was 20.6 Ma; with the cap it is 13.5 Ma. What can make an old crown with little divergence genuine is a rate slower than `rate_factor` allows, as in octocorals and sponges, whose COI can be too slow to tell species apart. The cap is therefore not applied where the units of the subtree lump species: where their records name more species (binomials, reduced to genus and specific epithet, without `sp.`, `cf.` and the like; `n_species` in `provenance.tsv`) than there are units, counted on the units of each tree a crown is chosen for. Nor is it applied where a TimeTree crown bounds the crown, or where the table gives the genus any bound, a minimum included: those are evidence about the node itself, and a TimeTree crown is tested as above.

A TimeTree crown age is the MRCA of the species TimeTree is asked about. Before #54 those were up to 12 species of the genus in OTT, the crown of the whole genus; it is far too old when the genus is not a natural group, and when the run samples a few species of a large genus. Since #54 they are the species sampled in the run where TimeTree knows two (`backbone_build.crown_query`, see [provenance](provenance.md#crown-ages-from-the-sampled-species)). Either way it only ever lowers an age, unless it is the estimate. Earlier versions accepted it outright unless it exceeded `timetree_max_ratio` times the barcode age; that threshold made ages jump and is gone (the key is ignored, with a warning in the log).

`provenance.tsv` records the result. `crown_source` is `table`, `timetree`, `rate`, `fraction`, `midpoint`, `midpoint_timetree_demoted` (a TimeTree crown that failed the plausibility test, used as the upper bound) or `midpoint_barcode_max` (a midpoint moved down to the barcode cap, #79); `rate` and `fraction` carry a suffix when a bound was applied (`_capped` for the stem age, `_timetree_max`, `_table_max`, `_table_min`, `_barcode_max`). `crown_lower` and `crown_upper` are the bounds, `crown_upper_source` says which source set the upper one (`stem`, `timetree`, `table` or `barcodes`), and `barcode_age` is the age from the barcodes before any bound. The diversity step reports Faith's PD and MPD with every crown at its lower and at its upper bound next to the values for the tree itself, so the part of a result that rests on crown ages is visible ([outputs](running.md#outputs)).

The rate is resolved per genus from its taxonomy, from genus up to phylum (the most common family, order, class and phylum among the genus's records, written to `genera/taxonomy.tsv`): the first name found in `crown_age.rates` or, failing that, in `crown_age.rate_table` decides; otherwise `crown_age.rate`. `provenance.tsv` records the rate and where it came from (`rate`, `rate_source`). Use this for rates from the literature, for example a slower rate for elasmobranchs.

The default of 0.0115 is within the range of COI rates calibrated on splits of a few million years (0.007 to 0.026 per lineage), which is what a lower bound needs. `python -m timegraft.calibrate` derives rates per class from the genera of a run with a known crown age (a point age in the table or a TimeTree crown age below the stem age), as trimmed medians of root-to-tip distance over age. **Be careful with it**: on the Iberian genera the distance hardly grows with crown age, so the result is not a rate but the distance of a typical genus over the crown age of a typical genus, two to seven times slower than published rates, and it moved every genus towards the same age. Those rates are kept in `data/iberia/calibration/` as a record and are not used.

```bash
python -m timegraft.calibrate --provenance results/my_run/provenance.tsv \
    --taxonomy results/my_run/genera/taxonomy.tsv \
    --crown-ages data/crown_ages/literature.tsv --out my_rates.tsv
```

### ML genus trees

With `tree: ml` ([#149](https://github.com/naturalis/timegraft/issues/149)) each genus alignment, its units and its outgroup units, goes to IQ-TREE (`-m MFP -B 1000 --wbtl --keep-ident`, one thread, a seed per genus). The ML tree takes the place of the BioNJ tree and is rooted, screened for long branches and dated exactly as the BioNJ tree is. Its branch lengths are in substitutions per site under the chosen model, with rate variation among sites, so they are longer than K2P distances for the same sequences, and barcode crown ages from `crown_age.rate` come out older (results: `docs/science/results/2026-12-ml-genus-trees.md`). `crown_age.rate` and `crown_age.plausibility.saturation` were set on K2P distances. The first `ml.bootstrap_trees` bootstrap trees are rooted and dated and written to `subtrees/topologies_<i>.tsv`, from which tree sets draw genus topologies (`replicates.sources.genus_topologies`; [provenance](provenance.md#tree-sets-draws-and-seeds)).

IQ-TREE costs far more than BioNJ, and the cost grows quickly with the size of a genus: on one core about 20 seconds for a genus of 20 sequences, a minute for 75, and minutes to hours for a few hundred. Which genera get an ML tree, by size and alignment quality, is the rule of [#148](https://github.com/naturalis/timegraft/issues/148); what a whole release costs is measured in [#150](https://github.com/naturalis/timegraft/issues/150).

### Dating within a genus

Once the crown age is set, the nodes below it are dated by mean path length (`mpl`, built in) or LSD2 (`lsd2`, built from source), which both assume a clock within the genus. Penalised likelihood, which lets the rate vary over the tree, is available as `dating.method: chronos` (the `chronos` function of the R package ape; the workflow then uses `workflow/envs/chronos.yaml`, or R with ape on the path). It is not the default. On the Iberian genera it gave nearly the same within-genus branch lengths as mean path length, its own information criterion preferred the strict clock in every genus tested, and it cannot estimate the crown age: with all tips at the present and only bounds on the root, rate and time are not separable ([results](../science/results/2026-11-dating.md)). Genera with fewer than four units are dated by mean path length under any setting.

### Genetic codes

The COI reading-frame check needs the mitochondrial genetic code of each record, and a broad data set spans several (2 for vertebrates, 13 for tunicates, 9 for echinoderms and most flatworms, 4 for cnidarians and sponges, 5 for most other invertebrates). The code is resolved per record:

1. a `genetic_code` value in the record table, if there is one;
2. otherwise, going up from genus through subfamily, family, order, class, phylum and kingdom, the first name found in `filter.genetic_codes` or in the mapping (at the same rank, `filter.genetic_codes` wins);
3. otherwise `filter.genetic_code`.

The mapping ships as `src/timegraft/data/genetic_codes.tsv` (columns `name`, `rank`, `code`, `codes`, `ncbi_taxid`). Names are matched at any rank, because BOLD and NCBI do not always agree on rank. A name marked `mixed` covers more than one code (e.g. Chordata) and is skipped, so that a more specific name decides. The mapping holds every taxon from kingdom to order, plus families and genera wherever their code differs from what the group above would give (e.g. the families with table 14 inside Nematoda, which is mixed). To regenerate the mapping from the [NCBI taxonomy dump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz):

```bash
python -m timegraft.geneticcode taxdump.tar.gz src/timegraft/data/genetic_codes.tsv
```

`filtered.tsv` and `rejected.tsv` record the code used for each record and where it came from (`column`, `config`, `table` or `default`). The `filter_records` log lists the stop-codon rejection rate per code: a code with a much higher rate than the others suggests a wrong mapping.

## Validation

| Key | Default | Meaning |
| --- | --- | --- |
| `validation.ranks` | `[genus, family, order]` | Strata, from lowest to highest |
| `validation.per_stratum` | 200 | Pairs sampled per stratum |
| `validation.methods` | `k2p`, `kmer` | Distance methods to compare, each with its options |
