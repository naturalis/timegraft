# Evidence and provenance of the backbone

The backbone outputs record not only the ages and placements timegraft uses, but also the evidence behind them: what TimeTree said, how each genus was matched in OTT and anchored in the synthetic tree, and what lineage its reference records give it. This is the first step of the consistency layer ([#46](https://github.com/naturalis/timegraft/issues/46), [#47](https://github.com/naturalis/timegraft/issues/47)): later steps score placements and ages against each other, and need these columns to do so.

None of these columns changes a result. With the same inputs and the same cache, the backbone tree, every node age and its source, the genus matches and the TimeTree crown ages are identical to those of earlier versions; only columns have been added.

## TimeTree cache, version 2

TimeTree answers are cached in `backbone_build.cache` under keys `mrca:<id>+<id>+...` (NCBI ids, sorted).

**Terms.** TimeTree's terms allow its data to be used for personal research and teaching, and do not allow its data or their transformations to be redistributed without permission. The caches in this repository (`data/iberia/timetree_cache.json`, `data/iberia/consistency/benchmark/timetree_cache.json.gz`) and the TimeTree ages in the run archives are kept so that the published runs can be repeated, are not offered under any licence, and may not be redistributed outside the repository while TimeTree's permission is requested; if it is declined, they are removed ([#140](https://github.com/naturalis/timegraft/issues/140), [licences and rights](licences.md)). A cache built by a user's own run is for that user's research; it should not be shared publicly without the same permission.

| Version | Entry | Written by |
| --- | --- | --- |
| 1 | `{"found": [...], "age": ...}` | timegraft before #47 |
| 2 | `{"v": 2, "found": [...], "age": ..., ...}` with the fields below | timegraft from #47 |

`found` and `age` mean the same in both versions, and the dating rules read only those two. Version 2 adds:

| Field | From TimeTree | Meaning |
| --- | --- | --- |
| `missing` | `missing_ids` | Queried ids TimeTree does not know |
| `mrca_ncbi` | `taxon_id` | NCBI id of the node TimeTree dated; compare with the OTT node to check that TimeTree dated the intended split |
| `mrca_ttid` | `mrca_ttid` | TimeTree's own id of that node |
| `estimates` | `time_estimates` | The individual time estimates, in Ma |
| `ci_low`, `ci_high` | `precomputed_ci_low`, `precomputed_ci_high` | Confidence interval of `age`; empty where TimeTree gives none (a single estimate) |
| `adjusted_age` | `adjusted_age` | TimeTree's adjusted age, where it gives one |
| `studies` | `study_data` | Per study: first author, year, number of trees and its age estimate (titles are left out) |
| `error` | `error` | TimeTree's message when it has no age, or the HTTP status of a failed query |
| `api_version` | `version` | Version of the TimeTree database that answered |
| `upgraded_from`, `fresh_age`, `fresh_found` | | See below |

**Upgrading a version 1 cache.** With `backbone_build.upgrade_cache: true` (the default), every version 1 entry that a run uses is asked again, once, for its evidence. The cached `found` and `age` are kept, so the backbone does not change with the cache format; `upgraded_from` is set to 1, and where TimeTree now answers differently the new answer is kept beside the old one as `fresh_age` or `fresh_found`. If TimeTree cannot be reached, the entry stays at version 1 and is tried again next run. With `upgrade_cache: false` nothing is asked again and the evidence columns of those queries say `legacy_cache`.

To build a backbone with TimeTree's current answers instead, start from an empty cache.

Version 1 code reads a version 2 cache without trouble, since it only reads `found` and `age`; a cache can therefore be shared between versions.

## `backbone/node_ages.tsv`

The first ten columns are as before. Added:

| Column | Meaning |
| --- | --- |
| `timetree_attempt` | Which set of picks gave TimeTree's age: `0` for the first, `1` to `3` for later attempts, `higher_taxa` for enclosing taxa; empty if TimeTree gave none |
| `conflict_with` | For a node in conflict (`conflict_ratio`), the node it conflicted with: the dated ancestor, or for a dropped `timetree_higher_taxa` age, the descendant that outranked it. Both describe the conflict as the precedence rule sees it, whichever `ages.method` is used |
| `timetree_evidence` | `full` (version 2 cache entry), `legacy_cache` (version 1, only `timetree_found_ids` known), `none`; empty if TimeTree gave no age |
| `timetree_found_ids` | The queried NCBI ids TimeTree found |
| `timetree_mrca_ncbi` | NCBI id of the node TimeTree dated |
| `timetree_n_estimates`, `timetree_n_studies` | Number of time estimates and of studies behind the age |
| `timetree_estimate_min`, `timetree_estimate_max` | Range of the estimates; their ratio is the spread used in the [holistic analysis](https://github.com/naturalis/timegraft/issues/46) |
| `timetree_ci_low`, `timetree_ci_high` | TimeTree's confidence interval |
| `timetree_api_version` | Version of the TimeTree database that answered |
| `synth_node` | Label of the node of the synthetic tree behind the backbone node (`ott…` or `mrcaott…ott…`); static source only |
| `synth_supported_by`, `synth_conflicts_with`, `synth_resolves`, `synth_partial_path_of`, `synth_terminal` | Number of source trees of the synthesis per kind of annotation, from its `annotations.json`. `synth_supported_by` of 0 means the node rests on the taxonomy alone. Empty without `backbone_build.synthesis_support` |
| `calibration_sigma`, `calibration_weight`, `fitted_age`, `calibration_residual`, `calibration_z`, `calibration_outlier`, `precedence_age`, `precedence_source` | The weighted fit of backbone ages; see [below](#backbone-ages-from-a-weighted-fit) |
| `requery_*`, `conflict_class`, `conflict_detail`, `conflict_confidence` | Re-query of conflicting nodes; see [below](#re-querying-conflicting-nodes) |
| `age_source` | Where the final age comes from: `timetree` (TimeTree's age, kept as it is), `fit` (the weighted fit moved it), `interpolated` (no usable age: placed between two dated nodes) or `root`. Unlike `source`, which records what TimeTree answered, this records what the node ended up with ([#84](https://github.com/naturalis/timegraft/issues/84)) |
| `interpolated_from` | For an `interpolated` node, the two nodes it was placed between: the nearest dated ancestor and the oldest dated descendant, as `n12;n40`, or `n12;tips` where no descendant is dated. An interpolated age moves when either of these moves, or when the clade richness of the node or its anchors changes |
| `query_genera` | The genera of the node whose identifiers were in the query TimeTree answered (`query_ids`), separated by `;`. A changed identifier of one of these genera changes the query. Empty where TimeTree gave no age, and for queries on enclosing taxa (`timetree_attempt` `higher_taxa`), which do not depend on genus identifiers |
| `reference_match`, `reference_time`, `reference_adjusted_time`, `reference_genera` | The node matched against a dated reference tree; see [below](#backbone-ages-from-a-reference-tree). Empty with `backbone_build.reference.mode: off` |

The TimeTree columns describe the query in `query_ids`, the one whose age was used (or dropped, for `dropped_inconsistent` nodes).

## `backbone/genera.tsv`

The first four columns (`genus`, `status`, `ott_id`, `ncbi_id`) are as before. Added, for the static source (with `source: api` the OTT and anchor columns stay empty):

| Column | Meaning |
| --- | --- |
| `ott_resolution` | `col` where OTT had several genera of this name in context and COL chose between them ([#48](https://github.com/naturalis/timegraft/issues/48)); otherwise empty |
| `ott_candidates` | OTT genera of this name, anywhere |
| `ott_candidates_in_context` | Of these, those within `backbone_build.context` |
| `ott_candidate_ids` | For an `ambiguous` genus, the OTT ids it could not choose between |
| `ott_flags`, `ott_sourceinfo` | Flags and source ids of the matched OTT taxon, as in `taxonomy.tsv` |
| `ott_ncbi_ids`, `ott_worms_ids`, `ott_gbif_ids` | All ids of that source in `ott_sourceinfo`. More than one NCBI id means OTT merged records: mostly synonyms, but sometimes a wrong merge, as for *Onchidella* ([#20](https://github.com/naturalis/timegraft/issues/20)). `ncbi_id`, used for TimeTree, is the first |
| `ott_family`, `ott_order`, `ott_class`, `ott_phylum` | Nearest enclosing OTT taxon of each rank |
| `anchor_node` | Node of the synthetic tree the genus is a tip at (see `status`) |
| `anchor_clade_genera` | Genera in the clade of that node; large for a genus attached at the MRCA of its species when one species lies far away ([#51](https://github.com/naturalis/timegraft/issues/51)) |
| `n_species_ott`, `n_species_in_synthesis` | Species of the genus in OTT, and those of them in the synthetic tree |
| `anchor_rule`, `anchor_fallback`, `anchor_basis`, `anchor_species`, `anchor_species_inside`, `anchor_outside_share`, `anchor_outside_species`, `anchor_mrca_node`, `anchor_mrca_clade_genera` | How a genus that is not a node of the synthesis was anchored on its species; see [below](#anchoring-genera-that-are-not-a-node-of-the-synthesis) |
| `records_n` | Reference records of the genus |
| `records_family`, `records_order`, `records_class`, `records_phylum` and their `_share` | The most common name per rank among those records, and the share of records naming that rank that agree. This is the reference lineage that placement concordance compares with OTT ([#49](https://github.com/naturalis/timegraft/issues/49)) |
| `col_*`, `join_ncbi_id`, `join_ncbi_source` | Catalogue of Life as identifier hub; see [below](#catalogue-of-life-as-identifier-hub) |
| `lineage_distance`, `merged_id_distance`, `neighbour_concordance`, `concordance_flag` | Placement concordance ([#49](https://github.com/naturalis/timegraft/issues/49)); see [below](#placement-concordance), with the details in `backbone/concordance.tsv` |
| `placement_action` | Reserved for re-anchoring flagged genera ([#50](https://github.com/naturalis/timegraft/issues/50)); empty |

## `backbone/crown_ages.tsv`

`genus`, `crown_age` and `n_species` are as before. Added: `query_ids`, the species queried, and the same `timetree_*` columns as in `node_ages.tsv`, for the query whose age is used. With `source: api` the table has no rows, as before. Since #54 also `crown_basis`, `n_sampled_species`, `sampled_crown_age` and `global_crown_age`, and a row with an empty `crown_age` for every genus sampled with a single species; see the next section.

## Crown ages from the sampled species

A TimeTree crown age used to be the crown of the whole genus: the MRCA of up to 12 of its species in OTT. In a regional run the genus subtree is built from the species sampled, and its root is their MRCA, which can be much younger. With `crown_query.basis: sampled` (the default, [#54](https://github.com/naturalis/timegraft/issues/54)) TimeTree is asked about the species sampled in the run instead: the species names of the genus's records, with the NCBI ids OTT holds for those names (or COL's, with `col.species` and `high` or `medium` confidence), where at least `min_sampled` (2) have an id and TimeTree finds two.

| `crown_basis` | Meaning |
| --- | --- |
| `sampled` | The crown of the sampled species |
| `global` | The crown of the genus, because the records name no species of it (or `basis: global`) |
| `global_fallback` | The crown of the genus, because fewer than `min_sampled` sampled species have an id, or TimeTree knows fewer than two of them |
| `single_sampled_species` | The genus is sampled with one species: its subtree lies within that species, which the crown of the genus does not describe, so it has no TimeTree crown (`crown_age` empty). `single_species: global` gives it the global crown instead (`global_fallback`) |

`sampled_crown_age` and `global_crown_age` give both answers wherever TimeTree has them, so the effect of the basis is visible per genus. `n_sampled_species` counts the sampled species with an NCBI id.

In the genus step, `provenance.tsv` carries the basis of the crown it used (`crown_basis`), the plausibility test of it against the barcodes (`crown_plausibility`: `plausible`, `implausible` (too old: demoted to an upper bound), `implausible_young` (too young: not used) or empty where not tested; `timetree_ratio`, the TimeTree crown over the barcode age; `ratio_allowed`, the largest ratio slow evolution and saturation explain) and the decision in words (`crown_decision`, for example `timetree[sampled] implausible (ratio 59.5 > 10.5): midpoint of barcodes and timetree[sampled]`; it ends in `saturation factor at its cap` where the test or the barcode cap used the saturation factor at its cap, [#136](https://github.com/naturalis/timegraft/issues/136)). The test is described under [crown ages and rates](configuration.md#crown-ages-and-rates).

## Backbone ages from a weighted fit

Before [#52](https://github.com/naturalis/timegraft/issues/52), a TimeTree age that was not younger than that of its nearest dated ancestor was dropped: the ancestor won, by its position in the tree, however weak its evidence. TimeTree ages that are too young usually come from queries that did not span the node, and those can then override better supported, older ages below them; the 27-genus crab clade at 54.9 Ma above Eubrachyura at 156.8 Ma is the example in the holistic analysis.

With `ages.method: fit` (the default) every TimeTree age is a soft constraint instead, and all backbone ages are fitted together (`timegraft.agefit`):

- **On a log scale,** so that a factor two weighs the same at 5 and at 500 Ma.
- **Weighted by the evidence.** The uncertainty of each age (`calibration_sigma`, the standard deviation of its log) comes from TimeTree's confidence interval where it gives one (taken as 95%), else from the spread of the study estimates (the standard error of their mean log), else `sigma_single` (0.5, about a factor 1.65) for a single estimate. It is never below `sigma_floor` (0.1), and is multiplied by `higher_taxa_factor` (2) for ages through enclosing taxa and by `taxonomy_only_factor` (1.5) for nodes no source tree of the synthesis supports. The weight is 1/sigma².
- **Under a hard constraint:** every age is younger than that of its nearest calibrated ancestor by at least `min_gap` (1%) per edge between them, so no branch has length zero. The fit is an exact weighted isotonic regression on the tree of calibrated nodes (checked against a general solver, ties and fixed nodes included).
- **Robust.** A calibration more than `huber_k` (1.5) sigma from the fit is down-weighted (Huber weights, refitted until stable), so that one wild age does not drag its neighbours; beyond `outlier_z` (3) sigma it is reported as an outlier.

A configured root age (`root_age`, where TimeTree has none) is held exactly, as a hard constraint; calibrations that would be older are fitted just below it. A TimeTree age equal to that of its nearest calibrated ancestor still means TimeTree does not resolve the node, and is not used. Nodes without a calibration are interpolated between the fitted ages, as before.

**Which of TimeTree's times a calibration uses** ([#108](https://github.com/naturalis/timegraft/issues/108)). Every TimeTree answer has two times. `age` is its summary over studies, a robust average (the Huber estimator, by TimeTree's FAQ). `adjusted_age` is the time after TimeTree smooths its tree to make it ultrametric, where conflicting studies left an ancestor younger than a descendant. The Iberian answers show that TimeTree then pools the two into one time, as an isotonic fit does. `ages.timetree_time.use` chooses:

- `replace` (the default): the summary, but the adjusted time where the two differ by more than `factor` (1.5). There TimeTree's own tree contradicts the summary; on the Iberian run 8 of the 17 such summaries rest on a single study.
- `raw`: the summary only, as before #108.
- `adjusted`: the adjusted time for every calibration. Where TimeTree pooled a node with its parent, both get one time, and the child is then left out as not resolved by TimeTree, as above.
- `downweight`: the summary, with its sigma multiplied by `sigma_factor` (3) where the two differ by more than `factor`.

On the Iberian backbone `replace` changes 17 of 387 calibrations: 53 node ages and 88 stems move by more than 10%, the stem of *Deosergestes* and *Eusergestes* from 7.7 to 44.6 Ma. `adjusted` moves 220 node ages and 356 stems and leaves 57 calibrations out; ages perturbed by noise then move more (90% quantile 1.535 against 1.487). `downweight` changes nothing that matters: the out-of-order answers conflict with no neighbour, so less weight leaves them where they are (`data/iberia/consistency/benchmark/results_108/`). The re-query diagnostic (#53) reads its second answer at the same choice of time as the first, so `requery_age` compares like with like. The legacy arm of the benchmark (`legacy.yaml`) keeps `use: raw`.

**Whether TimeTree dated the intended node** ([#108](https://github.com/naturalis/timegraft/issues/108), `timegraft.ttcheck`). TimeTree answers from its own tree, so where that differs from OToL's synthesis, or does not resolve the node, it dates another node than the one asked about. Its tree refines the NCBI taxonomy: on the Iberian run, every named node it reported (2,158 of 2,164 whose lineages are known; the other six are NCBI clades added since TimeTree's NCBI release) is the NCBI common ancestor of the ids it recognised. The genera of the run in TimeTree's node, by their NCBI lineages in ChecklistBank's copy of the NCBI taxonomy, are compared with those of the backbone node (`timetree_node_check`). A named answer is compared through the taxon TimeTree reports (`mrca_ncbi`), which is the node it dated. An unnamed one (`mrca_ncbi` 0, a clade TimeTree made when resolving an NCBI polytomy) lies within the NCBI common ancestor of the recognised ids, and is compared through that:

- `narrower`: the taxon lacks a genus of the node (whether or not it also holds genera outside it). For an unnamed answer, so does a coverage probe below that finds a genus of the node outside TimeTree's node;
- `wider`: it holds genera outside the node and lacks none. An unnamed one is probed with such genera, nearest first;
- `probed_outside`: an unnamed `wider` answer whose outside probes all came back outside;
- `match`: the same genera;
- `unchecked`: a lineage is missing, today's NCBI places a recognised id outside the reported taxon, or no probe could be made.

A probe asks TimeTree again with one genus added, up to `probes` (3) genera it knows, and compares TimeTree's own id of the node it dated (`mrca_ttid`): the same id means the genus is inside. Unnamed answers that pass are also probed for coverage, with genera of the node that no recognised id stands for, one from each child in turn: TimeTree's clade within the NCBI ancestor can leave some out. On the named answers, whose content is known, the outside probe found the outside genus inside in all 31 cases it could decide. `timetree_probes` lists the genera probed, each with `in` or `out`.

With `ages.node_check.mode: reject`, `wider` and `narrower` answers are not used: the node is interpolated (`source` `interpolated_timetree_other_node`), and `timetree_age` and `timetree_adjusted_age` keep TimeTree's answer. The root keeps its answer whatever the check says, since nothing else would date it. `report` (the default) only records the outcome, and the ages are those without the check; `off` (or a run without the NCBI lineages) skips the check, as does the legacy arm of the benchmark. With `reject`, on the Iberian backbone 118 of 454 answers are rejected (99 `wider`, 19 `narrower`, 9 of these by a coverage probe), 94 pass their outside probes and 18 stay unchecked. 137 node ages and 187 stems change by more than 10% against the ages before #108, with robustness to noisy ages unchanged (`data/iberia/consistency/benchmark/results_108/`).

`reject` is not the default because it makes the ages depend on which genera a run samples. Whether an answer is `wider` or `narrower` depends on the genera in the backbone, so with half of them dropped about 7% of the answers switch between used and rejected, and a switch replaces a TimeTree age by an interpolation over a long gap, or the reverse. In the release gate of #108 this raised the 90% quantile of the factor by which clade ages move with half the genera dropped (metric 5c) from 1.271 to 1.391 (1.255 with step 1 alone), and the rank correlation of PD carried through to the final tree in the same experiment (6f, 100 genera with five units each) fell to 0.9196, below its threshold of 0.9212 (0.9276 with step 1 alone). Making the check stable under sampling is [#123](https://github.com/naturalis/timegraft/issues/123); matching TimeTree's own tree instead of querying it is [#118](https://github.com/naturalis/timegraft/issues/118), needed for whole-database builds ([roadmap](roadmap.md)). The check asks ChecklistBank for one lineage per genus and per recognised id, and TimeTree for up to three probe queries of each kind per unnamed answer, all cached.

**What else to do with such an answer** ([#123](https://github.com/naturalis/timegraft/issues/123)). `ages.node_check.mode` also offers `bound` (a `wider` answer is an upper bound on the node's age and a `narrower` one a lower bound; the ages are fitted without them, every bound the result breaks becomes a calibration at the bound, and the ages are fitted again until none is broken; `timetree_check_use` records `upper_bound` or `lower_bound`, with `:used` for those that became calibrations, source `timetree_bound_fit`), `downweight` (the answer is kept, its sigma multiplied by `sigma_factor`), and `attach` or `attach_bound` (a named answer is moved to the backbone node holding exactly the run's genera of the taxon TimeTree reports, where that node has no answer of its own that is kept: source `timetree_attached_fit`, and `calibration_from` names the node the answer came from; the rest is rejected or bounded). `ages.node_check.basis: clade` decides which answers date another node on whole clades instead of the genera of the run, so that the outcome does not change with the sample: the clade of the synthesis node behind the backbone node against the OTT taxon of TimeTree's NCBI taxon, each with all genera of the synthesis below it (`timegraft.otol_static.CladeCheck`). An answer is `narrower` where more than `tolerance` (0.1) of the clade's genera are outside the taxon, and a named one `wider` where more than `tolerance` of the taxon's genera are outside the clade; an unnamed answer lies somewhere within its NCBI ancestor, so it can only be found `narrower`, and is otherwise kept (`timetree_clade_check` gives the outcome and both shares). On the Iberian backbone, whole clades with bounds is the only combination that is more robust to subsampling than `report` on both measures (5c 1.220 against 1.255, 5d 1.436 against 1.495), with robustness to noise unchanged; with the genera of the run, bounds lower 5d to 1.34 but not 5c, because the check itself switches with the sample in 135 of 1,289 shared clades, against 24 on whole clades (`data/iberia/consistency/benchmark/results_123/`). The default stays `report` until 6f and the gate have been run on it.

`ages.method: precedence` gives the rule before #52. Whichever method is used, `node_ages.tsv` also gives the precedence ages, so the two can be compared during the validation period.

| Column | Meaning |
| --- | --- |
| `source` | With the fit: `timetree_fit` or `timetree_higher_taxa_fit` for a calibrated node (with `_outlier` appended for outliers), `configured`, `interpolated` or `interpolated_unresolved_in_timetree`. With precedence, as before |
| `calibration_sigma`, `calibration_weight` | Uncertainty of the calibration as above, and its weight: after down-weighting with the fit, 1/sigma² with precedence. Filled in either method, so that the conflict metrics of both use the same weights |
| `fitted_age` | The fitted age (equal to `age`) |
| `calibration_residual`, `calibration_z` | log(fitted / TimeTree), and that over sigma |
| `calibration_outlier` | `yes` beyond `outlier_z` |
| `timetree_adjusted_age` | TimeTree's adjusted time for the same answer (#108) |
| `calibration_age` | The age the calibration used: `timetree_age` or `timetree_adjusted_age`, by `ages.timetree_time` (#108). The conflict metrics and the hold-out of the gate use it |
| `timetree_node_check` | Whether TimeTree's answer dates the intended node: `match`, `probed_outside`, `wider`, `narrower` or `unchecked`; empty with `ages.node_check.mode: off` (#108) |
| `timetree_ncbi_ancestor` | The NCBI common ancestor of the ids TimeTree recognised |
| `timetree_genera_outside`, `timetree_genera_missing` | Genera of the run within that ancestor outside the node, and genera of the node outside it |
| `timetree_probes` | The genera added, one at a time, to probe an unnamed answer |
| `timetree_check_use` | What `ages.node_check.mode` did with an answer that dates another node: `rejected`, `downweighted`, `upper_bound` or `lower_bound` (with `:used` where the bound became a calibration), or `attached_to:<node>`; empty where the answer is used as it is (#123) |
| `calibration_from` | For a node calibrated with another node's answer (`attach`), that node (#123) |
| `timetree_clade_check` | With `ages.node_check.basis: clade`: the outcome on whole clades (`match`, `wider`, `narrower` or `unchecked`), with the share of the clade's genera missing from TimeTree's taxon and of the taxon's genera outside the clade (#123) |
| `precedence_age`, `precedence_source` | Age and source of the node under the precedence rule, for comparison |

`metadata.json` gives conflict metrics over all calibrations, for the final ages and for the precedence ages: the median, 90th percentile and largest factor between age and TimeTree's, the number off by more than a factor 1.5 (`severe`), the root mean square of residuals over sigma, and the number of outliers.

## Backbone ages from a reference tree

TimeTree answers an `mrca` query from its own tree, and #108 checks after the fact whether the answer dates the node that was asked about. With a copy of a dated TimeTree tree that check is not needed: `backbone_build.reference` (#118, `timegraft.ttmatch`) dates a backbone node by the node of the reference tree with the same genera. The reference is a Newick tree with branch lengths in Ma and species or genus names as tips (`raw`, the summary times), and optionally the same tree smoothed to be ultrametric (`adjusted`). For TimeTree's 2015 TimeTree of Life these are its unsmoothed and smoothed trees; their times of a node correspond to an answer's `age` and `adjusted_age`.

Only genera of the run that the reference holds count, and of those only the genera that are monophyletic in the reference among them: a genus scattered over the reference (paraphyletic, or a homonym elsewhere) would make every node around it look wrong. A genus the reference holds as a group, but far from where the backbone puts it, is left out too (*misplaced*): adding it to its nearest backbone relatives (the smallest backbone node with at least three other usable genera) makes their common ancestor in the reference more than three times older. That catches homonyms the reference holds only in another kingdom, such as the orchid *Liparis* for the snailfish *Liparis*; a genuine difference between the trees moves a genus a few nodes, not that far. `metadata.json` lists the scattered and the misplaced genera. Each internal node of the backbone then gets one of four outcomes in `reference_match`:

| Outcome | Meaning |
| --- | --- |
| `matched` | The covered genera of at least two children are present, and their common ancestor in the reference holds no other covered genus: the reference has a node with the same content, up to genera it lacks. `reference_time` is that node's time, and `reference_adjusted_time` the time of the same node in the smoothed tree, where it holds that node too |
| `unresolved` | The common ancestor holds other covered genera, but is a polytomy of which the node's genera make up whole children: the reference does not resolve the node |
| `conflict` | The common ancestor holds other covered genera otherwise: the trees disagree |
| `untestable` | Fewer than two children have a covered genus: the reference cannot tell this node from one below it |

`reference_genera` is the number of covered genera in the reference's common ancestor of the node's genera.

With `mode: match` a matched node takes the reference time as its calibration (source `timetree_tree`; `timetree_attempt` `tree`), with the adjusted time chosen under `ages.timetree_time` as for an answer, and is not queried. Every other node is queried and checked as before. With `mode: only` the other nodes are not queried but interpolated, with the outcome as their source (`interpolated_reference_unresolved`, `…_conflict`, `…_untestable`). A matched node has no study estimates behind it, so its calibration has the uncertainty of a single estimate (`ages.fit.sigma_single`), and the node check of #108 does not apply to it: it was matched by content.

## Re-querying conflicting nodes

A TimeTree age in conflict with the rest of the tree has two common causes, which leave different traces ([#53](https://github.com/naturalis/timegraft/issues/53)). A query whose picks do not straddle the node in TimeTree's own tree dates a shallower node: the age is too young, never too old (*under-spanning*). A taxon that OToL and TimeTree place differently (a misplaced genus, a genus that is not a natural group, a wrong id) makes TimeTree date another split than the one in the backbone, however it is asked (*topology*). Asking again with picks that share no taxon with the first query tells them apart.

**Which nodes.** A calibration at least `requery.z_trigger` (2) sigma from the fit, an outlier of the fit, and both nodes of a conflict that the precedence rule would resolve with a ratio of `ratio_trigger` (1.5) or more (so this works with `ages.method: precedence` too).

**Which picks.** For each side of the node, genera not used in the first query, spread over the clade; where every genus of a side was used, other species of the same genera. No NCBI id of the first query is used again. If TimeTree does not find taxa on two sides, up to `attempts` (3) further disjoint sets are tried.

**Classes**, comparing the re-query age with the first and with what the rest of the tree says (the fitted age, or the precedence age):

| `conflict_class` | `conflict_detail` | Reading |
| --- | --- | --- |
| `under_spanning` | `moved_older` | The first age was younger than the rest of the tree, and the re-query is older by more than `move` (1.25) and closer to the rest of the tree: the first picks did not span the node |
| `pick_specific` | `moved_younger` | The first age was older than the rest of the tree, and the re-query is younger and closer to the rest of the tree: one of the first picks is placed elsewhere by TimeTree |
| `topology` | `stable_young`, `stable_old` | The re-query gives the same age (within `move`) and the conflict stands: OToL and TimeTree disagree about the node or the taxa in it |
| `consistent` | `close_to_reference` | The first age was within `move` of the rest of the tree and the re-query agrees: no conflict to explain. Typically the partner of a conflict whose other node was at fault |
| `unresolved` | `no_answer`, `no_disjoint_picks`, `contrary` | TimeTree found taxa on fewer than two sides, every taxon of a side was used in the first query, or the re-query moved away from the rest of the tree, or past it beyond what the tree allows: the evidence does not suffice |

"Closer to the rest of the tree" means nearer the reference age, or strictly between the ages of the node's nearest dated descendants and nearest dated ancestor. The second test matters because the reference is a compromise that the first age has pulled towards itself: an under-spanned node is fitted just above its descendants, and its true age can lie well beyond that.

`conflict_confidence` is `high` when the move is decisive (by 1.5 or more, or within 1.1 for `topology`) and both ages rest on two or more usable estimates (positive ones; TimeTree can return sentinels such as -1), `medium` when one of those holds, `low` when neither does; empty for `unresolved`.

**Using the result.** The classes are a diagnostic, for reviewers: they say whether a conflicting TimeTree age is likely the picks' doing or a difference of topology between OToL and TimeTree, which helps when a node age is checked by hand (for example the expert checks #78 and #79). No age depends on them: the backbone is the same with `requery.mode: off`. On the Iberian run 22 of 784 backbone nodes are re-queried, at about 3 seconds of a 30-second backbone build: 13 get no usable answer (`unresolved`), 4 are `topology`, 4 `consistent` and 1 `under_spanning`.

**Why there is no `apply` mode.** Until [#86](https://github.com/naturalis/timegraft/issues/86), `mode: apply` let the re-query age replace the first for `under_spanning` and `pick_specific` nodes, and fitted again. It was measured end to end in #73 and removed in #86, because the fit already does what it would: on the Iberian run it replaced one calibration (54.9 Ma, re-query 156.8 Ma), which the fit had already flagged as an outlier (`timetree_fit_outlier`) and dated at 168.6 Ma; replacing it moved 9 node ages by at most 0.52% and no crown age by 10% or more.

| Column | Meaning |
| --- | --- |
| `requery_trigger` | Why the node was re-queried: `z`, `outlier`, `conflict`, separated by `;` |
| `requery_ids`, `requery_age` | The NCBI ids of the re-query that gave an answer (or of the last tried) and TimeTree's age for them |
| `requery_mrca_ncbi`, `requery_n_estimates` | The node TimeTree dated and the usable estimates behind it, to compare with `timetree_mrca_ncbi` and `timetree_n_estimates` of the first query |
| `conflict_class`, `conflict_detail`, `conflict_confidence` | As above |

In `metadata.json`, `ages.requery` counts the re-queried nodes by class, detail and confidence.

## Catalogue of Life as identifier hub

Each genus is matched once against a fixed release of the Catalogue of Life on ChecklistBank ([#48](https://github.com/naturalis/timegraft/issues/48)), with the lineage of its reference records (`records_*`) and the kingdom of `backbone_build.context` as classification context, so that homonyms resolve to the right taxon. From the COL usage, the NCBI and OTT ids of the same name are found through ChecklistBank's names index, and every candidate's classification is compared with COL's: a candidate is only taken if it shares a taxon between phylum and tribe with COL, and the one that shares most wins.

COL is used for identifiers only. The topology still comes from the OTT and synthesis release files, and COL changes a join in two places only:

- **Which NCBI id goes to TimeTree** (`backbone_build.col.join: col`, the default). Where COL's NCBI id is one of the ids OTT merged into the genus but not the one OTT lists first, or OTT has none, the COL id is used, if COL's match is of `high` or `medium` confidence. A COL id that OTT does not hold is never used, only reported (`col_ncbi_vs_ott` = `different`): that is a disagreement for placement concordance ([#49](https://github.com/naturalis/timegraft/issues/49)) to weigh. Species ids are not changed. `join: ott` restores the earlier behaviour.
- **OTT homonyms.** Where OTT has more than one genus of the name within the context and the genus would be left `ambiguous`, the OTT id COL leads to is taken, if it is one of them (`ott_resolution` = `col`).

| Column | Meaning |
| --- | --- |
| `col_id` | COL id of the accepted taxon (for a synonym, of its accepted name) |
| `col_release` | ChecklistBank dataset key of the release, e.g. 316691 for COL26.10 XR |
| `col_match_type` | ChecklistBank's match type: `exact`, `variant` (same name, other or no authorship), `canonical`, `ambiguous`, `higherrank` (only a higher taxon fits the context), `none` |
| `col_name`, `col_rank`, `col_status` | The matched usage; `col_status` is `accepted` or a kind of synonym |
| `col_accepted_id` | For a synonym, the accepted taxon |
| `col_context` | Context the match was made with: `records` (record lineage and kingdom), `kingdom` (the record lineage did not fit COL, so only the kingdom was used), `none` |
| `col_source`, `col_sector` | `base` for a taxon from the expert-curated base release, `xr` for one added in the extended release; the COL sector it came from |
| `col_family`, `col_order`, `col_class`, `col_phylum` | COL's classification |
| `col_alternatives` | For an `ambiguous` match, the COL ids it could not choose between. The genus is left unresolved |
| `col_confidence` | `high`: matched with the record lineage, accepted, from the base release, one NCBI candidate. `medium`: matched only with the kingdom, a synonym, or the NCBI id needed the classification to choose between homonyms. `low`: added in XR only. Empty: unresolved. Only `high` and `medium` change a join; later scores can weigh the rest |
| `col_ncbi_id`, `col_ott_id` | NCBI and OTT ids derived from the COL taxon. The OTT ids come from OTT 3.7.2 in ChecklistBank and are compared with, not used instead of, the release in use |
| `col_ncbi_candidates`, `col_ott_candidates` | All ids of the name in the names index |
| `col_ncbi_path`, `col_ott_path` | `names_index` (one candidate, classification agrees), `names_index+classification` (several, one agrees best), `disagrees` (none shares a taxon with COL), `ambiguous` (several agree equally; left unresolved), `none` |
| `col_ncbi_vs_ott` | How `col_ncbi_id` relates to OTT's ids: `same` as the one OTT uses, `merged` (another id OTT holds), `different`, or empty |
| `col_ott_vs_ott` | Whether `col_ott_id` is the OTT id of the match: `same`, `different`, or empty |
| `join_ncbi_id`, `join_ncbi_source` | The NCBI id the genus was sent to TimeTree with, and whether it is OTT's (`ott`) or COL's (`col`) |

With `backbone_build.col.species: true`, every species name of the records is resolved too, into `backbone/col_species.tsv` (`genus`, `species`, the COL match and confidence, the NCBI id derived from it, and the NCBI id OTT has for the name, `ott_ncbi_id`). This is one query per name and off by default; it is meant for crown ages from the sampled species ([#54](https://github.com/naturalis/timegraft/issues/54)). Otherwise the file has only its header.

**Reproducibility.** `col.release` is a ChecklistBank dataset key, by default 316691 (COL26.10 XR, 16 October 2026). An alias such as `3LXR` also works but follows the latest release; the key it resolved to is in `metadata.json` and the log warns. Every ChecklistBank answer is cached in `backbone_build.cache` under keys starting with `col:` and the release key, so a run with the same release and cache gives the same result without network access.

## Anchoring genera that are not a node of the synthesis

A genus that is not a node of the synthetic tree (in Iberia, 149 of 1,218) is anchored on its species there. The MRCA of all of them, the rule before [#51](https://github.com/naturalis/timegraft/issues/51), lets a single stray species (a misidentification, a species that belongs elsewhere, a regional subset of a global genus) pull the anchor, and the stem age with it, deep into the tree: *Carassius* hung at the base of a clade of 277 genera because two of its five species sit elsewhere. With `anchoring.rule: majority` (the default) the anchor is instead the smallest clade holding more than `anchoring.share` (default half) of the species; clades holding more than half of the same species are nested, so that clade is unique. `share` must therefore be at least 0.5, and below 1, since no clade holds more than all of them; other values are refused.

**Which species.** Those sampled in the run (the species names of the genus's records found in OTT), where at least `min_sampled` (default 2) of them are in the synthesis: the genus subtree is built from those units, so that is the clade it should hang from. Otherwise all species of the genus in OTT.

**Fallbacks.** With fewer than `min_species` (default 3) species in the synthesis there is no majority to speak of, and the MRCA is used (`too_few_species`). Where no clade smaller than the MRCA holds a majority, because the species are scattered, the MRCA is used too (`no_smaller_majority`). With a single species, the genus hangs from its parent, as before. Genera that are a node of the synthesis, or that are only attached at an enclosing taxon, are not affected. `anchoring.rule: mrca` with `prefer_sampled: false` gives the rule before #51.

| Column | Meaning |
| --- | --- |
| `anchor_rule` | `majority` or `mrca`: which rule set the anchor. Empty for genera that are a node of the synthesis or attached at an enclosing taxon |
| `anchor_fallback` | Why the MRCA was used under the majority rule: `too_few_species`, `no_smaller_majority`; empty otherwise |
| `anchor_basis` | `sampled` (the run's species) or `all` (all species in OTT) |
| `anchor_species`, `anchor_species_inside` | Species used, and those in the clade anchored at |
| `anchor_outside_share`, `anchor_outside_species` | The share of them left outside that clade, and their names (at most ten) |
| `anchor_mrca_node`, `anchor_mrca_clade_genera` | The MRCA of all of them and the genera in its clade: where the earlier rule would have put the genus, against `anchor_node` and `anchor_clade_genera` for where it is now |

The status of a genus anchored on a majority clade is `attached_at_majority`. For a re-anchored genus (#50) these columns describe its original anchoring.

## Placement concordance

Is each genus where OToL puts it? Three checks, each independent of OToL's placement and of the others, test that before any age is derived from the placement ([#49](https://github.com/naturalis/timegraft/issues/49)). The checks themselves change nothing; what is done with a flagged genus is described [below](#re-anchoring-flagged-genera) ([#50](https://github.com/naturalis/timegraft/issues/50)).

| Check | Question | Distance |
| --- | --- | --- |
| Reference lineage | Where in OTT is the family that a reference classification gives the genus? The reference is COL's classification where COL resolved the genus, otherwise the most common family among its records (`reference_source`); without a family in OTT, the order, then the class | Rank level at which the genus's OTT lineage and that taxon's part |
| Merged ids | Where OTT merged more than one NCBI id into the genus (`ott_ncbi_ids`), how far apart are they in NCBI Taxonomy (read from ChecklistBank)? | Rank level at which the widest pair parts |
| Barcode neighbours | Do the genera the genus's units come closest to outside the genus (`best_other_genus` in `units/screened.tsv`) share a phylum with its sisters in the backbone? Phyla from COL, else from the records | Share of those hits in a phylum of the sisters, with at least `min_hits` hits |

A rank level is 0 where the lineages agree (the genus lies within the reference family, or the ids are of one taxon), then 1 family, 2 superfamily, 3 order, 4 class, 5 phylum and 6 kingdom: the highest rank among the taxa below the last shared one, so two phyla that meet at an unranked node such as Bilateria still part at phylum level. Where a reference name is held by more than one OTT taxon, the closest is used, so a homonym never makes a genus look misplaced.

A lineage or merged-id check fails when the level is at least `concordance.flag_level` (default `class`); the neighbour check fails when the share is at most `max_share` (default 0, no hit at all in a sister phylum). Each check alone fails for reasons other than misplacement (classification differences, slow mitochondrial evolution in sponges, contaminated units), and those reasons do not coincide; a genus is therefore flagged when `min_flags` (default 2) checks fail. The lineage check may also flag on its own, when the lineages part at `concordance.lineage_alone_level` (default `class`) or above ([#71](https://github.com/naturalis/timegraft/issues/71)): a wrong match that leaves no second NCBI id behind (OTT gave the genus's name to another animal) can fail no other check within a phylum, and the neighbour check needs five hits. In the clean Iberian run the lineage check fails at class level or above for one genus only, *Onchidella*, which is truly misplaced; the other lineage differences are renamings and differing classifications at family or order level. The risk is a reference lineage that is itself wrong, which would now move a genus on its own; `lineage_alone_level: off` restores the two-check rule, and the genera concerned are marked in `flag_rule`.

`backbone/concordance.tsv` has one row per genus, sorted for review (most failed checks first, then the widest split):

| Column | Meaning |
| --- | --- |
| `rank` | Position in the review order |
| `genus`, `status`, `ott_id`, `ott_family`, `ott_class`, `ott_phylum` | The genus and its OTT placement |
| `reference_source`, `reference_taxon` | `col` or `records`, and the reference taxon used, as `rank:name` |
| `lineage_mrca`, `lineage_split`, `lineage_distance`, `lineage_flag` | Last OTT taxon the placement and the reference taxon share, the rank they part at, its level, and whether the check failed (`yes`) |
| `merged_ncbi_ids`, `merged_mrca`, `merged_split`, `merged_id_distance`, `merged_flag` | The same for the NCBI ids OTT merged into the genus; empty where it has one |
| `neighbour_hits`, `neighbour_phyla`, `sister_phyla`, `neighbour_concordance`, `neighbour_flag` | Units with a nearest unit in another genus, the phyla of those genera with counts, the phyla of the backbone sisters, the share in a sister phylum, and whether the check failed |
| `n_evaluable`, `n_flags`, `severity` | Checks that could be made and that failed; the widest split level found |
| `concordance_flag` | `flag` (at least `min_flags` checks failed, or the lineage check alone at `lineage_alone_level` or above), `review` (one failed otherwise), empty (none failed) or `not_evaluable` (no check could be made, e.g. the genus is not in OTT) |
| `flag_rule` | Why a genus is flagged: `two_checks`, or `lineage_alone` ([#71](https://github.com/naturalis/timegraft/issues/71)); `two_checks` wins where both apply. Empty for genera not flagged |

The four columns in `genera.tsv` are `lineage_distance`, `merged_id_distance`, `neighbour_concordance` and `concordance_flag`. How these settings behave on the Iberian run, with every genus each check fails on, is in `data/iberia/consistency/README.md`.

## Re-anchoring flagged genera

A genus that placement concordance flags sits in the wrong clade of the synthetic tree, and its stem age, the ages above it, its own outgroup and those of its neighbours all follow from that placement. It is therefore moved before any of these are derived ([#50](https://github.com/naturalis/timegraft/issues/50)); the TimeTree queries, the interpolation and the outgroups are then built from the corrected backbone as for any other genus, and the enclosing taxa used for TimeTree queries become those of the new place.

**When.** With `reanchor.mode: apply` (the default), a genus is moved when its `concordance_flag` is `flag` and its `severity` is at least `reanchor.min_severity` (default `class`). `mode: report` makes the same decisions and records them (`would_reanchor`) without changing anything; `mode: off` skips them (written unquoted, YAML reads `off` as false, which is taken to mean the same). Re-anchoring needs `concordance.enabled`.

**Where to.** To the most specific taxon of the genus's reference lineage that OTT holds (the reference family, else order, else class), taking only an OTT taxon of that name whose own lineage contains a higher name of the reference lineage. A name that OTT holds only elsewhere, or more than once without exactly one copy agreeing, is passed over for the next rank, so a homonym is never chosen; if no rank qualifies, the genus stays where it is and is recorded as `flagged_no_target`. A target given as `ott:<id>` in the curated table must exist in the loaded taxonomy. The genus is attached in the synthetic tree at that taxon's node; where the taxon is not a node of the synthesis, at the MRCA of its members there; failing that, at its nearest ancestor that is. The genus's own synthesis node and species are left out of that search, since they are what is misplaced.

**Within the target.** Where the target is resolved in the synthesis, its node is the crown of the family, not the genus's place in it: attached there, the genus's stem becomes the family's crown, and the genus that used to be its sister loses its sister. So with `reanchor.within_target: majority` (the default; [#70](https://github.com/naturalis/timegraft/issues/70)) the genus is attached within the target, on those of its species (by OTT id, under its matched taxon) that the synthesis places inside the target node, with the anchoring settings of #51: the species sampled in the run where at least `anchoring.min_sampled` of them are inside, otherwise all; their majority clade with at least `anchoring.min_species` of them, their MRCA with fewer, the parent of a single one. Species of another animal merged into the genus lie outside the target and are not counted. Where none of the genus's species is inside the target, it is attached at the target's node, as before.

**Species found by name.** The species under the matched taxon are not always the genus's own. Where OTT gave the genus's name to another taxon without its species (the genus's own taxon renamed, or its species under another entry), or where OTT left some species outside their genus (directly under the family, say), the matched taxon has none of them inside the target. With `reanchor.species_by_name: true` (the default; [#101](https://github.com/naturalis/timegraft/issues/101)) the species named after the genus (`<Genus> ...`, rank species, not extinct) that OTT places within the target taxon, and the synthesis inside the target node, are then used in the same way, and `;by_name` is added to `reanchor_how`. Those species, all of them within the target taxon in OTT, also give the NCBI species ids the genus is dated with, in place of those of the matched taxon, which belong to the other animal. This holds whether or not the identifier check below is on: `check_ids` only decides whether those ids are filtered. The genus id stays that of the matched taxon, checked as before when the check is on. Only genera of the run are indexed by name, in the pass over the taxonomy that collects their species. A homonym within the target would need OTT to hold two genera of that name in one family, which the choice of the target already rules out. With `species_by_name: false`, such a genus goes to the target's node, as with #70 alone.

Where the target is not in the synthesis at all, neither as a node nor through its members, the genus goes to the nearest enclosing node as before (`enclosing_node`): that clade is larger than the target, so the genus is not placed within it. That is the case for *Onchidella*: none of the species of the taxon OTT merged is inside Onchidiidae in the synthesis. With `within_target: off`, every moved genus goes to the target's node.

**Identifiers.** Moving a genus does not correct the identifiers it is dated with. Where OTT merged two genera of the same name, its taxon holds the species, and the NCBI ids, of both animals (*Onchidella*: 32 gastropod and 36 sand dollar names), so the nodes above a corrected genus, or its own TimeTree crown, could still get the age of the split between the two. With `reanchor.check_ids: true` (the default) every NCBI id of a moved genus is therefore checked before it is sent to TimeTree ([#69](https://github.com/naturalis/timegraft/issues/69)): its genus id (after the COL join) and its species ids from OTT, for the node queries, and the species ids of its crown queries, both of the whole genus and of the species sampled. Each id's NCBI classification (from ChecklistBank, through the cache) is compared with that of the place the genus was moved to: the target taxon, or the nearest taxon above it that NCBI classifies. Comparing NCBI with NCBI keeps differences in naming between COL, the records and NCBI out of it. An id is kept when the two lineages part below `reanchor.min_severity` (class, by default; an NCBI family that differs from COL's is fine), and dropped when they part at that rank or above, when NCBI does not classify it, or when there is nothing to check against: for a genus known to be misplaced, an id that cannot be checked is not trusted. Where nothing is kept, the nodes above the genus are queried with the other genera of the clade or, failing those, with the higher taxa of its new place, and it has no TimeTree crown. Genera that were not moved are not checked.

**Curated table.** `reanchor.overrides` names a TSV with columns `genus`, `action`, `target`, `source` and `note`. `action` is `keep` (never move this genus, whatever the checks say) or `reanchor` (move it to `target`, given as `rank:name` such as `family:Onchidiidae` or as `ott:<id>`, flagged or not). `source` and `note` record who decided and why. `config/placement_overrides.tsv` is an empty table to start from.

Columns in `genera.tsv`:

| Column | Meaning |
| --- | --- |
| `placement_action` | `reanchored`; `would_reanchor` (mode `report`); `kept_override` (flagged, but `keep` in the table); `flagged_no_target` (flagged, but no taxon of the reference lineage could be found or placed); empty for every other genus |
| `original_status`, `original_anchor` | The `status` and synthesis node of the genus before the move. After a move, `status` is `reanchored:<node>` and `anchor_node` is the new node |
| `reanchor_target` | The taxon moved to, as `rank:name (ott<id>)` |
| `reanchor_how` | How it was chosen (`reference_lineage` or `override`), how the target was placed (`taxon_in_synthesis`, `mrca_of_members`, `ancestor_in_synthesis`) and, with `within_target: majority`, where within the target the genus went (`majority_clade_in_target`, `mrca_in_target`, `species_in_target`, `target_node` where none of its species is inside, or `enclosing_node` where the target is not in the synthesis and the genus went to the enclosing node), and a fourth part, `by_name`, where its species were found by name inside the target (#101), separated by `;`. For `flagged_no_target`: `no_agreeing_target` (OTT holds the reference names, but none uniquely with a lineage that agrees; `reanchor_target` is the last one tried), `no_target` (OTT holds none of them) or `override_not_found` |
| `reanchor_species_inside` | How many species of the genus the synthesis places inside the target: those the attachment within the target was based on (#70), found by name where `reanchor_how` ends in `by_name` (#101). Empty with `within_target: off`, and where the target is not in the synthesis (`enclosing_node`) |
| `reanchor_trigger` | The concordance result that triggered it: checks failed and made, severity and the three metrics |
| `reanchor_source`, `reanchor_note` | `auto`, or `override:<source>` with the note from the table |
| `reanchor_ids_checked`, `reanchor_ids_dropped` | NCBI ids of a moved genus checked against its new place, and how many of them were dropped, the genus id among them (#69). Empty for genera that were not moved, or with `check_ids: false` |

`ott_family` to `ott_phylum` keep OTT's own lineage, which is what was wrong. In `concordance.tsv`, `placement_action`, `reanchor_how` and `reanchor_species_inside` repeat those of `genera.tsv`, and `neighbour_concordance_after` gives the barcode-neighbour check again on the corrected topology, for every genus, so that a correction can be seen to make the neighbours agree (for the genus and for its former sisters). For moved genera, `concordance.tsv` also lists the identifier check (#69): `reanchor_ids_against`, the taxon checked against as `rank:name (ncbi:<id>)` (`none` if there was none); `reanchor_kept_ids`, the ids kept; and `reanchor_dropped_ids`, those dropped, each with its reason (`parts_at_<rank>`, `unclassified` or `no_reference`). Both lists are separated by `;`, and the genus id is marked `genus:`. `metadata.json` counts the ids checked and dropped by reason, and lists the moved genera that were left without any id.

## Screening units

`units/screened.tsv` (format 2, [#55](https://github.com/naturalis/timegraft/issues/55)) gives one row per unit, with the evidence and reason for its screening decision. The first ten columns are those of format 1, in the same order, except that `best_congener_scope` and `best_other_scope` follow the hit they describe.

| Column | Content |
| --- | --- |
| `decision` | `keep`, `other_genus`, `isolated`, `numt_like` (only with `translation.action: set_aside`), `kept_whole_genus`, or `not_screened` |
| `best_congener`, `best_congener_identity`, `best_congener_scope` | The nearest unit of the same genus, its identity, and whether it is a unit of the `run` or a sequence of the `external` reference (identifier `external:<id>`) |
| `best_other`, `best_other_genus`, `best_other_identity`, `best_other_scope` | The same for the nearest unit of another genus |
| `reference_scope` | What was searched: `run`, or `run+external:<rank>` with a wider reference |
| `threshold_class`, `margin`, `min_identity` | The thresholds that applied to this unit, and the class they were set for (`default` when none was) |
| `reason` | The comparison behind the decision, in words, e.g. `closer to another genus (Gyraulus at 0.9900) than to any congener (0.9000) by 0.0900 >= margin 0.02` |
| `translation`, `translation_ref`, `translation_reason` | The codon comparison: `ok`, `numt_like`, `frameshift`, `not_assessed` or `not_coding`; the unit it was compared with; and the counts behind it in words |
| `codons_compared`, `codons_changed`, `aa_changes`, `nonsynonymous_share` | Codons compared and changed, how many changed the amino acid, and that as a share of the changed codons |
| `frameshift_stretches` | Stretches of the alignment that are out of frame |

`units/screening_calibration.tsv` (new) summarises per class: units, genera, units in screened genera, the 1%, 5% and 50% quantiles of congener identity among kept units, units nearer to another genus by any amount and as a share, units set aside and as a share, the 95% quantile of `nonsynonymous_share`, `numt_like` units, and the suggested `min_identity` ([configuration](configuration.md#thresholds-per-class)).

`provenance.tsv` gains `rate_outliers` (units whose root-to-tip distance in the rooted genus tree lies more than `screening.rate_outlier_z` robust standard deviations above the median, separated by `;`), `rate_outlier_z` (the largest score in the genus) and `rate_outlier_action` (`flag`; `set_aside`, when the subtree was built without them and `n_units` and the ages are those of the rebuilt subtree; or `kept: fewer than two units would be left`), after `root_to_tip`. All three are empty for genera with fewer than four units, and the action is empty where no unit stands out. Units set aside this way are listed in `subtrees/set_aside_<shard>.tsv` and placed by `place_units` with reason `screen_rate_outlier`.

## Tree sets: draws and seeds

With `replicates.n` > 0 ([#142](https://github.com/naturalis/timegraft/issues/142)), every replicate records how it was drawn, so that a replicate can be rebuilt and each of its values traced to its source.

**Seeds.** The run seed is `replicates.seed`. The seed of replicate `r` is `derive_seed(run seed, r)`, and that of a scope within it (`backbone`, or `genus:<name>`) is `derive_seed(run seed, r, scope)`; `derive_seed` takes the first 63 bits of the SHA-256 of its arguments joined as text (`timegraft.replicates`). A seed therefore depends on the run seed, the replicate and the scope only: one genus can be redrawn without changing any other, and the order in which shards and genera are processed does not matter. The seed of every replicate is in `replicates/seeds.tsv`; the seed of each scope is in every draw it made, and in the `seed` column of `replicates/genus/shard_<i>.tsv.gz`.

**Draws.** Each quantity drawn has a random number generator of its own, seeded with `derive_seed(scope seed, source, quantity)`, so that no draw depends on which other draws were made before it: switching a source on or off, or a polytomy resolution adding nodes, changes no other value's random numbers ([#143](https://github.com/naturalis/timegraft/issues/143)). Every value drawn is written to `replicates/draws/backbone.tsv` or `replicates/draws/shard_<i>.tsv`:

| Column | Meaning |
| --- | --- |
| `replicate` | Replicate number, from 1 |
| `scope` | `backbone`, or `genus:<name>` |
| `source` | The source of uncertainty (a key of `replicates.sources`) |
| `quantity` | What was drawn (for example a node age, a crown age, a root) |
| `central` | The value the point tree uses |
| `value` | The value drawn for this replicate |
| `seed` | The seed of the scope the draw was made in |

A source that is off draws nothing and writes no row; with no source on, the draw tables are empty and every replicate equals the point tree.

**Backbone sources** ([#143](https://github.com/naturalis/timegraft/issues/143)). They redraw the backbone from the point build's `backbone/node_ages.tsv`, without asking TimeTree again; nodes are named as there (`n<i>`, in preorder of `backbone/backbone.tre`). The first two need a built backbone (`backbone_build.enabled`), `backbone_timetree` also `ages.method: fit`; `backbone_polytomies` works on a given backbone too.

| `source` | `quantity` | `central` | `value` |
| --- | --- | --- | --- |
| `backbone_timetree` | `<node>:time`, for a calibration whose raw and adjusted TimeTree times differ | The time the point tree calibrates with: `raw` or `adjusted` | The time drawn: `adjusted` with probability d² / (d² + (ln `factor`)²), for d the log of the ratio of the two times and `factor` that of `ages.timetree_time` (1.5). One half at the factor where the point tree switches; below it the raw time is the likelier draw, above it the adjusted one |
| `backbone_timetree` | `<node>:calibration`, for every calibration but a configured root age | `calibration_age` | The age drawn: the chosen time times exp(N(0, s)), with s the fit's `calibration_sigma` widened by `replicates.interval_sigma_factor` (1.75) where it comes from TimeTree's interval, with the fit's factor 2 for ages from enclosing taxa replaced by `higher_taxa_sigma_factor` (1), and all times `sigma_scale` (1) (#145). All ages are then refitted with the point build's `ages.fit` settings, and the undated nodes interpolated again |
| `backbone_interpolation` | `<node>:age`, for every node the point tree interpolated, and every node a polytomy resolution adds (`<polytomy>.<i>`) | Its pure-birth position between the ages it gets in this replicate (so it moves with the ancestors drawn before it) | That times exp(N(0, `replicates.interpolation_sigma`)), conditioned on lying between its parent and its oldest dated descendant, and cut as far on the other side of its pure-birth position as the nearer of those, in log terms, so that the position stays the median (#145; cut at one side only, the draws ran 16% young); sampled exactly, by inversion in log space, however narrow the range. Nodes below are placed relative to it, from the root down |
| `backbone_polytomies` | `<node>:resolution`, for every node with more than two children | The number of children | The resolution, as nested positions of the children in `backbone.tre`, e.g. `((2,0),(1,3))`. Equal-rates Markov: a set of children splits in two at a size drawn uniformly, recursively. The new nodes are dated as the build dates any node TimeTree does not date: by pure birth, between the polytomy and the oldest child they join, with the genera of the children they join as their richness. Every node of the point tree keeps its age |

With `backbone_interpolation` on and `interpolation_sigma` close to 0, the replicate backbone equals the point backbone (to 10⁻⁸ relative on the reference run), which checks that the interpolation is redone as the build does it. On the reference run (784 internal nodes) one replicate with all three sources draws 1,567 values: 387 calibration ages, 235 choices of time (the calibrations whose two times differ at all), 147 polytomy resolutions (up to 30 children) and 798 interpolated ages (397 of nodes the point tree interpolated, 401 of nodes the resolutions add), in about 0.1 seconds.

How wide the backbone of a tree set is with each source alone, on the reference run, at the defaults calibrated in [#145](https://github.com/naturalis/timegraft/issues/145) (100 replicates, seed 1; the width of an age is the factor between its 97.5% and 2.5% quantiles):

| Sources on | Node age width, median (90%) | Stem age width, median (90%) | Stems wider than a factor 2 |
| --- | --- | --- | --- |
| `backbone_timetree` | 2.34 (6.49) | 2.76 (9.15) | 810 of 1,186 |
| `backbone_interpolation` | 1.01 (3.85) | 1.48 (4.39) | 504 |
| `backbone_polytomies` | | 1.00 (8.58) | 499 |
| all three | | 8.20 (40.4) | 1,108 |

With TimeTree and interpolation on, the sd of the log stem age is 0.38 for the median genus (0.27 and 0.11 with each alone), and the median genus's stem is drawn 1% younger than in the point tree (40 replicates). These spreads are calibrated on 40 random halves of the reference run's calibrations: predicting each hidden TimeTree age from the drawn trees plus that estimate's own noise, 94.2% of them fall in the central 95% of the prediction and 54.8% in the central 50%. This is the coverage of TimeTree's noisy estimates, not of the trees' age intervals alone, which are narrower ([calibration](../../data/iberia/consistency/README.md#calibrated-spreads-for-tree-sets-145)). The polytomy resolutions are not, and give the heaviest tails; the share of the spread in PD per source is [#146](https://github.com/naturalis/timegraft/issues/146).

**Genus sources** ([#144](https://github.com/naturalis/timegraft/issues/144)). Each genus crown is first recomputed as the point build computes it (`dating.crown_age`, from the genus's row of `subtrees/shard_<i>.tsv` and its full-precision line in `subtrees/roots_<i>.tsv`) under this replicate's stem, rate and root; with the point stem, rate and root that is the point crown. (From the shard's rounded values alone it is within 6 × 10⁻⁵ relative on the reference run, which predates the roots file.) So crowns follow the stems a backbone source draws even with no genus source on: their upper bound is `crown_age.cap_fraction` of the replicate's stem. The subtree is then scaled to the crown as a whole, as mean path length and LSD2 place nodes at fixed fractions of the crown age (with `dating.method: chronos` this is an approximation).

| `source` | `scope` | `quantity` | `central` | `value` |
| --- | --- | --- | --- | --- |
| `genus_rate` | `replicate` | `rate_factor` | 1 | A factor on the substitution rate of every genus, log-uniform between 1 / `replicates.rate_range` and `rate_range` (1.9: 0.0061 to 0.0219 substitutions per site per lineage per Myr around the default 0.0115, spanning published arthropod COI rates; #145). Drawn once per replicate and recorded in `draws/backbone.tsv`; every shard derives the same value from the replicate's seed. A faster rate gives a younger barcode age, so a younger lower bound and midpoint |
| `genus_roots` | `genus:<name>` | `root` | 0, the chosen root | The root used: 0, or the line of the alternative in `subtrees/roots_<i>.tsv` (`root`). Every root equally likely. The crown is recomputed from that root's mean root-to-tip distance |
| `genus_topologies` | `genus:<name>` | `tree` | 0 (no draw is the point tree) | The bootstrap tree used: its line in `subtrees/topologies_<i>.tsv` (`tree`, 1 to `ml.bootstrap_trees`), every one equally likely ([#149](https://github.com/naturalis/timegraft/issues/149)). Only for genera built with `tree: ml`. The tree is the one the rooting rule gives that bootstrap tree, so `genus_roots` is not drawn for the genus in this replicate. The crown is recomputed from its mean root-to-tip distance |
| `genus_crowns` | `genus:<name>` | `crown_age` | The crown under this replicate's stem, rate and root | Where the point age is a midpoint (`midpoint`, `midpoint_barcode_max`, `midpoint_timetree_demoted`): drawn between the barcode age and the bound the midpoint is taken against, from an exponential offset at the barcode age whose median, cut at the bound, is the log midpoint (`replicates.crown_distribution: exponential`, the default since #145) or log-uniformly (`log_uniform`); then clipped at the barcode cap of #79 exactly as the point age is, so the median draw is the central value. Where it is TimeTree's crown (`timetree`): log-normal around it with sd `replicates.timetree_crown_sigma` (0.4), cut at `cap_fraction` of the stem and as far below in log terms, so that TimeTree's age stays the median. Table ages and ages at a bound alone are not drawn |

**`subtrees/roots_<shard>.tsv`** (new, written by the genus step): for every genus subtree, line `root` 0 is the chosen root, whose tree is the subtree in the shard (`newick` empty), with what the crown is computed from at full precision, as the shard rounds it (a rate to 5 decimals); then the other plausible roots (#34) with all its units, as `_root_spread` dates them for `crown_age_min`, `crown_age_max` and `pd_rel_range`. Columns: `genus`, `root` (0, 1, 2, ...), `label` (`chosen`; `violation` or `mad`, or `midpoint` without an outgroup), `distance` (mean root-to-tip distance of the rooted tree before dating), `crown_age` (its crown age under the point stem and rate), `newick` (dated at that age), and the genus's `rate` and `timetree_crown`, unrounded. On the reference run 118 genera have 2 to 9 roots.

**`subtrees/topologies_<shard>.tsv`** (new, [#149](https://github.com/naturalis/timegraft/issues/149); empty unless the marker's `tree` is `ml`): for every genus with an ML tree, the first `ml.bootstrap_trees` of IQ-TREE's ultrafast bootstrap trees (`--wbtl`, with branch lengths), each rooted by the same rule as the ML tree (`rooting.rule` and `rooting.fallback`; units set aside by the rebuilds of the genus are not in them) and dated at its own crown under the point stem and rate. Columns: `genus`, `tree` (1, 2, ...), `distance` (mean root-to-tip distance of the rooted tree before dating), `crown_age`, `newick`. A tree whose crown comes out at or below zero is left out.

On the reference run (1,039 genera with a subtree), `genus_crowns` alone draws 1,036 crowns (748 midpoints, 262 TimeTree crowns, 16 demoted and 10 clipped midpoints; the 3 table ages are not drawn). For every genus drawn, the point crown is the median of 4,000 draws up to sampling error ([check](../../data/iberia/consistency/README.md#tree-sets-the-point-crown-as-the-centre-of-the-genus-draws-144)); the 95% range of a crown spans a factor 7.0 for the median genus (15.7 at the 90th percentile).

Which shape fits is checked on the 262 genera whose point crown is TimeTree's: where does TimeTree's age fall in the range between the barcode age and 0.9 of the stem, as a cumulative probability under each distribution? If a distribution is right, those probabilities are uniform. Under `log_uniform` the five fifths hold 38, 47, 71, 72 and 34 genera (Kolmogorov-Smirnov distance 0.086, just beyond the 0.084 of a 5% test), so TimeTree's ages bunch in the middle of the log range and the tails are too wide; under `exponential` they hold 47, 43, 57, 67 and 48 (0.070). Both 95% ranges hold about 92% of TimeTree's ages (93.1% and 91.6%). These genera are selected (TimeTree ages above the stem cap or implausibly young are not used), so this does not settle the choice; [#145](https://github.com/naturalis/timegraft/issues/145) does.

**Placements per replicate** ([#146](https://github.com/naturalis/timegraft/issues/146)). Units placed after grafting on the point tree (`units_placed.tsv`) and placed ASVs (`placement/placements.tsv`) are placed again on each assembled replicate, in the order the point run placed them: first the units placed by similarity, then the units for their genus's stem, and only then the ASVs, which may be anchored to any of those units. A `placed` unit or ASV joins the path from its nearest unit (or the common ancestor of its nearest units) at (1 − identity) / (2 × rate × the replicate's rate factor), or at `terminal_fraction` of the anchor's edge for markers without a rate; a `matched_ambiguous` ASV joins the common ancestor of its matches; a `genus_stem` unit joins its genus's stem (the units of its genus in `units/screened_representatives.tsv`, as the point run), halfway between crown and stem, or, with the source `placement_stems`, at a fraction drawn uniformly (`scope` `placement`, `quantity` `<unit>:stem`, `central` 0.5; in `replicates/draws/placement.tsv`). A placement whose anchor is not in the replicate tree is skipped and counted in the log. With no source on this reproduces the point tree's placements exactly.

**Stem floor** (`replicates.stem_floor`, on by default; #146). Per genus with a subtree, the youngest stem that leaves room for its crown's lower bound (`provenance.tsv`, `crown_lower`) is that bound over `crown_age.cap_fraction`. In the backbone draws no node is younger than the floor of any genus tip below it: a refitted node below it is raised (and its ancestors above it), and an interpolated node, those a polytomy resolution adds included, is placed between its parent and the floor instead of its oldest dated descendant. On the reference run it ends the squeezing of 77 genera per replicate (with all backbone sources on) and changes the width of PD intervals by under half a percentage point ([results](../science/results/2026-12-tree-set-diversity.md)).

**Crowns under replicate stems.** A replicate backbone can give a genus a younger stem than the point tree, so its point crown (or, from #144, a drawn one) may no longer fit beneath it. When a replicate is assembled, each genus subtree whose crown exceeds `crown_age.cap_fraction` (0.9) of the replicate's stem is scaled down as a whole to that fraction, the rule crown ages obey in the point tree; a genus whose point crown already lay above it (a point age from a table) keeps its point ratio as its limit, so a replicate with no source on is the point tree. Each genus scaled is logged in `logs/assemble_replicate_<r>.log`. On the reference run (1,039 genera with a subtree, 50 replicates) this scales a median of 42 genera per replicate with `backbone_timetree` alone, 68 with `backbone_interpolation`, 244 with `backbone_polytomies` and 377 with all three: without it nearly every replicate would fail to graft. Since #144 the genus parts recompute each crown under the replicate's own stem, so these crowns now fit by construction and the scaling at assembly only remains as a safety net (table ages). That the polytomy resolutions push so many stems below the point crowns still says their pure-birth dating ignores what the barcodes say about the genera below: in a replicate such a genus gets a crown squeezed between its barcode age and 0.9 of a young stem. Whether the backbone draws should take each crown's barcode lower bound as a floor is for [#145](https://github.com/naturalis/timegraft/issues/145), with the spreads.

## `backbone/metadata.json`

New. What the backbone was built from: the format version of each output and of the cache, the timegraft version, the source, OTT and synthesis releases, the matching context, whether synthesis support was read, the age method with the conflict metrics of the final and the precedence ages, the anchoring, concordance and re-anchoring settings with the number of genera per status and the number of genera per `concordance_flag` and per `placement_action`, the COL release (key, alias, version) with counts of genera by confidence and crosswalk path and of genera joined with COL's NCBI id, and a summary of the TimeTree evidence (queries per evidence level, TimeTree database versions, and how many cache entries are at version 1, were upgraded, or now get a different answer from TimeTree).

## Migration note for downstream consumers

- **Read columns by name.** Every table keeps its earlier columns in their earlier order, and new columns follow them. Code that reads by name, as everything in timegraft does, needs no change. Code that reads by position keeps working for the old columns; code that checks the number of columns does not.
- **Reserved columns are empty** until the issue that fills them lands on the `consistency-layer` branch. Do not treat an empty value as zero.
- **The cache can be shared** between old and new versions. The first run of a new version on an old cache asks TimeTree again for every query it uses (for the Iberian run, a few minutes at four requests at a time) and writes version 2 entries; set `upgrade_cache: false` to avoid this, for example offline.
- **Synthesis support needs one more download**, `annotations.json` of the synthesis release (61 MB for opentree16.1), placed next to `labelled_supertree.tre`. Set `synthesis_support: false` to do without; the `synth_*` support columns are then empty.
- **COL needs ChecklistBank** on the first run with a release (for 1,200 genera, about six requests each), and changes which NCBI id some genera are sent to TimeTree with, so some backbone ages change ([#48](https://github.com/naturalis/timegraft/issues/48)). `col.join: ott` keeps the identifiers as before while still recording COL's; `col.enabled: false` skips COL altogether.
- **`genera.tsv` format 3** (#48) replaces the three reserved `col_*` columns of format 2 with the filled ones above, adds `ott_resolution` and the `join_*` columns, and keeps the earlier columns and their order.
- **`genera.tsv` format 4** (#49) fills `lineage_distance`, `merged_id_distance`, `neighbour_concordance` and `concordance_flag`; `backbone/concordance.tsv` is new. The build now also reads `units/screened.tsv`, so it runs after screening.
- **`genera.tsv` format 5 and `concordance.tsv` format 2** (#50) add the re-anchoring columns above. With the default `reanchor.mode: apply` the backbone changes wherever a genus is flagged: the genus has a new place and `status` (`reanchored:<node>`), and the ages around its old and new place change. `mode: report` keeps the earlier backbone.
- **`genera.tsv` format 6** (#51) adds the `anchor_*` columns above, and a new status, `attached_at_majority`. With the default `anchoring.rule: majority` and `prefer_sampled: true`, genera that are not a node of the synthesis can have a different anchor, and the backbone and its ages change around them.
- **`node_ages.tsv` format 3** (#52) fills the calibration columns and adds `calibration_sigma`, `calibration_z`, `calibration_outlier`, `precedence_age` and `precedence_source`. With the default `ages.method: fit`, `source` takes new values (`timetree_fit`, `timetree_higher_taxa_fit`, with `_outlier`), `dropped_inconsistent` and `interpolated_after_drop` no longer occur, and backbone ages change wherever TimeTree ages conflicted. Code that selected TimeTree-dated nodes by `source in ("timetree", "timetree_higher_taxa")` should accept the `_fit` forms too.
- **`node_ages.tsv` format 4** (#53) fills `conflict_class` and `requery_age` and adds the other `requery_*` and `conflict_*` columns. With the default `requery.mode: classify` no age changes; the first run on a cache asks TimeTree again for the re-queried nodes.
- **`node_ages.tsv` format 5** (#84) adds `age_source`, `interpolated_from` and `query_genera`. No age changes: every other column and every other output is byte-identical. `data/iberia/consistency/benchmark/compare_backbones.py` reads these columns to trace why a stem age differs between two runs; it refuses format 4 files.
- **`node_ages.tsv` format 6** (#86) drops `requery_sigma` and `requery_applied`, which only the removed `requery.mode: apply` used, and `metadata.json` drops `ages.final_against_requery`. A configuration with `mode: apply` is refused with a message. No age changes: with the default `classify`, every other column and output is as before.
- **`node_ages.tsv` format 7** (#108) adds `timetree_adjusted_age` and `calibration_age`. With the default `ages.timetree_time.use: replace`, calibrations whose raw and adjusted TimeTree times differ by more than a factor 1.5 use the adjusted time, and backbone ages change around them (17 calibrations on the Iberian run). `use: raw` gives the ages before #108. Code that reads `timetree_age` as the calibration should read `calibration_age`.
- **`node_ages.tsv` format 8** (#108) adds `timetree_node_check`, `timetree_ncbi_ancestor`, `timetree_genera_outside`, `timetree_genera_missing` and `timetree_probes`, and a new source, `interpolated_timetree_other_node`. With the default `ages.node_check.mode: report`, the outcome is recorded and no age changes: the ages are those of format 7, as with `mode: off`. With `mode: reject`, answers that date a wider or narrower node than intended no longer calibrate the backbone, and ages change around them (118 answers on the Iberian run). The first run on a cache asks ChecklistBank for NCBI lineages and TimeTree for probe queries.
- **`node_ages.tsv` format 9** (#118) adds `reference_match`, `reference_time`, `reference_adjusted_time` and `reference_genera`, and the sources `timetree_tree` and `interpolated_reference_*`. With the default `backbone_build.reference.mode: off` the new columns are empty and no age changes.
- **`node_ages.tsv` format 10** (#123) adds `timetree_check_use`, `calibration_from` and `timetree_clade_check`, new modes of `ages.node_check` (`bound`, `downweight`, `attach`, `attach_bound`), and `ages.node_check.basis`, `tolerance` and `sigma_factor`. With the defaults (`mode: report`, `basis: run`) no age changes: every other column and every other output is byte-identical. `timetree_check_use` is now filled in with `mode: reject` too (`rejected`). New sources occur only with the new modes: `timetree_bound_fit` and `timetree_attached_fit` (with `_outlier` appended for outliers); code that selects TimeTree-dated nodes by source should accept them. `basis: clade` reads the OTT taxonomy once more, which adds about 14 seconds to the backbone build (35 against 21 on the Iberian run, two cores).
- **`crown_ages.tsv` format 3** (#54) adds the basis columns and rows with an empty `crown_age` for genera sampled with one species; code that reads `crown_age` as a number must skip those (the genus step does). With the defaults, TimeTree crowns are those of the sampled species, and an implausible one is demoted to an upper bound, so crown ages change. `crown_query.basis: global` and `crown_age.plausibility.enabled: false` give the earlier behaviour. `provenance.tsv` gains `crown_basis`, `crown_plausibility`, `timetree_ratio`, `ratio_allowed` and `crown_decision`, after `timetree_crown`.
- **The build reads the filtered records** (`units/filtered.tsv`) for the reference lineage, besides the representatives, so it runs again when the records change.
- **`provenance.tsv`** (#148) gains, for `tree: auto`, `route` (`ml`, `k2p` or `kmer`), `route_reason`, `align` (`codon`, `mafft`, or `mafft (no open frame)` where the codon alignment gave way), and the measures the route was decided on: `aln_gap_cells` (share of gap cells of the trimmed alignment), `aln_frame_breaking` (share of ingroup units with an internal gap that is not whole codons), `max_ingroup_p` (largest p-distance between two ingroup units over at least 100 shared sites) and `divergence_flag` (`yes` above `route.max_divergence`). Empty for `bionj` and `ml`. With `ml.lengths: k2p`, `tree_method` reads `ml topology, k2p lengths`.
- **`provenance.tsv`** (#149) gains `tree_method` (`bionj`, `ml`, or `bionj: fewer than 4 sequences` where `tree: ml` has too few sequences for a search), `tree_model` (the distance for BioNJ, the model IQ-TREE used for ML) and `tree_seconds` (wall time of the tree alone, without alignment; for a genus rebuilt without some units, both builds). Since [#150](https://github.com/naturalis/timegraft/issues/150) `align_seconds` follows it: the wall time of the alignment alone (MAFFT, codon alignment, trimming), with the same rule for rebuilt genera, so the cost of a genus splits into its two parts. With the default `tree: bionj` nothing else changes.
- **`provenance.tsv`** (#75) gains `misplaced_set_aside` and `misplaced_action`, empty unless `rooting.misplaced_action: set_aside` (the default `keep` changes nothing).
- **`screening.rate_outlier_action: set_aside` is the default** (#73): units with a long branch in their genus leave the subtree and are placed like units set aside by screening, so `rate_outlier_action` in `provenance.tsv` reads `set_aside` where it read `flag`, and `units_placed.tsv` lists them with reason `screen_rate_outlier`. `rate_outlier_action: flag` keeps the earlier result.
- **`units/screened.tsv` format 2** (#55) adds the scope, threshold, reason and codon columns above; `units/screening_calibration.tsv` is new, and `screen_units` also reads the filtered records. Units whose first ten hits are all of their own genus, or all of other genera, are now searched again with up to `deep_maxaccepts` hits, so their other side is no longer crowded out: on the Iberian run this keeps 163 units that were `other_genus` only for lack of a congener hit, changes 12 other decisions, and nearly triples the search time. Otherwise the defaults act as before: the codon comparison and the relative-rate check only report. `provenance.tsv` gains `rate_outliers`, `rate_outlier_z` and `rate_outlier_action` after `root_to_tip`, and the genus step writes `subtrees/set_aside_<shard>.tsv` (empty unless `rate_outlier_action: set_aside`), which `place_units` reads.
- **Screening from #85.** `screening.deep_congener_cap` (20) limits the second search of units whose first ten hits are congeners only to 20 per genus; units whose hits hold no congener are all searched again, as before. The format of `units/screened.tsv` does not change. On the Iberian run this takes the screening step from 298 to 204 s; 5 of 24,882 decisions change, all within the margin of each other (4 `other_genus` to `keep`, 1 the reverse), and 1,152 units no longer have a nearest other genus. The neighbour concordance of the placement check (#47) changes in 5 genera, by at most 0.1, no flag changes, and the backbone and the injection metrics 1a to 1m of the gate are identical. `deep_congener_cap: null` restores the screening of #55.
- **`genera.tsv` format 7 and `concordance.tsv` format 3** (#69) add the identifier columns of re-anchored genera above. Only the ages that depended on the ids of a moved genus change: the nodes above it, and its TimeTree crown. `reanchor.check_ids: false` keeps the earlier backbone.
- **`concordance.tsv` format 4** (#71) adds `flag_rule`. With `concordance.lineage_alone_level: class` (the default), genera whose lineage check alone fails at class level or above are now flagged, and so re-anchored, where they were listed for review; in the Iberian run that changes nothing, as *Onchidella* was already flagged by two checks. `lineage_alone_level: off` keeps the earlier result.
- **`genera.tsv` format 8 and `concordance.tsv` format 5** (#70) add `reanchor_species_inside`, and `concordance.tsv` also `reanchor_how`; `reanchor_how` gains a third part. With `reanchor.within_target: majority` (the default) a moved genus is attached within its target taxon where the synthesis places its species there. On the Iberian run nothing changes: *Onchidella*, the only moved genus, has none of its species inside Onchidiidae, and stays at the family node.
- **Species found by name** (#101). With `reanchor.species_by_name: true` (the default), a moved genus whose matched taxon has none of its species inside the target is attached within the target on the species named after it there, and dated with their NCBI ids; `reanchor_how` then ends in `;by_name`. No column or format changes. On the Iberian run nothing changes (*Onchidella* has no species outside its merged taxon), and the build takes the same time and memory. On the gate's `inject_name` variant, 1m rises from 86 to 116 of 120 (`data/iberia/consistency/benchmark/results_101/`). `species_by_name: false` keeps the result of #70.
- **Barcode cap** (#79). With `crown_age.plausibility.barcode_cap: true` (the default), where the stem is a crown's upper bound, the barcode age times the allowance of #54 bounds it too (`crown_upper_source` `barcodes`), and a midpoint above that bound is moved down to it (`crown_source` `midpoint_barcode_max`), unless the units lump species. `provenance.tsv` gains `n_species` after `n_units`, and the genus shards (`genera/shard_*.tsv`) a `species` column. On the Iberian run nine crowns change, *Marthasterias* from 20.6 to 13.6 Ma; 228 more change only their upper bound, which narrows `faith_pd_crown_max` (`data/iberia/consistency/benchmark/results_79/`). `barcode_cap: false` keeps the earlier result.
- **A finite saturation factor** (#136). `crown_age.plausibility.saturation_cap` (0.9, new) keeps the saturation factor at its value at 0.9 of the plateau (2.56) from there on, where it was infinite from the plateau on, so the "too old" test and the barcode cap also apply to genera at or beyond the plateau. No column changes; `ratio_allowed` is at most 25.6 with the defaults, and `crown_decision` ends in `saturation factor at its cap` where the capped factor was used. Between 0.135 and 0.15 the factor is slightly smaller than before (2.56 against up to 2.68 at 0.137). On the reference run no crown age or source changes; the upper bound of 11 genera falls to the barcode cap (`crown_upper_source` `barcodes`), which narrows `faith_pd_crown_max` (`data/iberia/consistency/saturation/`). There is no setting that restores the infinite factor; `saturation_cap: 0.99` (factor 4.65) changes no upper bound on the reference run.
