# Consistency layer: evidence on the Iberian run

## The pipeline now

The reference run of the current pipeline is `../iberia-reference.tar.gz` ([#77](https://github.com/naturalis/timegraft/issues/77); how it was made: `../README.md`, "The reference run"). It is the full default run of the latest release gate (`benchmark/results_108/gate/`, where all 41 must metrics pass). Its headline numbers, from `benchmark/results_108/gate/end_to_end.tsv`, against the pipeline before the consistency layer (legacy):

| | Legacy | Now |
|---|---|---|
| Genera in the backbone (nodes) | 1,183 (779) | 1,186 (784) |
| Genus subtrees; single-unit genera | 1,036; 147 | 1,039; 147 |
| Units set aside by screening | 1,294 | 1,136 |
| Units in genus subtrees | 23,259 | 23,003 |
| Genera with units on the wrong side of the root | 366 | 346 |
| Units of a genus among its outgroup | 276 | 253 |
| Crown ages from TimeTree; demoted to a bound | 261; none | 262; 16 |
| Median crown age (Ma) | 24.76 | 24.96 |
| Units placed next to their nearest unit; on the stem of their genus; not placed | 1,029; 474; 6 | 1,253; 521; 9 |
| Tips of the final tree | 24,909 | 24,924 |
| Total branch length of the final tree (Ma) | 638,002 | 643,604 |
| TimeTree calibrations off from the final age by more than 1.5 | 26 of 381 | 4 of 387 |

The comparison of the two, metric by metric, is `benchmark/results_108/gate/metrics.tsv`; `benchmark/REPORT.md` is the report of the first gate (#56), whose numbers later gate runs have replaced.

## The sections below

Each section below is **the record of its own stage**: it was measured on the pipeline as it was at its issue, and later issues changed some of its numbers. They are kept as the evidence for each decision, not as a description of the pipeline now. The later issues that change what a section measured:

| Section | Changed since by |
|---|---|
| `backbone/` (#47), `backbone-col/` (#48) | every later backbone change: #50 to #54, re-anchoring (#69, #70, #101), TimeTree's adjusted times (#108) |
| `concordance/` (#49) | the screening (#55, #85) and the lineage check flagging on its own (#71) |
| `reanchor/` (#50), `anchoring/` (#51) | re-anchoring within the target family (#70), with the genus's own species (#69) found by name (#101) |
| `agefit/` (#52), `requery/` (#53) | the re-anchoring changes; re-query only as a diagnostic (#86); TimeTree's adjusted times, and the node check recorded but not applied (#108) |
| `crowns/` (#54) | the species sent to TimeTree (#69, #101), the barcode cap on midpoint crowns (#79) and the finite saturation factor (#136) |
| `screening/` (#55) | the cheaper second search (#85); rate outliers set aside in the genus stage (#73) |
| `benchmark/` (#56) | each later gate run (`results_73/` to `results_108/`), the latest being `results_108/gate/` |
| `rooting/` (#75), `options/` (#73) | the defaults chosen in #73, and #79, #101 and #108 |

The last section, on which part gives the robustness (#80), was measured on the gate run of #108 and is current.

Material for the consistency layer ([#46](https://github.com/naturalis/timegraft/issues/46)) on the Iberian run. Each issue of the epic adds what it needs here, so that the benchmark of [#56](https://github.com/naturalis/timegraft/issues/56) can compare every step with the same starting point.

## `backbone/` (#47)

The backbone of `iberia-run-tolerant.tar.gz` rebuilt with the evidence columns of [#47](https://github.com/naturalis/timegraft/issues/47) (described in `docs/technical/provenance.md`): `genera.tsv`, `node_ages.tsv`, `crown_ages.tsv`, `metadata.json` and `backbone.tre`.

How it was made, on 12 November 2026: `workflow/scripts/build_backbone.py` was run on `units/representatives.tsv` of the archive, the records of `records.tsv.gz` without those in its `units/rejected.tsv` (the workflow's `units/filtered.tsv`), OTT 3.7.3, synthesis 16.1 with its `annotations.json`, and `timetree_cache.json` as it was, with `upgrade_cache: true`. The run upgraded all 2,507 cache entries to version 2; TimeTree (database version 20260820) gave the same age and found the same taxa for every one of them. The upgraded cache is now `../timetree_cache.json`.

Checks that nothing changed:

- The same script at `main` (commit `f4f3d7f`), on the same inputs, reproduces the backbone files of the archive byte for byte.
- Against that, `backbone.tre` is identical, and the earlier columns of `node_ages.tsv` (779 nodes), `genera.tsv` (1,218 genera) and `crown_ages.tsv` (312 genera) are identical in content and order; only columns were added.

The new columns reproduce the counts of the holistic analysis: of the 314 TimeTree node ages used, 73 rest on one estimate, 89 on two or three and 152 on four or more; 218 of 779 backbone nodes have no source tree in the synthesis; 38 genera carry more than one NCBI id in OTT; 20 genera attached at the MRCA of their species sit on a clade of more than 50 genera. For *Onchidella*, `genera.tsv` shows OTT's lineage (Laganidae, Echinoidea) against that of all 82 of its records (Onchidiidae, Gastropoda, Mollusca), and `node_ages.tsv` shows that the two dropped ages above it were TimeTree's age of NCBI 33213, Bilateria.

## `backbone-col/` (#48)

The same backbone with the Catalogue of Life as identifier hub ([#48](https://github.com/naturalis/timegraft/issues/48)), at the default settings: release 316691 (COL26.10 XR), `col.join: col`, no species. Made on 12 November 2026 like `backbone/`, with `timetree_cache.json`, which now also holds the ChecklistBank answers: rebuilding from it needs no network access and gives the same files.

What COL resolved, for the 1,218 genera:

- 1,123 genera at `high` confidence, 87 `medium`, 8 `low` (taxa that come from XR only, such as woodlice and bathynellaceans); none left unresolved. All matched with the lineage of their records as context.
- ChecklistBank calls 57 of these names ambiguous, 47 of them only because synonyms of the name exist. For the other 10, several accepted genera of the name exist and the record lineage chose between them (*Mitra*: Mitridae against a ciliate; *Lysidice*: Eunicidae against Eulepethidae and a legume).
- The NCBI id derived from COL is the one OTT uses for 1,126 genera; for 21 it is another of the ids OTT merged into the genus; for one (*Cuvierina*) OTT holds a different id; for 70 one side has none.

What that changed:

- **Three genera added to the backbone.** OTT has two genera of these names in Metazoa, so they were left `ambiguous` before. COL's OTT id chose between them: *Cepola* (Cepolidae), *Micropterus* (Centrarchidae) and *Sergia* (Sergestidae). With `col.join: ott`, 36 of the 779 earlier nodes change as a result, in the genera they hold or in age.
- **48 genera sent to TimeTree with COL's NCBI id.** For 21 it was another of OTT's merged ids. These include *Onchidella*: 36932, the gastropod, instead of 262330, the sand dollar *Peronella*. For 27, OTT had no NCBI id. This changes 30 node ages, and no crown ages. The largest changes are among bryozoans, which gained NCBI ids: *Caberea* + *Notoplites* is now dated by TimeTree at 108.8 Ma instead of interpolated at 214.2 Ma, and the nodes above it move by up to 90 Ma. The others are a few crustacean nodes: one moves from 482 to 601 Ma and another from 465 to 535 Ma. The node joining *Onchidella* to the echinoderms is no longer dated through higher taxa at 515 Ma and is left to interpolation (495 Ma): with the right id, TimeTree is now asked about a gastropod, while the genus still sits among the sea urchins in OTT (#49, #50).

Whether these moves are improvements is for the benchmark of #56 to judge; `col.join: ott` gives the identifiers as before.

## `concordance/` (#49)

Placement concordance ([#49](https://github.com/naturalis/timegraft/issues/49)) on the backbone of `backbone-col/`, at the default settings (`flag_level: class`, `max_share: 0`, `min_hits: 5`, `min_flags: 2`): `concordance.tsv`, and `genera.tsv` and `metadata.json` with the concordance columns filled. The backbone itself is unchanged: `backbone.tre`, `node_ages.tsv`, `crown_ages.tsv` and every other column of `genera.tsv` are identical to those in `backbone-col/`. The barcode hits are those of `units/screened.tsv` in `iberia-run-tolerant.tar.gz`; the NCBI lineages of merged ids were read from ChecklistBank and are now in `timetree_cache.json`.

**Result.** One genus flagged, *Onchidella*, which fails all three checks. Two genera for review: *Arbacia* and *Magelona*. 34 genera cannot be checked, mostly because they are not in OTT. The other 1,181 pass.

**Each check on its own**, and why the genera it fails on are not misplacements, apart from *Onchidella*:

| Check | Evaluable | Fails at default | Distribution and false positives |
| --- | --- | --- | --- |
| Reference lineage (COL, else records) | 1,184 | *Onchidella* (Onchidiidae against Laganidae: they meet only at Bilateria) | 1,115 agree, 59 part at family level, 2 at superfamily level and 7 at order level. All 68 are classification differences: COL splits Gobionidae and Tincidae from Cyprinidae, places Andvakiidae differently, and uses other sponge orders (*Achaeta*, *Antigonia*, *Gobio*, *Phakellia*, *Paratimea*, *Telmatactis*, *Tinca*). With the records' own lineage as the reference instead of COL, the picture is the same (63 at family level, 6 at order level), plus *Trachysalambria*, a penaeid shrimp that BOLD files under Pilumnidae. With COL as the reference that BOLD error disappears |
| Merged ids | 35 of the 38 genera with more than one NCBI id | *Onchidella* (36932, a gastropod, and 262330, the sand dollar *Peronella*) | 29 of the merged pairs are the same taxon, 3 part at family level, *Patella* at superfamily level and *Myosotella* at order level. These are synonyms and lumped genera. 3 ids have no lineage in ChecklistBank |
| Barcode neighbours | 676 genera with at least 5 cross-genus hits | *Onchidella* (16 hits, all pulmonates; sisters are echinoderms), *Arbacia* (its sister in the backbone is *Onchidella*), *Magelona* (11 hits in molluscs; its COI looks molluscan, probably a marker artefact) | *Plumularia* has the lowest share above zero, 0.25: 24 of its hits are the brittle star *Ophiothrix*, the epibiont contamination noted in the analysis. Its other 8 hits are hydroids, so it passes |

The false positives of the three checks do not overlap. That is why two failures are required, as the holistic analysis proposed.

**Sensitivity.** *Onchidella* is still the only flagged genus whether `flag_level` is `superfamily`, `order`, `class` or `phylum`, and whether `max_share` is 0 or 0.25. Only the number of genera for review changes: 13 or 14 at superfamily level, 10 or 11 at order level, and 2 or 3 at class or phylum level. The run has a single real misplacement, so it cannot tell how many misplacements the checks miss. The error injection of #56 is meant for that.

## `reanchor/` (#50)

The backbone with flagged genera re-anchored before dating ([#50](https://github.com/naturalis/timegraft/issues/50)), at the defaults (`mode: apply`, `min_severity: class`, no curated table). It contains `backbone.tre`, `node_ages.tsv`, `crown_ages.tsv`, `genera.tsv`, `concordance.tsv` and `metadata.json`. The new TimeTree queries are in `timetree_cache.json`.

**What moved.** Only *Onchidella*, the one flagged genus. Its reference family, Onchidiidae (from COL), is a node of the synthesis (ott474706), and *Onchidella* now hangs there instead of at its own synthesis node among the sea urchins. Its row in `genera.tsv` records the trigger (three of three checks failed, severity 5), the original anchor (ott162893), the target and how it was found (`reference_lineage;taxon_in_synthesis`), and `auto` as the source. No other genus is affected; `mode: report` and a curated `keep` for *Onchidella* both reproduce the backbone of `backbone-col/` exactly.

**What that changed:**

- **Sisters and outgroups.**
  - *Onchidella*'s nearest sister clades are now 325 gastropod genera, the bivalves and the cephalopods. Before, they were *Arbacia*, the other sea urchins and the sea cucumbers.
  - *Arbacia*'s sisters are now *Paracentrotus*, *Psammechinus* and *Sphaerechinus*. Before, its only sister was *Onchidella*.
- **Barcode neighbours.** The check rerun on the corrected backbone (`neighbour_concordance_after`) goes from 0 to 1 for both *Onchidella* and *Arbacia*.
- **Stem ages.**
  - *Arbacia*: 360.0 Ma before, now 207.5 Ma.
  - *Onchidella*: 360.0 Ma before, now 466.4 Ma. The synthesis resolves Onchidiidae only to a 30-way polytomy within the gastropods, which TimeTree dates at 466 Ma (19 estimates). The genus is in the right clade now, but at the depth the synthesis allows, which is a matter for #51 and #52.
- **The two deepest nodes below the root.** Before, they were 750.0 and 749.9 Ma; now they are 682.3 and 682.0 Ma. With *Onchidella* among the sea urchins, TimeTree had dated their node at 721 Ma (Bilateria). That age outranked the higher-taxon age of 682 Ma for the node above, so both were dropped and interpolated near the root. One misplaced genus therefore shifted the deepest backbone ages, which enter the PD of every sample. This is the propagation the holistic analysis describes.
- **Everything else.** 767 of the 780 node ages are unchanged.

## `anchoring/` (#51)

The backbone with majority-clade anchoring ([#51](https://github.com/naturalis/timegraft/issues/51)) at the defaults (`rule: majority`, `share: 0.5`, `min_species: 3`, `prefer_sampled: true`, `min_sampled: 2`), on top of `reanchor/`: `backbone.tre`, `node_ages.tsv`, `crown_ages.tsv`, `genera.tsv`, `concordance.tsv`, `metadata.json`. `rule: mrca` with `prefer_sampled: false` reproduces `reanchor/` exactly.

**Which genera.** The rule applies to the 149 genera that are not a node of the synthesis and are anchored on their species; the 998 that are nodes and the 38 attached at an enclosing taxon are untouched (998: the 996 of the original run, plus *Cepola*, *Micropterus* and *Sergia*, which COL resolved in #48, minus *Onchidella*, which has status `reanchored` since #50). For 145 of the 149 the anchor uses the species sampled in the run; for 4 there were fewer than two of those in the synthesis, so all species of the genus in OTT were used. 62 genera are now anchored on a majority clade. 75 keep the MRCA because no smaller clade holds a majority of their species (`no_smaller_majority`), and 12 keep it because they have fewer than three species in the synthesis (`too_few_species`).

**Outlier sensitivity.** Genera anchored at the base of a clade of more than 50 genera go from 20 to 12, and of more than 10 genera from 61 to 43. Examples, as genera in the anchor clade under the MRCA and then the majority rule:

- *Carassius*: 277 to 2, with *C. gibelio* and *C. cuvieri* outside.
- *Caryophyllia*: 269 to 10.
- *Oculina*: 235 to 3.
- *Squatina*: 117 to 1.
- *Barbus*: 114 to 2.
- *Octopus*: 49 to 10.

`anchor_outside_share` and `anchor_outside_species` give, for each genus, the species left out.

**Effect on ages.**

- 31 stem ages change: 25 decrease and 6 increase.
- Largest decreases: *Etmopterus* 258 to 130 Ma, *Loligo* and *Alloteuthis* 158 to 77 Ma, *Squatina* 258 to 182 Ma, *Pagellus* and *Dentex* 62 to 22 Ma, *Balanus* 94 to 57 Ma, *Raja* and *Dipturus* 98 to 68 Ma.
- The increases are small, at most 13 to 20 Ma (*Sepietta*, *Rondeletiola*).
- 758 of the 780 earlier node ages are unchanged; the backbone now has 784 nodes, because genera that were part of polytomies are separated.
- The total branch length of the backbone falls by 0.25%.
- Placement concordance is unchanged: *Onchidella* is flagged and re-anchored, and *Arbacia* and *Magelona* are for review.

Taking each part on its own:

- Sampled species with the MRCA rule changes one anchor, for *Loligo*.
- The majority rule on all species moves 16 genera and changes 8 stems.

**What it does not fix.** The worst cases in the analysis keep their anchors, because their species are scattered over the synthetic tree rather than drawn out by a few strays: *Mycale* (465 genera, all 8 sampled species spread out), *Munidopsis* (238), *Trachurus* and *Pseudocaranx* (190), *Periclimenes* (170) and *Phakellia* (136). They are marked `no_smaller_majority`. They need either weighting of the conflicting TimeTree ages around them (#52) or a curated decision.

## `agefit/` (#52)

Backbone ages from a weighted fit of all TimeTree calibrations ([#52](https://github.com/naturalis/timegraft/issues/52)), at the defaults, on top of `anchoring/`. The folder holds `backbone.tre`, `node_ages.tsv` and `metadata.json`. `genera.tsv`, `concordance.tsv` and `crown_ages.tsv` are identical to those in `anchoring/`, because the topology does not change. `ages.method: precedence` reproduces `anchoring/` exactly.

**Conflict metrics over the 387 TimeTree calibrations** (from `metadata.json`; a factor is the final age over TimeTree's, or the reverse):

| | Median factor | 90% | Largest | Off by more than 1.5 | RMS of residual / sigma |
| --- | --- | --- | --- | --- | --- |
| Precedence rule | 1.00 | 1.32 | 6.49 | 26 | 1.32 |
| Weighted fit | 1.00 | 1.11 | 3.07 | 5 | 0.38 |

This is what the fit optimises, so it shows that the fit honours the evidence it is given. It does not show that the ages are better.

**Held-out TimeTree ages** (`holdout.py`, 50 random halves of the calibrations hidden; each hidden age is compared with the age the visible half gives after interpolation):

| | Median factor | 90% | Off by more than 1.5 | Off by more than 2 |
| --- | --- | --- | --- | --- |
| Precedence, all hidden | 1.319 | 2.52 | 35.6% | 17.3% |
| Fit, all hidden | 1.318 | 2.49 | 35.0% | 16.9% |
| Precedence, 4+ estimates | 1.210 | 1.88 | 22.5% | 7.2% |
| Fit, 4+ estimates | 1.212 | 1.85 | 21.9% | 6.7% |

Where a node has no calibration of its own, the fit predicts about as well as the precedence rule, and a little better in the tail. Its gain is at the calibrated nodes: it no longer throws away well-supported ages.

**The conflicts listed in the analysis** (TimeTree age and number of estimates; precedence age; fitted age):

| Node | TimeTree | Precedence | Fit |
| --- | --- | --- | --- |
| 27-genus crab clade (ancestor) | 54.9 Ma (4) | 54.9 | 168.6, reported as the one outlier (3.6 sigma) |
| Eubrachyura | 156.8 Ma (6) | 54.8 (dropped) | 166.9 |
| Heterotreme nodes | 195.5 Ma (2) | 30 to 44 (dropped) | 164 to 167 |
| Lymnaeoidea | 136.8 Ma (2) under Hygrophila 50.0 Ma (1) | 39 to 44 (dropped) | 106.8 |
| Soleid node | 63.6 Ma (2) under Soleidae 14.9 Ma (2) | 17.2 (dropped) | 44.3 |
| Sparid node | 62.2 Ma (1) under Sparidae 29.2 Ma (1) | 25.8 (dropped) | 42.2 |
| Hydrobiid node | 33.9 Ma (1) under Hydrobiidae 16.6 Ma (1) | 8.3 (dropped) | 23.6 |

For the crab clade, the fit comes out as the analysis argued: it trusts the descendants. Where both sides rest on one or two estimates, the fit settles between them, which is as much as the evidence allows. Re-querying with disjoint picks (#53) is meant to settle those cases.

**Overall:**

- 118 of the 784 node ages move by more than 10% and 40 by more than a factor 1.5, almost all upwards.
- 136 genus stems move by more than 10%: 130 older and 6 younger.
- The total backbone length grows by 2.8%. The root stays at 750.1 Ma.
- TimeTree crown ages, which are capped at 0.9 of the stem, will therefore be capped less often in the genus trees.

## `requery/` (#53)

Conflicting nodes re-queried with disjoint picks and classified ([#53](https://github.com/naturalis/timegraft/issues/53)), at the defaults (`requery.mode: classify`, `z_trigger: 2`, `ratio_trigger: 1.5`, `move: 1.25`, `attempts: 3`), on top of `agefit/`.

- `node_ages.tsv` and `metadata.json` are from that run. The backbone itself is identical to `agefit/`, since classification changes no age.
- `node_ages_apply.tsv` is from the same run with `mode: apply`. That mode was removed in [#86](https://github.com/naturalis/timegraft/issues/86) (see below); the file is kept as the record of what it did.
- The re-queries are in `timetree_cache.json`. Rebuilding from it asks TimeTree nothing and gives the same classes.

**22 nodes were re-queried**: 21 as one of the two nodes of a precedence conflict of 1.5 or more (among them the crab clade, which is also the fit's outlier, 3.6 sigma off), and one gadiform node for a fit residual of 2.4 sigma alone (unresolved).

| Class | Nodes | Which |
| --- | --- | --- |
| `under_spanning` | 1 (high) | The 27-genus crab clade: 54.9 Ma at first; with disjoint picks 156.8 Ma (6 estimates), exactly TimeTree's age for Eubrachyura below it. The first picks fell within Portunoidea, as the holistic analysis suspected |
| `topology` | 4 | Same age when asked again, conflict stands. Leuciscine cyprinids, 19.2 Ma against 29.6 from the fit (high). Hydrobiidae, 16.6 against 23.8 (medium). An eel node, 172.4 against 136.9 (high). Asellid isopods, 244.2 against 157.2 (medium) |
| `consistent` | 4 (high) | Partners of a conflict whose other side was at fault, among them Eubrachyura itself |
| `unresolved` | 13 | 9 where TimeTree found the disjoint picks on only one side (among them Lymnaeoidea and Hygrophila, and the heterotreme crab nodes), and 4 where every taxon of a side had been used (among them the sparid and the hydrobiid node) |

So the analysis's two readings are both seen. The crab clade is confirmed as under-spanning. Where TimeTree repeats its age with other picks, the conflict lies between OToL's and TimeTree's trees; these are the nodes to look at for topology. The 13 unresolved cases are what the method cannot reach with the taxa in the run.

**With `mode: apply`**, the crab clade's calibration becomes 156.8 Ma with its own uncertainty. The node is no longer an outlier, and its fitted age moves from 168.6 to 167.7 Ma: the fit had already set the first age aside. No other node moves by more than 1%. Against the calibrations as replaced, calibrations off by more than a factor 1.5 go from 5 to 4.

**Removed in #86.** Measured end to end in #73 (below), `apply` changed nothing that matters: the one calibration it replaced was the fit's outlier already, dated near the re-query's answer. `mode: apply` is now refused; `classify` stays, as a diagnostic on which no age depends.

## `crowns/` (#54)

TimeTree crown ages of the species sampled, and the plausibility test against the barcodes ([#54](https://github.com/naturalis/timegraft/issues/54)), at the defaults (`crown_query.basis: sampled`, `min_sampled: 2`, `single_species: none`; `crown_age.plausibility` with `rate_factor: 10`, `saturation: 0.15`, `young_factor: 3`). The backbone is identical to `agefit/`.

- `crown_ages.tsv` and `metadata.json` are the backbone outputs, with both the sampled and the global crown per genus.
- `crowns_compare.tsv` holds the crown age of each of the 1,039 genera with a subtree, under the four combinations of basis and test.
- `crown_compare.py` makes that table from a genus-stage run. The crown decision depends only on the root-to-tip distance, rate and stem age the run records, together with the crown age table, so the trees need not be rebuilt per combination.
- The genus stage was run as the Iberian configuration does it, with the literature crown ages of `data/crown_ages/literature.tsv` (*Gammarus*, *Niphargus*, *Daphnia*), on shards made from this backbone and `units/screened.tsv` of the archive. All four combinations apply that table first, as the workflow does. Recomputed with the run's own settings, the decisions match the run for all 1,039 genera.
- The new TimeTree queries are in `timetree_cache.json`.

**Basis.** 312 genera get the crown of their sampled species and 21 fall back to the global crown. 262 are sampled with a single species and get no TimeTree crown; 10 of those had a global one before. Of the genera with both answers, the sampled crown differs from the global one for 43, younger for 26 (*Trachurus* 24 to 6 Ma, *Mugil* 57 to 25, *Margaritifera* 230 to 109). Note that "sampled" means the species of the reference records, which for these BOLD data is mostly the genus worldwide (*Gammarus*: 184 species), so the basis changes less than it would for a truly regional reference.

**Extreme crowns**, among the 1,039 genera:

| | TimeTree crown used | Crown > 10 × barcode age | > 20 × | Crown < barcode age / 3 |
| --- | --- | --- | --- | --- |
| Before #54 (global, no test) | 267 | 42 | 7 | 5 |
| Sampled only | 281 | 41 | 10 | 6 |
| Global with the test | 251 | 31 | 0 | 0 |
| Sampled with the test (new default) | 260 | 26 | 0 | 0 |

The sampled crowns on their own let a few more extreme values in: more genera get a TimeTree crown, and TimeTree sometimes knows only a few of the sampled species. *Gammarus* is the clearest case: TimeTree knows 4 of its 184 sampled species, all close, and gives 1.1 Ma against 13.8 Ma from the barcodes. Here the literature table sets its crown instead. With the test, the extremes are gone in both directions.

**Demoted, too old** (15; TimeTree crown of the sampled species, then the new crown age): *Ruditapes* 69 to 9.0 Ma (1.3% divergence), *Haliclona* 444 to 73, *Mycale* 162 to 29, *Hydra* 193 to 40, *Phorbas* 127 to 25, *Tethya* 131 to 27, *Aulopus* 53 to 11, *Cliona*, *Ircinia*, *Spongia*, *Holothuria*, *Margaritifera*, *Mimachlamys*, *Chimaera* and *Illex*. These include all seven genera the holistic analysis found above 20 times the barcode minimum.

**Not used, too young** (6): *Stephanocyathus*, *Conchoderma* (1.0 Ma against 9.3), *Gadomus* (0.1 against 3.6), *Leptaxis*, *Euchaeta* and *Orculella*. Their crowns become the midpoint between the barcode age and the stem cap.

**Overall.** 76 crown ages change, 26 of them older, by a median factor of 1.85. The sum of crown ages falls by 4.8%. The test allows a genus to evolve ten times slower than the rate, so 26 genera remain above 10 times the barcode age. Most are sponges, cnidarians and elasmobranchs, where that is plausible.

## `screening/` (#55)

Screening of the reference units with the extensions of [#55](https://github.com/naturalis/timegraft/issues/55): a wider reference, thresholds per class, a codon comparison with the nearest relative, a choice for mutual pairs, a relative-rate check in the genus subtrees, and a reason for every decision. `benchmark.py` makes every table here except the two `rate_outliers` tables, from `units/representatives.tsv` of `iberia-run-tolerant.tar.gz` and the records of `records.tsv.gz` without those in its `units/rejected.tsv`, with VSEARCH 2.29.1 on two cores. Run on 13 November 2026.

- `screened.tsv.gz` and `calibration.tsv`: `units/screened.tsv` and `units/screening_calibration.tsv` as `screen_units` writes them at the defaults.
- `injection.tsv`, `injection_classes.tsv`: mislabelled units, over a grid of thresholds and per class.
- `numt_simulation.tsv`: simulated nuclear copies against real pairs of nearest relatives.
- `external.tsv`: the wider reference.
- `runtime.tsv`: time per step.
- `rate_outliers.tsv`: the relative-rate columns of `provenance.tsv` for every genus subtree of a full run at the defaults, on the corrected screening: the `results/iberia/units/screened.tsv` of that run ([#76](https://github.com/naturalis/timegraft/issues/76)). It makes the same decision for every unit as `screened.tsv.gz` above, and differs from it only in line endings and, for 10 units, in a best-hit identity in the third decimal. `rate_outliers_set_aside.tsv`: the genus stage of the same run again, on the same `units/`, `backbone/` and `genera/`, with `rate_outlier_action: set_aside`. `rate_outliers.py FLAG SET_ASIDE OUT` writes both tables from the two result folders and prints the figures below. The run is that of `main` at `4721ea0` from `records.tsv.gz` with `config/config.yaml` and `config/iberia.yaml` (OTT 3.7.3, synthesis 16.1, `timetree_cache.json`, VSEARCH 2.32.0, MAFFT 7.505; 14 November 2026); the set-aside genus stage was rerun with `snakemake --rerun-triggers mtime` and an overlay that sets only `markers.coi.screening.rate_outlier_action: set_aside`.

**What changes at the defaults.** The rules are those of #38, but the search now fills in what it used to miss. VSEARCH keeps the first ten hits of each unit, and for 12,481 units all ten were of one side: 11,734 only congeners, 747 only units of other genera. Those units are searched again with up to 100 hits (`deep_maxaccepts`). That gives 4,949 units a nearest unit of another genus and 276 a nearest congener that they lacked, and changes 175 decisions: 163 units that were `other_genus` only because their congeners had been crowded out are now kept, and 12 others change in smaller ways (6 kept units become `other_genus`). The defaults now set aside 1,139 units (695 `other_genus`, 444 `isolated`; 4.6%), against 1,294 in the archive; 23,687 are kept and 56 kept with their whole genus. Every row of `screened.tsv.gz` has the thresholds that applied, where its nearest hits came from and its reason in words, so no unit leaves its genus without a stated cause.

**Mislabelled units.** In each of five replicates, 2% of the kept units of genera with at least three units were given the name of another such genus, either of the same family (333 units) or of another order of the same phylum (467). The search is not repeated: only the names change, so each setting is cheap to test.

| `margin` | `mutual_pairs` | Caught, same family | Caught, other order | Correct units set aside with them, per 333 (family) | Set aside without injected errors |
| --- | --- | --- | --- | --- | --- |
| 0 | both | 0.93 | 0.98 | 349 | 7.9% |
| 0.01 | both | 0.91 | 0.98 | 163 | 5.8% |
| **0.02** | **both** | **0.89** | **0.99** | **112** | **4.6%** |
| 0.03 | both | 0.86 | 0.99 | 90 | 4.1% |
| 0.05 | both | 0.79 | 0.99 | 59 | 3.7% |
| 0.02 | further | 0.88 | 0.99 | 25 | 4.2% |

All at `min_identity` 0.80. Errors across orders are nearly always caught; errors within a family are the hard case, and one in nine is missed at the defaults (36 of 333 in one replicate): 29 units whose congener and other-genus identities lie within the margin of each other, and 7 in genera that would otherwise lose all their units. Raising `min_identity` catches a few more within families (0.93 at 0.85) but sets aside 15% of units without injected errors, against 4.6%.

What the error does to correct units was the surprise. 76 of 86 correct units set aside in one replicate had an injected unit as their nearest unit of "another genus", closer than their own congeners: in most cases its nearest true congener. A pair cannot tell which of the two carries the wrong name. `mutual_pairs: further` keeps the unit of the pair that is closer to its own genus. It cuts the collateral by more than three quarters at the cost of one error in a hundred, and sets aside 91 fewer units in the run itself (604 `other_genus` instead of 695). It is not the default yet: what it does to rooting and crown ages is for #56 to judge.

**Thresholds per class.** `calibration.tsv` suggests `min_identity` from 0.80 (most classes) to 0.89 (Demospongiae), from the 1% quantile of congener identity. With the suggestions, recall per class is the same (Teleostei 0.88 to 0.89; the other classes unchanged), and slightly more units are set aside (Gastropoda 4.3% to 5.1%, Branchiopoda 1.7% to 2.5%), so the defaults stay. The classes differ more in how many units are set aside without injected errors than in recall: from 1.1% (Elasmobranchii) and 1.9% (Teleostei) to 9.4% (Polychaeta), 10% (Demospongiae) and 15% (Gymnolaemata). Those high shares are where genera are least natural or least well identified, not where the thresholds are wrong. Recall per class rests on few injected units in some classes (4 sponges, 8 bryozoans per replicate set).

**Nuclear copies.** 2,000 unit sequences were copied with random substitutions at all codon positions, as a nuclear copy accumulates them, and compared with their source. At the defaults (`min_changed_codons: 8`, `max_nonsynonymous_share: 0.5`), copies 2% from their source are flagged `numt_like` in 97% of cases and copies 4% or more from it in nearly all (99.8% and more); copies 1% from it are not, because fewer than eight codons differ. Such copies fall within the BIN of their source and do not form a unit of their own. Among real pairs of nearest relatives, 1.1% are flagged: 265 units, at a median identity of 0.97 to their relative with 17 changed codons. Nuclear copies and sequences with many errors look alike in this test. Of the copies with substitutions, between 86% (1%) and 34% (8%) still pass the reading-frame filter, so the filter alone misses most recent copies.

A first version took the reading frame of the frame with fewest stops and, among equals, the first. Under the echinoderm code, with only two stops, several frames are often open, and eight sea cucumber units (seven *Holothuria*, one *Psolus*) were flagged for changes that are silent in their true frame. Among equally open frames, the one with the fewest amino-acid changes is now taken, and all eight have nearly all their changes silent. Two other *Holothuria* units remain flagged: a pair at 97% identity of which 15 of 21 changed codons alter the amino acid.

245 pairs are out of frame over a stretch (`frameshift`), mostly by a single base in either sequence; the pair cannot tell which. They are reported, not acted on.

**Relative rates.** On the genus stage of a full run at the defaults, on the corrected screening ([#76](https://github.com/naturalis/timegraft/issues/76); the figures of #55 were made on the screening of the archive): in 824 genera with at least four units, 432 units in 244 genera lie more than 3.5 robust standard deviations above the median root-to-tip distance of their genus, 123 genera above 5 and 35 above 10. The largest scores come from small genera whose units are otherwise very close (*Malacolimax*, *Hypleurochilus*, *Talitrus*). 44 of the 432 units (10.2%) are `numt_like`, against 1.1% of all units: the two diagnostics point at the same sequences far more often than by chance. The list was a diagnostic only until [#73](https://github.com/naturalis/timegraft/issues/73) made `set_aside` the default (`options/`). With `rate_outlier_action: set_aside` (the genus stage rerun as above), the 432 units leave their subtrees and are placed like other set-aside units: mean root-to-tip distance in the 244 genera falls by a median of 4%, and 178 crown ages change, by a median of 2% (9 older, 169 younger) and by more than a quarter in 10 (*Sphaerocoryne* 45 to 19 Ma, *Bathytoshia* 16 to 8 Ma, *Myzobdella* 32 to 19 Ma). The other 66 genera take their crown from TimeTree or the literature. The sum of all crown ages falls by 1.1%. The corrected screening changes the list in places: *Pelagia*, the largest change on the archive's screening (47 to 18 Ma), now keeps an eighth unit that the second search no longer sets aside, against which its three long branches are no longer outliers. Whether setting them aside is better is for the gate to judge (#73); `rate_outliers_set_aside.tsv` has the provenance columns of that run.

**A wider reference.** The genera of each family were split at random between the run (16,011 units) and an external reference (8,870 sequences, all within families of the run). Screening the run half alone sets aside 683 units, of the 783 that the screening with all genera sets aside among them: 108 are missed, because the genus they are closest to is not in the run, and 8 are extra. With the reference, 780 of the 783 are found and none is extra; 173 decisions rest on an external hit, as `best_other_scope` records.

**Runtime**, on two cores: the all-against-all search of 24,882 units takes 95 s with ten hits per unit. Searching the 12,481 one-sided units again with up to 100 hits, and keeping the alignments for the codon comparison, brings that to 269 s, nearly three times as long; `deep_maxaccepts` below 100 saves time at the risk of leaving a side empty. Decisions take 0.9 s, the codon comparison 9 s and the calibration 0.1 s. The external reference cost nothing measurable: 185 s for the 16,011 units of the run half, 182 s with 8,870 more sequences in the reference, because the search time is set by the queries more than by the reference. The relative-rate check only summarises root-to-tip distances that the genus stage already computes; that stage took 26 minutes here and 24 for `crowns/`, a difference that time spent on these sums cannot account for. Memory is not an issue: the kept alignments are two per unit.

## `benchmark/` (#56)

The release gate of the whole layer ([#56](https://github.com/naturalis/timegraft/issues/56)): `consistency-layer` against `main`, both run end to end, plus backbone builds with injected misplacements, perturbed TimeTree ages and half the genera dropped. `benchmark/GATE.md` has the metrics and thresholds as declared before the run, `benchmark/REPORT.md` the outcome and the recommendation, `benchmark/README.md` how to rerun it, and `benchmark/results/` the tables.

In short: 25 of 28 must metrics pass. The real misplacement is fixed end to end; 118 of 120 injected merges are found and 117 placed back in their class, with no false flag; conflicts and extreme crown ages fall; the backbone moves less under noise in TimeTree (node ages that move by more than a factor 1.5: 21% to 9%) and when half the genera are dropped; sample rankings by PD are stable (0.97 to 0.99); the run takes 3% to 9% longer and is reproducible offline. The three failures: after an injected merge is corrected, the species of the wrong taxon still go to TimeTree and the genus returns to its family, not to its place in it (two metrics), and peak memory is 1.61 times that of `main` at 1.3 GB (one metric, with a threshold set too tight). The report recommends merging with the defaults on and lists the follow-ups.


## `rooting/` (#75)

Units on the wrong side of the root after the screening fix of #55 ([#75](https://github.com/naturalis/timegraft/issues/75)). The gate (#56) found 386 genera with such units in the default run against 366 with the consistency layer switched off, and 314 units of a genus among its outgroup against 276. This was not a gate metric.

How it was made, on 14 November 2026: two runs of the workflow at `main` (`4721ea0`) through the genus stage, from `records.tsv.gz` with `config/config.yaml` and `config/iberia.yaml`. The legacy run adds `benchmark/legacy.yaml`, as `main` ran before the layer. Both use `timetree_cache.json`, OTT 3.7.3 and synthesis 16.1, VSEARCH 2.32.0 and MAFFT 7.505. The runs reproduce every count of `benchmark/results/end_to_end.tsv` on this topic: 1,036 and 1,039 genus subtrees, 1,294 and 1,139 units set aside by screening, 366 and 386 genera with units on the wrong side, 276 and 314 units among the outgroup, and 20 and 19 crown ages that depend strongly on the root. "Strongly" means that `crown_age_max` is at least 1.25 times `crown_age_min`; that is the definition that gives the gate's numbers. The runs themselves are not committed.

- `rooting.py LEGACY DEFAULT OUT` compares the two runs. A unit is on the wrong side (`violations`) when it is a unit of the genus that the root puts among the outgroup (`misplaced`), or an outgroup unit that the root puts inside the genus. The provenance names only the first kind, so the script rebuilds the unrooted tree of every genus whose wrong-side count or misplaced units differ (79 genera). It builds it as `build_genus()` does: MAFFT, k2p, BIONJ. It then reads the minimum-violation edges of `root_genus()` from that tree, and checks that the rebuilt counts equal the recorded ones, which they do for every genus. Identities are VSEARCH global identities, as in the screening. It writes `summary.tsv`, `genera.tsv` (the 79 genera) and `units.tsv` (the 220 units on the wrong side in one run only).
- `set_aside_effect.py RUN OUT` rebuilds each genus of the default run that has misplaced units (188) as `build_shard.py` does: once with all its units, which must reproduce the recorded crown age (it does), and once without the misplaced units. It writes `set_aside_effect.tsv`.

**1. Are the newly misplaced units the ones the screening fix kept?** Mostly, yes. Of the 23 genera that have units on the wrong side in the default only (`wrong_side_only_in` in `genera.tsv`):

- In 16, a unit that the fix kept is itself on the wrong side: its decision changed from `other_genus` to `keep`. 18 of the 20 misplaced units in these genera are such units.
- In 6, the fix added units to the genus, and the wrong-side units are outgroup units that the changed tree now puts inside it (*Calanoides*, *Calanus*, *Cobitis*, *Euomphalia*, *Favorinus*, *Macrogastra*).
- 1, *Caryophyllia*, has nothing to do with screening: four of its outgroup units changed with the backbone.

The 3 genera with wrong-side units in the legacy run only (*Dendrophyllia*, *Felimida*, *Mourgona*) lost them when the fix changed their trees.

**2. Are they genuine?** In the sense that the barcodes cannot place them, yes; they are not misidentifications.

- The 20 misplaced units are 79 to 85% identical to their nearest congener and 80 to 85% to the nearest outgroup unit, a median of 1.2 points closer to the outgroup (at most 2.3). These are the units that screening used to set aside because their nearest hit was in another genus. They are about equally far from everything, at a depth where COI distances saturate; a misidentified record of an outgroup genus would be 95% identical or more to it. The root follows the slightly shorter distance, and the genus is no clade in these barcodes.
- The 14 outgroup units inside a genus are mostly an artefact of the tree. 10 are much closer to their own genus (median 90.5%) than to the genus they were put in (about 82%). For example, a *Calanus* unit inside *Calanoides* is 97.8% identical to *Calanus*.
- The one clear data error is unrelated to the fix: in *Caryophyllia*, a unit filed under *Stephanocyathus* is 95.9% identical to *Caryophyllia* and 82.3% to its own genus.

**3. Does it matter for crown ages?** Little, overall:

- Over the 22 genera of the 23 with a crown in both runs, the median change is a factor 1.03. Five change by more than 10%.
- Two of those five do not come from the rooting. *Cobitis* (11.1 to 20.1 Ma) takes its TimeTree crown from the sampled species instead of the whole genus (#54). *Calanoides* (18.8 to 29.0 Ma) gained two deep units, and its crown does not depend on the root.
- The other three come from misplaced units: *Athanas* (27.3 to 40.1 Ma, three units, one of them misplaced), *Phyllaplysia* (21.9 to 26.5 Ma) and *Hediste* (39.7 to 43.9 Ma). *Athanas* and *Phyllaplysia* now depend strongly on the root; no genus of the 23 did before.
- Across the whole run, the number of crowns that depend strongly on the root went from 20 to 19.

**What setting the misplaced units aside would do** (`set_aside_effect.tsv`, over the 188 genera of the default run with misplaced units):

- 24 genera would be left with fewer than two units and keep them.
- The other 164 change their crown by a median factor of 1.03. 37 change by more than 10% and 7 by more than a factor 1.5, mostly towards younger (129 of 164).
- Only 1 of the 18 crowns among them that depend strongly on the root still would. This is partly by construction, since the genus without its misplaced units is one of the root positions behind that range.
- For the 23 genera, it gives back the legacy crown almost exactly (*Phyllaplysia* 21.94, *Acanthochitona* 38.50, *Otala* 15.34 against 15.28). *Athanas* comes to 31.4 Ma instead of 27.3, and *Hediste* to 39.2 instead of 39.7.
- In 6 genera, the rebuilt tree puts other units among the outgroup in their turn; those are kept.

**Decision.** `rooting.misplaced_action` is now a setting: `keep` (the default, which changes nothing) or `set_aside`. With `set_aside`, the subtree is built once more without the misplaced units, and they are placed like units set aside by screening (reason `screen_root_misplaced`). It mirrors `screening.rate_outlier_action`.

The misplaced units are genuine in the sense that the barcodes cannot place them, and they matter for the crown of a few small genera. But they are not wrong records, and leaving them in a subtree they do not resolve is what makes those crowns depend on the root. Whether `set_aside` should become the default changes 37 crown ages, so it should be decided on the gate with rooting as a metric (#74), not on this run alone. `mutual_pairs: further` (#73) addresses the screening side, and can be measured on the same gate.

## `options/` (#73)

The options of the consistency layer that were left at their conservative defaults, each run end to end against the default ([#73](https://github.com/naturalis/timegraft/issues/73)). It covers the four of the issue, and `rooting.misplaced_action` of #75.

How it was made, on 15 November 2026:

- **The default** is the full run of the gate's rerun on `gate-89-combined`. Its pipeline code equals `main` at `8e57536` except for the review fix of #72, which leaves the output unchanged.
- **Each alternative** is that run continued at `main` (`8e57536`) with one overlay setting one option. Snakemake (`--rerun-triggers mtime`) started from the step the option affects: the genus stage for `rate_outlier_action` and `misplaced_action`, the backbone for `requery.mode`, and the screening for `translation.action` and `mutual_pairs`. Each continued through the final tree.
- **Inputs:** `records.tsv.gz`, `config/config.yaml` and `config/iberia.yaml`, `timetree_cache.json`, OTT 3.7.3, synthesis 16.1, VSEARCH 2.32.0 and MAFFT 7.505. The runs are not committed.

`compare.py OUT DEFAULT NAME=RESULTS ...` writes `options.tsv` and `crown_changes.tsv` (every crown changed by more than 10%). It uses the definitions of the gate (`benchmark/evaluate.py`: tails 3a to 3d, the three PD designs of 6a with seed 6) and of #75 (a crown depends strongly on the root when `crown_age_max ≥ 1.25 × crown_age_min`). Run on the gate's two full runs, it reproduces the gate's numbers for these metrics.

| | default | `requery.mode: apply` | `translation.action: set_aside` | `mutual_pairs: further` | `rate_outlier_action: set_aside` | `misplaced_action: set_aside` |
| --- | --- | --- | --- | --- | --- | --- |
| units set aside by screening | 1,139 | 1,139 | 1,401 (262 `numt_like`) | 1,048 | 1,139 | 1,139 |
| units set aside from subtrees | 0 | 0 | 0 | 0 | 432 | 282 |
| placed / on the genus stem / left out | 872 / 476 / 6 | the same | 1,120 / 490 / 6 | 784 / 473 / 6 | 1,256 / 521 / 9 | 1,134 / 496 / 6 |
| genera with units on the wrong side of the root | 386 | 386 | 388 | 390 | **346** | **268** |
| units of a genus among its outgroup | 314 | 314 | 318 | 307 | **248** | **42** |
| crowns that depend strongly on the root | 19 | 19 | 19 | 19 | **11** | **2** |
| crowns changed by more than 10% (older / younger) | | 0 | 2 (0 / 2) | 1 (1 / 0) | 31 (0 / 31) | 35 (0 / 35) |
| of which by more than a quarter | | 0 | 1 | 0 | 10 | 14 |
| sum of crown ages | | ±0 | −0.14% | +0.04% | −1.09% | −1.27% |
| 3a / 3b / 3c / 3d | 0 / 25 / 0 / 1 | 0 / 25 / 0 / 1 | 0 / 25 / 0 / 1 | 0 / 25 / 0 / 1 | 0 / 26 / 0 / 1 | 0 / 29 / 0 / 1 |
| 6a PD rank correlation (150 units; 100 genera × 1; 100 genera × 5) | | 1.000; 1.000; 1.000 | 0.9995; 1.000; 0.998 | 0.9997; 0.9997; 0.997 | 0.994; 0.998; 0.982 | 0.995; 0.997; 0.945 |
| median PD ratio, 100 genera × 5 | | 1.000 | 1.000 | 1.000 | 1.009 | 1.026 |

What the numbers say:

- **`requery.mode: apply`** changes 9 of 784 backbone nodes, all in one crab clade and by at most 0.5%. No crown, rooting or PD changes.
- **`translation.action: set_aside`** sets aside 262 likely nuclear copies. Rooting gets slightly worse (2 more genera, 4 more units among the outgroup), and two crowns change.
- **`mutual_pairs: further`** keeps 91 units that `both` sets aside. Rooting is mixed: 4 more genera with units on the wrong side, 7 fewer units among the outgroup. One crown changes.
- **`rate_outlier_action: set_aside`** improves every rooting measure. It makes 31 crowns younger by more than 10%, and PD hardly moves. 3b rises by one: *Sphaerocoryne* keeps three near-identical units, its barcode age falls from 8.1 to 1.5 and its crown from 45.0 to 19.4 Ma.
- **`misplaced_action: set_aside`** improves rooting most: 42 units among the outgroup instead of 314, and 2 crowns that depend strongly on the root instead of 19. It makes 35 crowns younger by more than 10%. 3b rises by four for the same reason as above: small genera lose their deepest units, and their barcode age falls more than their crown (*Myxilla* 40.9 to 16.8 Ma, barcode age 5.6 to 0.9). But of the 263 set-aside units that are placed, only 43 are placed in their own genus. 220 go next to units of another genus, at a median identity of 84%. That is also why PD of samples of five units per genus rises by a median of 2.6%: such a sample now spans the deeper split to wherever these units were placed.

**Decision** (by Rutger Vos, 16 November 2026), by the rule of the issue that a default changes only where rooting does not get worse:

- **`rate_outlier_action` becomes `set_aside`.** Rooting improves on every measure, the crowns that change get younger, and PD hardly moves.
- **`misplaced_action` stays `keep`** for now. Rooting improves most, but 220 of the units placed go into another genus on 84% identity. To be revisited once set-aside units can be placed within their own genus.
- **`requery.mode` stays `classify`** (no effect), **`translation.action` stays `flag`** (rooting slightly worse), and **`mutual_pairs` stays `both`** (rooting mixed). (`apply` itself was removed afterwards, in #86.)

The gate was rerun with the new default; see `benchmark/REPORT.md`.

## Robustness by part of the layer (#80)

Which part of the layer makes the backbone ages robust ([#80](https://github.com/naturalis/timegraft/issues/80); `benchmark/results_80/`). Measured on the gate run of #108 by switching back one part at a time, and comparing each setting's perturbed backbones with its own clean one:

- **Noisy TimeTree ages (5a, 5b): the weighted fit (#52) alone.** With precedence instead of the fit, the 90% quantile of the move is 1.775 and 22% of node ages move by more than 1.5. That is legacy's level (1.769, 21%), against 1.492 and 9% for the default. The other five ablations stay within 0.01 of the default.
- **Half the genera dropped (5c, 5d): several parts, the fit the largest.**
  - 5c: switching the fit back loses about 40% of the gain over legacy (1.329 against 1.255, legacy 1.429), in every seed. Anchoring (#51), TimeTree's adjusted times (#108) and re-anchoring (#50) each account for less.
  - 5d: the fit and anchoring each account for about 0.15 of the 0.37 gained, and the adjusted times for about 0.11. These shares are rough, because the stem quantile varies as much between seeds.
- **No effect:** the crown queries of #54 (identical backbones), and the COL identifiers of #48, which are as robust as OTT's or slightly less (5c 1.255 against 1.238).

So the fit, no better than precedence on held-out ages (4a), is the main source of the layer's robustness, and stays.

## Saturation cap (#136)

The saturation factor of the plausibility test (#54) and the barcode cap (#79) was infinite from a mean root-to-tip distance of 0.15 (the plateau) on, so neither check applied to the oldest, most divergent genera ([#136](https://github.com/naturalis/timegraft/issues/136)). It now stays at its value at `saturation_cap` (0.9) of the plateau from there on: -ln(0.1)/0.9 = 2.56, so a crown may be at most 25.6 times the barcode age. Measured on the reference run (`../iberia-reference.tar.gz`), current.

`saturation/compare.py` recomputes the crown age decision of all 1,039 genus subtrees from their provenance (root-to-tip, rate, stem age, TimeTree crown, units and species), which is all the decision depends on; with the infinite factor it reproduces the run for every genus. It then compares candidate forms against the run:

```bash
mkdir -p results/iberia && tar xzf data/iberia/iberia-reference.tar.gz -C results/iberia
PYTHONPATH=src python data/iberia/consistency/saturation/compare.py results/iberia data/iberia/consistency/saturation
```

| Form | Factor beyond the plateau | Crown age or source changes | Upper bound changes |
| --- | --- | --- | --- |
| cap at 0.8 of the plateau | 2.01 | 0 | 41 |
| **cap at 0.9 (adopted)** | 2.56 | 0 | 11 |
| cap at 0.95 | 3.15 | 0 | 2 |
| cap at 0.99 | 4.65 | 0 | 0 |
| smooth ceiling, f M / (f + M - 1), M = 2.56 | 2.56 | 15 | 322 |
| smooth ceiling, M = 4.65 | 4.65 | 14 | 283 |

(`saturation/forms.tsv`.) A cap leaves the factor below it as it was; a smooth ceiling lowers it at every distance and changes 14 or 15 crowns of genera far from the plateau (*Marthasterias*, *Aaptos*, *Sipunculus* and others), which is not what the issue is about. Among the caps no crown changes at all. For each genus at or above 0.9 of the plateau, `compare.py` also finds the largest constant saturation factor at which its crown age or source would change, by running the full decision at factors from 30 down to 0.05; this follows the branch that actually chooses the crown, including whether the barcode cap applies at all. No crown changes at any factor of 1 or more, and the factor is never below 1. The largest such threshold is 0.65 (*Polygordius*, a midpoint of 78.6 Ma already below its barcode bound; at 0.65 the bound reaches the midpoint), the median 0.35. For these genera the crown age therefore does not depend on the saturation factor at all: only an allowance below about 6.5 times the barcode age, that is a smaller `rate_factor`, would move one. Three genera change at no factor: *Gammarus* and *Niphargus* take their crown from the literature table, and the units of *Stephanocyathus* lump species, so the barcode cap does not apply, while its TimeTree crown is too young to be used. A TimeTree verdict can flip without moving the crown: *Proasellus*'s TimeTree crown (190 Ma, 15.6 times its barcode age) becomes implausible below a factor of 1.56, but it is above the stem cap and was never the bound, so its crown stays the midpoint against the stem. The cap at 0.9 is the issue's proposal: over the last tenth of the curve the factor is set more by the plateau chosen than by the data (2.56 at 0.9 of it, 4.65 at 0.99, 6.9 at 0.999), and a genus beyond the plateau shows that the plateau is not its own. It remains a convention: [#83](https://github.com/naturalis/timegraft/issues/83) is to derive the cap from a per-class plateau and its uncertainty (for example, holding the factor flat from the lower confidence limit of the plateau), or record why 0.9 stays.

`saturation/genera.tsv` lists the 101 genera at or above 0.9 of the plateau (41 at or above it; 6 of those have a TimeTree crown: those of *Ephydatia*, *Siphonaria*, *Joeropsis* and *Cepaea* stay plausible, that of *Stephanocyathus* stays too young to be used, and *Gammarus* takes its crown from the literature table), with the allowance before and after, the crown age and its source before and after (all equal), the upper bound before and after, the decision in words, the largest constant factor at which its crown would change, and the crown it would then get. The upper bound changes in 11 genera, which narrows `faith_pd_crown_max` for them:

| Genus | Root-to-tip | Stem (Ma) | Barcode age (Ma) | Crown (Ma, unchanged) | Upper bound before | After |
| --- | --- | --- | --- | --- | --- | --- |
| *Scalibregma* | 0.1668 | 491.29 | 14.51 | 80.09 | 442.16 (stem) | 371.14 (barcodes) |
| *Odostomia* | 0.1644 | 466.35 | 14.30 | 77.47 | 419.72 (stem) | 365.82 (barcodes) |
| *Omalogyra* | 0.1529 | 466.35 | 13.29 | 74.70 | 419.72 (stem) | 340.14 (barcodes) |
| *Pelagia* | 0.1508 | 385.19 | 13.12 | 67.43 | 346.68 (stem) | 335.54 (barcodes) |
| *Ophelina* | 0.1487 | 399.13 | 12.93 | 68.16 | 359.22 (stem) | 330.90 (barcodes) |
| *Thracia* | 0.1465 | 363.14 | 12.74 | 64.52 | 326.83 (stem) | 325.90 (barcodes) |
| *Poecilochaetus* | 0.1457 | 568.23 | 12.67 | 80.50 | 463.46 (barcodes) | 324.15 (barcodes) |
| *Rissoella* | 0.1417 | 466.35 | 12.32 | 71.91 | 377.50 (barcodes) | 315.24 (barcodes) |
| *Polycirrus* | 0.1390 | 568.23 | 12.09 | 78.63 | 341.29 (barcodes) | 309.33 (barcodes) |
| *Polygordius* | 0.1390 | 568.23 | 12.09 | 78.62 | 340.72 (barcodes) | 309.22 (barcodes) |
| *Onchidella* | 0.1352 | 466.35 | 11.76 | 70.25 | 302.14 (barcodes) | 300.80 (barcodes) |

The first six are at or beyond the plateau and were bounded by the stem only; the other five were already bounded by the barcodes, with a factor between 2.56 and 2.68 that the cap lowers slightly.

Not covered: the crown ages over a genus's other plausible roots (`crown_age_min`, `crown_age_max`), which need the genus trees and were not recomputed. They use the same decision, and given the margin above (no crown changes at any saturation factor of 1 or more), are unlikely to change. The issue expects the share of genera at the plateau to be larger at whole-database scale, where insect genera are older and faster-evolving; the plateau per class is [#83](https://github.com/naturalis/timegraft/issues/83).

## Tree sets: the point crown as the centre of the genus draws (#144)

[#144](https://github.com/naturalis/timegraft/issues/144) asks that the point tree remain the centre of the genus draws: on the reference run, the median replicate crown should equal the point crown for every genus. `tree-sets/crown_centre.py` checks this for all 1,039 genus subtrees. It recomputes each crown under the point stem, rate and root from the genus's provenance (which reproduces the point crown to the rounding of the shard), draws it 4,000 times with `genus_crowns` on, and scores the share of draws below the point crown against one half, in sampling standard deviations. A genus clipped at the barcode cap (#79) scores 0 when the point crown lies within its clipped mass.

```bash
mkdir -p results/iberia && tar xzf data/iberia/iberia-reference.tar.gz -C results/iberia
python data/iberia/consistency/tree-sets/crown_centre.py results/iberia/provenance.tsv 4000
```

| `crown_distribution` | Genera drawn | Score beyond 3 sd | Beyond 4 sd | sd of the scores |
| --- | --- | --- | --- | --- |
| `log_uniform` | 1,036 of 1,039 | 3 | 0 | 0.984 |
| `exponential` | 1,036 | 3 | 0 | 0.984 |

The 3 genera not drawn take their crown from the literature table. If every point crown is the median, the scores are standard normal: sd 1, and about 2.8 of 1,036 beyond 3 sd by chance. That is what is found, so no genus departs from the criterion by more than sampling error; the largest score is 3.2 (*Eluma*, a midpoint). Both distributions give the same scores: with the same seeds they transform the same uniform numbers monotonically, around the same median. Current as of #144.

## Calibrated spreads for tree sets (#145)

The spreads of the tree-set draws of #143 and #144 were set by hand. [#145](https://github.com/naturalis/timegraft/issues/145) calibrates them on the reference run (`../iberia-reference.tar.gz`), with the scripts in `calibration/`. The point tree is not touched: these settings only shape the draws.

**Backbone: held-out TimeTree ages** (`calibration/backbone_coverage.py`). For each of 40 random halves of the 387 calibrations (the root always kept), the other half is hidden: those nodes lose their calibration and are interpolated. 40 replicate backbones are drawn from the visible half with `backbone_timetree` and `backbone_interpolation` on. A hidden node's TimeTree age is itself an estimate with the noise its own draw spread says, so its predictive distribution is its age across the replicates, each times exp(N(0, spread)); if the spreads are right, the probability integral transforms of the hidden ages under it are uniform, and 95% (50%) of them fall in the central 95% (50%).

```bash
FACTORS="1.75,1 1,2" PYTHONPATH=src python data/iberia/consistency/calibration/backbone_coverage.py \
    results/iberia/backbone cov.tsv 40 40 2 final
```

(`calibration/backbone_coverage.tsv.gz` holds the result: one line per split, setting and hidden node. `FACTORS` lists pairs of `interval_sigma_factor` and `higher_taxa_sigma_factor`; the grids `full`, `interpolation` and `sigmas` in the script give the other rows below.)

| Settings | Held-out ages in the central 95% of their prediction | in the central 50% | below / above the central 95% |
| --- | --- | --- | --- |
| Before #145 (fit sigmas as draw spreads; interpolation cut at one side) | 92.5% | 52.7% | 1.5% / 6.1% |
| Interpolation cut symmetrically, fit sigmas as before | 87.9% | 47.9% | 7.4% / 4.6% |
| **Adopted**: TimeTree-interval sigmas × 1.75, enclosing taxa × 1 (not 2), interpolation sigma 0.39 | **94.2%** | **54.8%** | 3.6% / 2.3% |
| Same, interpolation sigma 0.5 | 94.6% | 55.5% | 3.5% / 1.9% |

The first row looks better than it is. Cut at one side only (between parent and child), interpolated ages ran 16% young in the median, which pushed the replicates of nodes around them young too and made the spread look right by chance. Cut as far on the other side of the pure-birth position as the nearer bound (in log terms), the median is the point age again, and the true calibration shows: by kind of calibration, at the fit's sigmas,

| Calibration | Held-out ages in the central 95% / 50% of their prediction, fit sigmas | Adopted |
| --- | --- | --- |
| sigma from TimeTree's interval, own taxon | 83.8% / 41.9% | 93.6% / 54.9% |
| sigma from TimeTree's interval, enclosing taxa (×2) | 95.4% / 58.5% | 94.5% / 55.9% |
| single estimate, own taxon | 94.4% / 50.9% | 94.8% / 50.4% |
| single estimate, enclosing taxa (×2) | 100% / 86.4% | 98.6% / 66.0% |

TimeTree's interval treats the studies behind an age as independent, while they often share data and calibrations, so it is too narrow; widening it by 1.75 brings its coverage to nominal (1.5 gave 91.7%, 2 gave 95.5% but 59.8% in the 50% intervals). The fit's factor 2 for ages from enclosing taxa is too wide for the draws; at 1 their coverage is about right, except for single estimates from enclosing taxa, still too wide (21 nodes). A single estimate's sigma of 0.5 fits as it is. The interpolation sigma barely matters once the draws are cut symmetrically (87.5% to 89.8% in the 95% intervals from 0.3 to 0.8 with the old factors), so the 0.39 measured in #16 is kept. What is left is heavy tails: 95% intervals at 94% hold 55% in their 50% intervals, so the predictive distributions are a little too wide in the middle and too narrow at the ends, which a normal spread on the log scale cannot fix. The fit's own sigmas, and so the point backbone, are unchanged. The test calibrates the spread of the draws, not the fit's relative weights (the fit's factor 2 for enclosing taxa guards against an age that belongs to a different node, a bias rather than noise). Used as weights, the calibrated spreads would change the fit's median error on hidden ages (the test of #52, 50 halves) from a factor 1.309 to 1.306, so the fit keeps its sigmas.

**Genus crowns: the shape of the midpoint draws** (`calibration/crown_shape.py`). The 262 genera whose crown is TimeTree's show where an independent age falls between the barcode age L and 0.9 of the stem C, at position p = ln(T / L) / ln(C / L). They are selected: TimeTree's crown is used only below C and no more than `ratio_allowed` times L, so each genus is fitted within its own window (66 windows end below 1). 15 TimeTree crowns lie below their barcode age (p < 0), which no shape with the barcode age as a hard minimum allows; the other 247 are fitted.

| Shape | Parameters | AIC difference | Median of p |
| --- | --- | --- | --- |
| log-uniform (default before) | 0 | 38.2 | 0.5 |
| offset exponential, median at the point crown (**adopted**) | 0 | 13.5 | 0.5 |
| symmetric beta on p (a = b = 1.60) | 1 | 11.1 | 0.5 |
| beta on p (a = 1.83, b = 1.45) | 2 | 0 | 0.57 |

Log-uniform is clearly worst: TimeTree's crowns bunch in the middle of the range. The offset exponential, which keeps the point crown as median and needs no parameter, is 24.7 AIC units better and is the new default. A symmetric beta is 2.4 units better again at the cost of a parameter; the free beta best of all, but its median lies above the log midpoint (p = 0.57), which would say the point crown itself is a little young for these genera. That is a question for the point estimate (the midpoint of #54 and #79), not for the draws, and these genera, which TimeTree dates, need not be like the three quarters it does not.

**TimeTree crowns and the shared rate.** TimeTree gives no interval for a genus crown, so `timetree_crown_sigma` is set to 0.4, the median draw spread of the 49 backbone calibrations younger than 30 Myr under the adopted settings (it was 0.5). The shared rate's range (`rate_range`) is set from the literature: log-uniform between 1 / 1.9 and 1.9 times 0.0115, that is 0.0061 to 0.0219 substitutions per site per lineage per Myr, which spans the published arthropod COI rates (0.006 in cave beetles to 0.0177 in tenebrionid beetles; 0.007 in snapping shrimp split by the Isthmus of Panama; compiled in Marshall et al. 2012, BMC Evolutionary Biology 12: 177, Table 5) and the 95% interval of 0.006 to 0.0188 those authors put on 0.0115.

With the adopted settings, the backbone spreads in `docs/technical/provenance.md` (tree sets) are remeasured.

**Not done here**: calibration groups drawn from BOLD (#83), widening the interpolation spread per phylum (#158), and whether the barcode lower bound of each crown should be a floor for the backbone draws, which waits for PD across a tree set (#146). Current as of #145.

## Tree sets: diversity across a tree set (#146)

`tree-sets/diversity.py` rebuilds the reference run as a tree set in memory (replicate backbones, redrawn genus subtrees, grafted, placements replayed) for one configuration of sources at a time, and computes Faith's PD on every replicate for the three PD designs of the gate (100 samples each). `tree-sets/summarise.py` turns its outputs into the tables of the [results page](../../../docs/science/results/2026-12-tree-set-diversity.md). The per-replicate values of the 50 replicates of each configuration are in `tree-sets/results/` (`<configuration>.tsv.gz`: `config`, `replicate`, `design`, `sample`, `faith_pd`; lines with `design` = `stems` give the genera whose stem is younger than their crown's lower bound allows).

```bash
for c in backbone_timetree backbone_interpolation backbone_polytomies genus_crowns genus_rate placement_stems \
         backbone backbone_floor polytomies_floor all all_floor; do
    PYTHONPATH=src python data/iberia/consistency/tree-sets/diversity.py results/iberia out/$c.tsv.gz $c 50 2
done
PYTHONPATH=src python data/iberia/consistency/tree-sets/diversity.py results/iberia out/point.tsv.gz point
python data/iberia/consistency/tree-sets/summarise.py out
```

About 5 seconds per replicate on one core. The archive predates #144, so genus roots are not drawn; it lacks the screened representatives of the point placement, so a unit on its genus's stem is replayed on the stem of its genus's subtree units, which reproduces the point tree for all but 56 of the 1,774 placed units. Current as of #146.
