# Gate 1b: revised methodological freeze for COI

Declared on 25 December 2026 for [#257](https://github.com/naturalis/timegraft/issues/257), before any comparison of the options it judges was run. The options were written the same day ([#259](https://github.com/naturalis/timegraft/pull/259), [#260](https://github.com/naturalis/timegraft/pull/260)) and had then only been tried on made-up data. This text was revised on 25 December after the review of [#258](https://github.com/naturalis/timegraft/pull/258), with the same knowledge. It follows the decision of Rutger Vos of the same day. The judgement goes in `REPORT.md` next to this file.

## What the gate decides

Whether these two options become defaults for COI, each on its own:

- **[#199](https://github.com/naturalis/timegraft/issues/199)**, `backbone_build.polytomies.taxonomy`: genera hanging from an unresolved backbone node are grouped by the Open Tree taxonomy. Values: `off` (frozen), `family`, `family_order` and `all_ranks` (every named rank between genus and the node, so tribes and subfamilies as well).
- **[#151](https://github.com/naturalis/timegraft/issues/151)**, graft units: a genus is split where at least one published phylogeny in the synthesis separates its species. It is never split on taxonomy alone.

The first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) finishes on the settings of [Gate 1](../gate-1/GATE.md) and is the reference. Neither it nor the tag `gate-1` changes, whatever this gate decides.

## Amendment of 28 December 2026: calibration first

**Draft for review, revised on 29 December 2026.** Rutger Vos chose on 28 December 2026 to settle how TimeTree ages are used before this gate is run. **Known then:** no arm had been built, collected or scored, and no cohort drawn. The counts below were known, as were the labels of the node check in the BOLD build.

This gate starts after the [calibration gate](../gate-calibration/GATE.md) has reported. If that gate adopts a new use of TimeTree ages, the following replaces the text below wherever the two differ. If it adopts nothing, this gate waits. Should Rutger Vos decide to run it on `report` all the same, it runs as first declared, and its result is a limited baseline for research. It is then no evidence that the calibration is valid.

| Part | With an adopted calibration |
| --- | --- |
| Reference arm | A new arm **K0**: the settings of A0 with the adopted calibration. A1 to A3, B and C differ from K0 only in the two options, and "A0" reads as "K0" in rules 2 to 7, in the known-answer tests, in the cohorts and in what is reported |
| Rule 1 | Unchanged. A0 is still built, and must equal the Gate 1 tree set byte for byte. It shows that the code did not change the frozen method |
| Rule 2, *centred* | The check of the backbone is on nodes with an exact calibration, as in the calibration gate |
| Rule 3, release gate | The metrics as redefined under "Release gate" below. The thresholds of the first version are still scored in full against `legacy`, for A0 as a check and for the other arms as a diagnostic |
| Rule 4, held-out ages | Only source events whose relation to the node is exact by the calibration gate. The event is withheld from every node, bound and crown that uses it. Bounds are not held-out truths. How often they are broken is reported |
| Rule 5, known-answer test of #199 | The uncollapsed and the collapsed backbones are both dated with the adopted calibration. Relations are computed again for every topology |
| Rule 6, calibration trees | Clade recovery and age error are judged apart, as under "Calibration trees" below |
| Rule 8 and *On passing* | The candidate contains the adopted calibration |
| Outcomes | Where the table says that the settings of `gate-1` stay, read: the settings of `gate-1` with the adopted calibration. This is then the candidate, and has to pass rule 8. If it fails rule 8, the settings of `gate-1` stay |

**Least numbers.** A cohort of held-out ages or of residuals needs 30 source events, and a cohort of targets 20. An empty or smaller cohort is inconclusive. That is not a pass, and it is not pooled with another cohort to reach the number. Rutger Vos then decides, with the reasons and a date in `REPORT.md`, before anything is scored on the test trees.

### Release gate (rule 3, amended)

Several metrics compare with `legacy` in ways that the [calibration principle](../../../docs/science/calibration-principle.md) rules out, since `legacy` calibrates nodes with ages of other events. For the arms with the adopted calibration they are replaced as follows.

| Metric | Compared with | Pass |
| --- | --- | --- |
| 2a | K0, on events used in the same relation in both | *Direct:* the share of exact events more than a factor 1.5 from the fitted age is at most 1 percentage point above K0. *Bounds:* the share broken by more than their uncertainty, counted on the forbidden side only, is at most 1 percentage point above K0 |
| 2b | K0, on the same events | The root mean square of the residuals over their uncertainty is at most 1.05 times that of K0, for exact events and for bounds each. A bound on its allowed side has residual zero |
| 4a, 4b | K0, on events that are exact in both | The median and the 90% quantile of the error factor are within 2% of K0. The same 50 random halves are drawn, by source event, and an event is withheld everywhere |
| 5a, 5c, 5d, 5e, 5f | K0 | The 90% quantile of the factor by which ages move is at most 1.05 times that of K0 |
| 5b | K0 | The share of ages that move by more than a factor 1.5 is at most 1 percentage point above K0 |
| 6c, 6e, 6f | K0 | The rank correlation is at most 0.01 below K0, in every design |
| 1g, 1o | K0 | 1g: the share of genera whose stem age moves by more than 10% because of the injected errors is at most 1 percentage point above K0. 1o: at most 0.01 below K0, in every design |
| 3a, 3b, 3c | K0 for 3b | Counted over crowns without an exact relation, since an exact age is not an error because the barcodes disagree. 3a and 3c stay at 0, and 3b is not above K0. Crowns with an exact relation that would have counted are listed |
| 6a | K0 | At least 0.90 in each design, as before |
| 6b | K0 | At least 0.95 traced to a cause, as before. A relation that changed with the topology is a cause, if it is recorded |
| 1a to 1f, 1h to 1l, 1n, 2c, 7b to 7e, 8a, 8b | as declared | Unchanged. They test known errors, structure, operations and rooting, and use no age of another event as truth |

- Metrics 0 and 7a are reports since the amendment of Gate 1, and stay so.
- K0 passes a comparison with itself by definition, so that is no evidence for the calibration. That evidence comes from the calibration gate. K0 does have to meet every absolute threshold in this table. If it does not, the gate stops until the cause is known.
- Stability relative to K0 is kept as a guard here, 6e included. All arms use the same definition of correspondence, so a loss of stability comes from the option that is tested. It is no measure of accuracy.
- Relations are computed again for each arm and each topology, by the complete comparison of the calibration gate. An event with another relation in the arm than in K0 is outside the common cohort of 2a, 2b, 4a and 4b. The number of these is reported with the cohort.

### Calibration trees (rule 6, amended)

The targets are drawn as declared below, from K0. A target is *recovered* in an arm when the common ancestor of its BINs holds none of the other shared BINs of that tree. The age of a common ancestor that is another clade is not an age of the target, so it does not decide.

- **Pass, clades:** the arm recovers at least as many targets as K0, over all trees together. Of the targets that K0 recovers, at least 95% are still recovered. A target therefore cannot drop out of the age test unseen.
- **Pass, ages:** over the targets that both recover, compared target by target, the median error factor is at most 1.05 times that of K0.
- **Pass, changed ages:** the same over those of them whose age differs from that in K0. With fewer than 20 this part is inconclusive, as declared below.
- **Reported:** the error over all targets as first declared, recovered or not, and the targets gained and lost, per tree.

The starting cache stays the one pinned below, next to the topology pinned by the calibration gate. New answers are added to it and none is replaced, as before.

## Known when declaring

Counts on the archived Iberian reference run (`data/iberia/iberia-reference.tar.gz`, 1,186 genera, 23,150 BINs), made without either option:

- 518 genera with 11,429 BINs hang directly from an unresolved node. `family` would group 34 of them (623 BINs), and `family_order` 45 (811 BINs). 341 (8,467 BINs) hang from a node whose genera are all of one family.
- 149 genera (3,769 BINs) are not a node of the synthesis. 359 BINs in 58 of them have a species outside the place where the genus is grafted.
- The six COI calibration trees in the repository (cand02, cand10, cand17, cand43, cand46 and cand49) hold five genera with two or more species that are not one clade. They cannot validate #151 on their own, hence the known-answer test of rule 5.

No age, tree or score with either option on has been seen.

## Arms and pinned evidence

| Arm | #199 | #151 |
| --- | --- | --- |
| A0 | `off` | off |
| A1, A2, A3 | `family`, `family_order`, `all_ranks` | off |
| B | `off` | on |
| C | the value chosen by rule 7 | on |

They are run on the Iberian reference data (R = 100, every source on) and on the calibration groups of [#83](https://github.com/naturalis/timegraft/issues/83). Boletales is run for A0 to A3 and reported only. If no value of #199 passes, C is not run.

All arms share the following, and `REPORT.md` gives the checksum of each file:

- **Code, records and configuration:** one commit, the Iberian records of Gate 1, and configurations that differ only in the two options.
- **Seeds:** `replicates.seed` as frozen at Gate 1; seeds 1 to 10 for the test of #199 and 1 to 5 for that of #151.
- **Answers of TimeTree and ChecklistBank:** the starting cache is the one the Gate 1 tree sets started from (SHA-256 `a5a045c2b061fc58ec26464706c56fa3a3acd3726ca5dd8d7f0132c43c35b556`). What the arms and the tests need beyond it is asked once and added. No existing answer is replaced. The cache is then locked, and everything that is judged runs from it without network access.
- **Cohorts:** the held-out ages of rule 4, the targets of rule 6 and the genera and pairs of rule 5 are written to files and committed before any arm is scored on them.

## What is reported for every arm

These effects are described and do not decide by themselves:

- **Topology:** clades shared with A0, genera and BINs that moved, new nodes and graft units.
- **Divergence times:** ratio to A0 of stem and crown ages per genus, by class and by source of the age.
- **Placement:** BINs whose neighbour, attachment or age changes, and BINs set aside by screening.
- **Phylogenetic diversity:** Faith's PD, UniFrac and PhyloSor with intervals, on the Iberian samples and on random samples per class.
- The flag rates of the quality report ([#153](https://github.com/naturalis/timegraft/issues/153)), run time, memory and storage.

## Rules for adoption

An option is a candidate default when it meets every rule that applies to it. Rules 2 to 4 and 6 are applied to each of the arms A1 to A3, B and C on its own. That A0 passes them, or passed them at Gate 1, waives nothing.

| # | Rule | Pass |
| --- | --- | --- |
| 1 | Off means unchanged | A0 gives the same files as the tree set retained from Gate 1 itself (frozen code `2e98b4c`), byte for byte, for the point tree and the replicates. Only the columns that record run times are left out |
| 2 | Sound tree sets | all points under "Sound tree sets" below |
| 3 | Release gate, version 3 | each of the 39 *must* metrics that passed at Gate 1 passes again |
| 4 | Calibrated uncertainty | held-out TimeTree ages within the central 95% in 85% to 98% of cases, on the Iberian backbone and on the calibration groups pooled. Judged on the nodes the arm shares with A0 and on all nodes of the arm, and both must pass |
| 5 | Known-answer tests | as defined below, for #199 per value and for #151 |
| 6 | Calibration trees | as defined below |
| 7 | Which value of #199 | the widest value that meets rules 1 to 6, in the order `family`, `family_order`, `all_ranks` |
| 8 | A complete BOLD build | the candidate settings build all of BOLD, point tree and replicates, within the 14 days on one node of Gate 1 metric 5. The build meets the first three points of "Sound tree sets". A failed or partial build cannot supply a default |

### Sound tree sets (rule 2)

These carry metrics 2a to 2c of Gate 1 over to the arms.

- **Complete:** all replicate parts, draw tables and diversity tables are written, and the point tree and every replicate assemble.
- **Every BIN once:** each BIN of the filtered records is accounted for exactly once, by the quality report ([#153](https://github.com/naturalis/timegraft/issues/153)) with the same categories as for A0. Every replicate has exactly the tips of `grafted.tre`, and `timegraft.tre` has these and the placed BINs. A BIN that is in a tree of A0 and in none of the arm is listed with its cause and counts as a failure, unless the arm set it aside by a rule of screening that A0 has too.
- **Dated:** no branch is negative, and every tree is ultrametric.
- **Reproducible:** a second run with the same seeds and the locked cache gives byte-identical `replicates/` outputs.
- **Centred:** with every source off, each replicate is byte-identical to `grafted.tre` and each diversity interval collapses to the point value. With every source on, the crowns pass the check of Gate 1 metric 2c (ii) (sd of the scores between 0.9 and 1.1, none beyond 4), and the median over backbone nodes of the median replicate age over the point age is between 0.95 and 1.05.
- **Topology as intended:** for #199, every clade of A0's backbone is in that of the arm. For #151, every BIN that enters grafting is in exactly one graft unit, and every genus that is not divided is one clade. For C, both hold, the first against B.

### The known-answer tests (rule 5)

**#199, collapsed nodes.** On the Iberian backbone of A0, a random fifth of the resolved internal nodes below the root that at least one published phylogeny supports is collapsed into their parents, with ten seeds. The tree is then dated again, from the locked cache, without the option and with each value.

- Pass: the median absolute log error of the stem ages of the affected genera, against the uncollapsed backbone, is lower with the option in at least 8 of the 10 seeds.
- Pass: of the nodes the option creates at a node where something was collapsed, at least 90% are compatible with the uncollapsed backbone, pooled over seeds. Compatible means that no clade of that backbone overlaps the new one in part.
- Reported, per value: how many of the collapsed clades are recovered exactly, out of all collapsed and out of those that are a taxon at a rank the value uses; how many clades are created that the uncollapsed backbone contradicts; and how many affected genera get a new parent.
- Nodes that the option creates where the synthesis itself has no resolution cannot be verified. They are counted separately and are in neither percentage.

*Which nodes are tested* (added on 25 December 2026 after the review of [#261](https://github.com/naturalis/timegraft/pull/261), before any backbone of this test was built or scored on real data). A collapsed clade can fall to a node that was unresolved already, so the place of a new node does not tell the two apart. The backbone is therefore also built from the intact synthesis with each value, as a control.

- A new node whose genera are also joined by the option in the control resolves a polytomy of the synthesis itself. It is not verifiable, also where a collapsed clade fell to that same polytomy.
- Every other new node exists because something was collapsed, since that is the only difference from the control. It is tested against every clade of the uncollapsed backbone, also where it holds only part of a collapsed clade, or that and genera from elsewhere. How many of these hang from a node that no collapsed clade fell to is reported.
- A drawn clade that is still in the collapsed backbone without the option was not taken away. It is left out of the collapsed clades and its genera out of the affected ones, and its number is reported. This happens because a genus that the synthesis does not hold is attached to one of its nodes, and moves when that node is removed. Another node can then have the same genera. In the topologies of the ten draws on the archived Iberian data it is 0 to 2 of 113 clades per seed, and 1 to 9 other clades differ. These other differences are reported per seed as well.
- The test is inconclusive with fewer than ten seeds, with a seed in which no genus has another stem to recover, or if no node is tested.

**#151, two genera under one name.** Each of 50 pairs of genera is presented as one genus, with five seeds.

- *Eligible genera:* each is a node of the synthesis, with at least two BINs and at least one sampled species in the synthesis.
- *Eligible pairs:* the two do not form one clade among the genera of the run. The smallest clade of the synthesis that holds the sampled species of both also holds a species of a third genus of the run, and a node supported by at least one published phylogeny holds all placed species of one of the two and a species of a third genus, and none of the other. Sister genera, which could rightly be one genus, are therefore no positives.
- *Evidence* (made explicit on 25 December 2026 after the review of [#261](https://github.com/naturalis/timegraft/pull/261), before any pair was scored): the supported node is checked against the places of all sampled species of both genera, so a single stray species of the other genus inside it rules it out. The species of a third genus has to be a species in the synthesis. A genus that the synthesis has as a tip without species is not enough for a positive, but it does keep a pair from being a control.
- *Draw:* 25 pairs within one family, and 25 within one order but of different families, since distant pairs would be too easy. A genus is in one pair at most per seed. If one kind runs short, the other fills up. With fewer than 30 pairs in a seed the test is inconclusive, and #151 is not adopted on it.
- *Negative controls:* up to 50 other pairs whose sampled species do form one clade among the genera of the run. They are merged in the same way, and the right answer is one graft unit.
- *How they are merged:* in a copy of the records and of the taxonomy, both genera are replaced by one genus with a neutral name and a new identifier, and their species get neutral names in random order. The species keep their identifiers, which tie them to the synthesis, so that the published evidence is what it was. The original genus of each BIN is written to a separate file that only the scoring reads. Re-anchoring and the look-up of names in ChecklistBank are off in this test, in all its runs, since they would test the resolution of names.

Each original genus is matched to one graft unit, one to one, so that the number of shared BINs is largest. A BIN is *recovered* when it is in the graft unit matched to its genus and at least 95% of the BINs of that unit are of that genus. Too many units and too few therefore both count against the option.

- Pass: at least 95% of all BINs of the pairs are recovered, pooled over seeds. A BIN that is missing from the graft units counts as not recovered.
- Pass: no negative control is divided, and neither is any genus outside the pairs that is a node of the synthesis.
- Pass: the median absolute log error of the stem ages of the BINs of the pairs, against the run with the true names, is lower with the option than without in every seed.
- A BIN whose graft unit has no place in the backbone counts as not recovered, and as further from the truth than any age. With fewer than five seeds the test is inconclusive.
- Reported: recovery by kind of pair, and separately for BINs assigned by their species and by their nearest neighbour.

**How both tests are run** (added on 25 December 2026 after the review of [#261](https://github.com/naturalis/timegraft/pull/261)). `runs/run_known.py` keeps three stages apart. *Prepare* draws the cases. *Collect* lets TimeTree and ChecklistBank answer what the cache lacks, scores nothing, and its backbones are never judged. *Judge* builds every backbone again from the locked cache, where a missing answer stops the run, and only then scores. It refuses to start unless the cases and the checksum of the cache are committed under `pinned/` and the code is that with which the cases were drawn.

### The calibration trees (rule 6)

The targets are fixed before any arm is scored. They come from the six COI calibration trees in the repository (cand02, cand10, cand17, cand43, cand46 and cand49), each compared with the run of its own calibration group. The shared species of a tree are those with a BIN in `grafted.tre` of A0 for that group, with one BIN per species. Each dated internal node of the calibration tree, pruned to them, is one target: the set of BINs below it. In every arm its age is that of the most recent common ancestor of the same BINs, so each target has an age in each arm and none can drop out when a clade changes. If a BIN of a target is missing from an arm, rule 2 has failed.

- Pass: the median error factor over **all** targets is at most 1.05 times that of A0.
- Pass: the same over the targets whose age differs from that in A0, compared target by target. With fewer than 20 of them this part is **inconclusive, which is not a pass**. Rutger Vos then decides, and the decision and its reasons are written in `REPORT.md` with a date before anything is scored on the test trees.
- Pass: the arm recovers at least as many calibration clades as A0. A clade is recovered when the common ancestor of its BINs holds none of the other shared BINs of that tree.
- Reported: the number of targets, of changed targets, and of clades gained and lost, per tree.

### The release gate with divided genera (rule 3)

Added on 25 December 2026 after the review of [#260](https://github.com/naturalis/timegraft/pull/260), before any arm was built or scored. Only counts of divided genera on the Iberian records were known. The metrics and thresholds of the release gate stay as they are. This section fixes what a "genus" in them is when the default arm divides genera, since pairing by name would compare one part with the whole genus and leave the other parts out.

**Three levels.** The *biological genus* is the name before any division. Its *graft units* are the parts it has in one run, and a genus that is not divided is one graft unit. The *BINs* of each graft unit are those in `units/representatives.tsv`. Graft units of two runs correspond where they share a BIN, and a whole genus corresponds to all graft units of that name. `evaluate.py` writes the correspondence to `graft_unit_pairs.tsv` and `graft_unit_bins.tsv`.

**Two rules.** A metric that counts genera counts biological genera, and a divided genus is as its worst part. A metric over a distribution of ages takes every graft unit as one item, since each has a stem, a place and a crown of its own.

| Metrics | With divided genera |
| --- | --- |
| 0 | Unchanged. The full run of legacy and the legacy arm have whole genera, and the evaluation refuses them otherwise |
| 1a | The company of the genus is taken at the smallest clade with all its BINs and one of another genus. Other parts of the genus are no company |
| 1b, 1c, 1h, 1k | An injected genus counts as flagged only if all its parts are, and as having two checks if any part has |
| 1d, 1i, 1l | A genus is back in its own class only if every part is in the backbone, in company of that class only. Other parts of the genus are no company |
| 1e | A genus counts once, if any of its parts is flagged |
| 1f, 1j, 1m | The largest factor over all corresponding graft units of the run with and without the error. A part that only one of the two backbones has counts as outside every threshold, also where the genus has lost all its parts |
| 1g | A genus counts once, if the stem of any part moved. A part that only one backbone has counts as moved, also where the genus has lost all its parts. A divided genus is left out only if neither backbone has any part of it |
| 1n | The largest factor over the parts, where both runs divide the genus in the same way. Otherwise the ages compared are those of the most recent common ancestor, in `grafted.tre` of each run, of all BINs of the genus in both trees, as for G2.3 below |
| 2a to 2c, 4a, 4b | Unchanged: they are about nodes of one backbone at a time |
| 3a to 3d, 8a, 8c | A genus counts once, if any of its parts has the property |
| 5a to 5f | Unchanged: both backbones of a comparison have the same graft units, which the evaluation checks. Every graft unit is one item |
| 6a, 1o, 6e, 6f | Samples are drawn by biological genus, so they are the samples drawn without the option |
| 6b | Every part is compared with the whole genus of legacy and is a stem of its own. A clade with all parts of a genus matches one with the genus. A clade with only some of them matches none, and that is recorded as the cause `divided`. A part that only one of the two backbones has counts as a changed stem that is not traced, also where the genus has lost all its parts |
| 6c | Samples are of biological genera. In the default arm a genus stands for all its parts |
| 7a to 7f | Unchanged |
| 8b | Unchanged: it counts BINs |

**The experiments.** The legacy arm gets the same BINs with the names of the whole genera, and their records have to equal `units/filtered_by_genus.tsv`. The genera with an injected error, and those that are dropped, are drawn by biological genus, once for all arms (see below). A dropped genus loses all its parts. An injected error is one of the taxonomy, which the division reads too. So the genera are divided and screened again for each injected taxonomy, and the results are compared through the BINs.

**Refused.** The evaluation stops if the tables of graft units, their members and the representatives disagree, if a backbone or a downstream run was not made from the units it is paired with, or if an injected run was not divided again.

**One set of cases, one locked cache** (added on 26 December 2026 after the review of [#262](https://github.com/naturalis/timegraft/pull/262), before any arm was built or scored; metrics and thresholds are unchanged). A genus that is one tip in one arm and several in another can differ in whether an error can be injected in it, and equal names do not show that two runs divided a genus in the same way. Therefore:

- *The cases are those of A0.* The genera with an injected error, the taxa they are merged into and the genera that are dropped are drawn once, from the backbone of A0, and used in every arm. Their checksums are committed as `pinned/release_gate.json` before any arm is judged. The script refuses to draw from a table with graft units.
- *Every result says what it was made from.* Next to each build, screening, division and downstream run, `inputs.json` has the checksums of the units, taxonomy, synthesis, cache and configuration it read, the command, the code, and the files it wrote. The evaluation computes from the benchmark itself what each should have been made from, and stops at the first that differs, whatever the names and numbers of the graft units. This also applies when the full run divided no genus but the option was on. The subsets are compared BIN by BIN with the genera that their seed draws.
- *Collecting and judging are separate*, as for the known-answer tests. Any run of an arm without `judged` may ask TimeTree and ChecklistBank, and only collects answers. For A0, which has no configuration of its own, this is said with `collect`. Its figures go to `metrics_not_judged.tsv`, and its decision says that it is not one.
- *A judged run* (`run_experiments.sh ... judged`) starts in a new folder. It refuses to start unless the checksum of the cache and the cases are committed under `pinned/`, the cache holds every answer of the starting cache unchanged, the code is committed, and the full run of the arm is itself a judged one. Every step then runs without network access, and a missing answer stops it. The only other caches are the perturbed ones of metrics 5 and 6, which the evaluation derives again from the locked cache.

- *The full run of the arm* is made by `provenance.py full` in a new checkout, from a copy of the locked cache and without network access. It records what the run started from, its command, code and configuration, and the checksums of all it left, with its time and memory. That the cache is the locked one at the end is not enough, as a run that collected the last answers ends with it too. The full run of legacy and the result of the test suite are bound as they are when the judged run is opened.
- *A verdict does not outlive its evidence.* `evaluate.py` removes the verdict of an earlier call before it checks anything, and writes `judged.json` last. Only version 3 of the release gate can judge an arm.

Rule 3 is judged only on runs for which `evaluate.py` writes `"judged": true` in `judged.json`, for A0 as for the other arms.

## Outcomes

| #199 | #151 | C | Candidate for release |
| --- | --- | --- | --- |
| a value passes | passes | passes | C |
| a value passes | passes | fails | none: the settings of `gate-1` stay. Neither option is adopted until the cause is found and a dated amendment has been reviewed |
| a value passes | fails | not judged | that value of #199 alone |
| no value passes | passes | not run | B |
| no value passes | fails | not run | none: the settings of `gate-1` stay |

If the candidate fails rule 8, the settings of `gate-1` stay as well. A failed rule leaves its option off, and the result is recorded.

## The independent test trees

They play no part in the choice. No arm is scored on a tree whose set is `test` in `data/validation/split.tsv` before `REPORT.md` names the release candidate and that commit is on `main`. The test set is then scored once, for the first BOLD build and the revised one together, by the metrics of Gate 2 as [Gate 1](../gate-1/GATE.md) fixed them. Gate 2 is judged on the release candidate, with its own consequences for a failure. The other build is reported next to it, and never takes its place because it scored better.

**Metric G2.3 with divided genera.** G2.3 compares the subtree of a genus with random trees at the same crown. A divided genus has no single subtree, so its mapping is fixed here, before any test tree is scored, and is the same for both builds:

- *The genus* is the genus name of the records before any division (`units/filtered_by_genus.tsv` where the option was on, `units/filtered.tsv` otherwise).
- *The tree compared* is the tree that `grafted.tre` induces on all BINs of that name, wherever they are, pruned to the shared species. No divided genus is left out.
- *The crown* is the most recent common ancestor of all those BINs in `grafted.tre`. B1 and B2 are made for all those BINs at that crown and pruned in the same way.
- For a genus that is not divided this is the genus subtree and its crown, as in Gate 1. Eligibility, the quartet distance, the sign test and all thresholds are unchanged.

## On passing

1. The candidate settings become defaults, with entries in the constants register and the documentation.
2. The commit is tagged (annotated, naming this file and `REPORT.md`), and the first public BOLD release is built from that tag.
3. If there is no candidate, the first build remains the candidate for release.

Changes to this file after its merge are dated and say what was known at the time.
