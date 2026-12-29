# Calibration gate: how TimeTree ages are used

**Draft for review, 28 December 2026, revised on 29 December after the review of [#281](https://github.com/naturalis/timegraft/pull/281) and the clarification of the principle by Rutger Vos there.** It is declared once Rutger Vos has approved it and it is on `main`. Until then nothing here is decided except the principle and the order. Changes after that are dated and say what was known at the time.

The [calibration principle](../../../docs/science/calibration-principle.md) (Rutger Vos, 27 December 2026) says what a TimeTree age may be used for. On 28 December he chose to settle its implementation before [Gate 1b](../gate-1b/GATE.md) is run. On 29 December he made clear that two nodes correspond only if their complete memberships agree, and that TimeTree's topology is therefore a requirement of the plan. This file fixes how the implementation is judged, before it is written. The judgement goes in `REPORT.md` next to this file.

## What the gate decides

Whether a new mode of the node check, `ages.node_check.mode: principle`, becomes the default, for the backbone alone or for the backbone and the crown ages of genera.

**The principle is not on trial.** If the implementation fails, it is not adopted until its cause is found and mended. A failure is no evidence for `report`, which uses the ages of other events directly.

The first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) and the tag `gate-1` do not change, whatever comes out.

## Known when declaring

- **Labels of the present check.** In the BOLD build 1,831 of 11,372 answers are `match`, 4,614 `probed_outside`, 3,469 `wider`, 202 `narrower`, 1,121 `overlap` or `mismatch` and 135 `unchecked`. The same counts for Iberia are on the page of the principle.
- **Stability of the older modes** ([#204](../../iberia/consistency/benchmark/results_204/README.md)). None passed its criterion. The median node age hardly changed between them (106 to 109 Ma). Bounds did not always settle, and one in use was broken by a factor of 3.4 in a build with noisy ages.
- **Disagreement with the 2015 TimeTree of Life** ([#118](https://github.com/naturalis/timegraft/issues/118)). It held 29% of the Iberian genera in a usable way. Of the 300 backbone nodes it could be compared with, 170 matched and 130 conflicted.
- **A sketch of the comparison** (29 December 2026). The definitions under "Relations" below were tried on made-up trees of ten taxa, with some nodes collapsed and in 60% of cases one taxon moved. The efficient way of comparing given there agreed with plain comparison of sets in every case. With every taxon in both trees, no relation was wrong. With taxa missing from the common universe, some relations that hold on the shared taxa did not hold for the full clades. No method can see this from the shared taxa, so it is stated with every result.
- No age, tree or score under the rules below has been seen for real data.

## The source topology

The comparison below needs the topology that TimeTree's ages belong to. Without it this gate does not start. A sampled approximation, with questions to the API about a few taxa, is not used in the meantime.

**What is needed from TimeTree:**

- the current topology that the API answers from, in a form a program can read, with its version and date;
- the complete membership of every node, also for taxa that are not in a run of timegraft, and enough of the tree outside the groups of interest to serve as outgroup;
- stable identifiers for nodes and for taxa, the same as in the API answers;
- for each node its age, adjusted age, confidence interval and number of studies, where available;
- the root, and which nodes are unresolved.

The TimeTree of Life of 2015 is not a substitute. It may serve to test software, is then named as such, and enters no result that is judged.

**What is pinned** in `pinned/topology.json`, before anything is judged: version, date, provenance and checksum of the topology and of the Open Tree release, the root of each, and the table that maps taxa. The topology itself is committed only if TimeTree allows it. If it does not, the checksum and the way to obtain it are.

**The mapping of taxa** between the trees is one to one, by stable identifier. Every taxon of either tree gets one state:

- *mapped:* one taxon in each tree, unambiguously;
- *ambiguous:* homonyms, merged or split names, several candidates, a subspecies against its species, or a taxon of higher rank that stands for others;
- *absent* from the other tree.

Only mapped taxa enter the comparison. The others are missing information. They are never counted as inside or outside a clade, and their numbers are given per node.

**Ages and nodes.** Every age that is used is tied to a node id in the pinned topology. An API answer whose node id is not there, or whose version differs, is not used.

## The standard of evidence

A node of a rooted tree divides all taxa in two: its descendants (the ingroup) and all others (the outgroup). Two nodes correspond when they make the same division. This is established by comparing complete memberships, never by trying some taxa.

### Relations

*U* is the common universe: all mapped taxa of the two source trees, not only those in the run. For a node *v* of the target topology, *O* is its ingroup within *U*. For a node *t* of TimeTree, *T* is its ingroup within *U*. The target topology of the backbone is the Open Tree synthesis.

| Relation | Condition | Use |
| --- | --- | --- |
| **Exact** | *O* = *T*, and both nodes are identifiable | Direct calibration of *v* |
| **Upper** | *O* is a proper subset of *T*, and *t* fits in the target topology | *v* is no older than *t* |
| **Lower** | *T* is a proper subset of *O*, and *t* fits in the target topology | *v* is no younger than *t* |
| **Incompatible** | each has a taxon that the other lacks, or *t* does not fit in the target topology | Not used |
| **Unidentifiable** | *O* = *T*, but missing taxa leave another correspondence open | Not used |

- **One shared taxon on the wrong side is enough** to rule out *exact*. There is no tolerance, no least number of taxa that makes up for it, and no score.
- **_t_ fits** when it crosses no clade of the target topology within *U*. It crosses a clade when each has a taxon that the other lacks and they also share one. For example, if *t* holds *A* and *C* but not *B* and *D*, it crosses both (*A*,*B*) and (*C*,*D*) in ((*A*,*B*),(*C*,*D*)). Its place among the ancestors and descendants of any node is then undefined, so it gives no bound, also where one set happens to lie within the other.
- **A node is identifiable** when no other node of its tree has the same ingroup within *U*, and each of its children holds a mapped taxon. If the parent of *v* adds only taxa that are not mapped, *T* could belong to either. If a child clade at a polytomy has no mapped taxon, it could lie inside or outside *t*.
- **Equality holds on _U_.** It is evidence about the taxa that both trees hold. Each exact relation is reported with the size of *O*, and with the numbers of absent and ambiguous taxa in both clades. It is not presented as proof for the full clades.

**What follows from these definitions.** In a resolved part of the target topology, an event that fits is one of its clades. Bounds arise at polytomies, and where the node of the synthesis is not in the tree of the run. An answer to a question about *v* may be exact at an ancestor of *v*, and is then used there.

### How it is computed

- For every *t*, the most recent common ancestor *m* of *T* in the target topology is found. Since *m* holds all of *T*, the sets are equal exactly when the numbers of mapped taxa are. If they are not, *t* fits exactly when *T* is made up of whole child clades of *m*, which counting shows as well.
- This compares every mapped taxon and needs no pairwise comparison of sets. Hashes or signatures may speed up a search for candidates, but each relation in use is confirmed by the count or by the sets themselves.
- Relations are computed again whenever the target topology changes: for each arm, each replicate and each set of graft units.
- A clade that a replicate adds by resolving a polytomy at random is no evidence. An event that crosses only such clades keeps its relations to the nodes of the synthesis, and gets none to the clades it crosses.

**Coverage** is reported for Iberia, the calibration groups and BOLD: nodes per relation, by class and by age, the share of taxa mapped, and the reasons why nodes were unidentifiable.

## How the ages are fitted

**One source event has one age.** An event is a node *t* of TimeTree. All events with a relation to the tree take part, not only those that a query returned. Each event gets one unknown age τ in the fit, and one term that measures how far τ is from TimeTree's age, in units of its uncertainty, with the present down-weighting of outliers (Huber). However many queries return *t*, and however many nodes it bears on, there is one term.

**Relations are order, not extra data:**

- *Exact:* τ is the age of *v*.
- *Upper:* the age of *v* is at most τ. This is kept for every contained node that is not below another contained node. Such nodes need not lie on one line. At a polytomy, one event can bound several sister clades, and all of them keep the constraint.
- *Lower:* the age of *v* is at least τ. The nodes that contain *t* always form one line, so the smallest of them is enough.
- An event can have upper and lower relations at once. It then lies between the two, with the same τ and the same single term.
- A relation is left out only when the tree and the other relations *of the same event* imply it. An exact relation of one event does not remove the bounds of another. Nothing is left out because of a fitted age.
- An event with relations that contradict each other is not used, and is counted.

**This keeps the bounds soft.** The order between τ and the nodes is strict, but τ may leave TimeTree's age at the cost of its term. A bound on the allowed side costs nothing, since τ then equals TimeTree's age. A bound that conflicts with stronger evidence gives way.

**Two steps:**

1. All τ and all backbone nodes are fitted together: the terms of all events are minimised under the order of the tree and the relations, with the present least gap per branch (none between a node and a τ). Nodes without a term take part as constraints. The problem is convex. If it has more than one optimum, the one closest to TimeTree's ages in squared log age is taken.
2. Nodes that no event dates directly are interpolated as now, each within the interval that step 1 leaves: not younger than any τ or dated node below it, and not older than any above it. Interpolation puts no pull on an event.

**Violations** are measured on the events, as log τ minus the log of TimeTree's age, over the uncertainty. No bound is dropped or hardened to make the fit settle.

**Replicates** draw one age per source event, used in all its relations, and repeat both steps with the present draws for interpolated nodes. When a replicate has another topology, its relations are computed again.

**The root fails closed.** Every tree that a rule needs has a root age before anything is judged: an exact relation by the standard above, or a configured age with its source, its uncertainty and the clade that the source dates. All of them are committed in `pinned/roots.tsv`. A tree with neither is not built, and the rule that needs it is not passed. There is no fallback to a bound or to the frozen root age. Literature ages for other nodes need a recorded relation in the same way.

**What is not modelled:** doubt about the relation itself, what the missing taxa may hide, dependence between TimeTree's ages, and TimeTree's own order between its events. All are stated as limitations, and the last is reported.

## Crown ages

**The target** is the most recent common ancestor of the species that are sampled in the run, in one genus or, with [#151](https://github.com/naturalis/timegraft/issues/151), in one graft unit. It is not the crown of all named species of the genus.

**The comparison** is the same as for the backbone, over all mapped taxa. The sampled crown is first placed in the synthesis, at the common ancestor *m* of the sampled species:

- **_m_ is the sampled crown** when *m* is resolved and sampled species lie on both sides of it. The root of the subtree of the run then has to divide the sampled species in the same way. An event that is exact at *m* dates the crown.
- **_m_ is an unresolved node.** The sampled crown may be younger than *m*. An event that is exact at *m*, or an ancestor of it, is an upper bound at most.
- **The subtree of the run divides the sampled species differently** from the synthesis. The crown is then no clade of the target topology that can be identified, and the same upper bound is all that can be used.
- **Sampled species that are not mapped, or not in the synthesis.** The placed ones may miss part of the crown. An event that is exact at their common ancestor is a lower bound at most.
- **Congeners that are not sampled** are members of *m* only where the synthesis places them there. Being of the same genus is no evidence.
- **Species whose BINs lie on both sides** of the root of the subtree, or that share a BIN with another species, do not count as sampled for this purpose. A genus with one sampled species gets no TimeTree crown.
- **Split genera:** if the synthesis separates the sampled species of a genus and the genus is grafted as one unit, no TimeTree crown is used. If #151 divides it, every unit is a target of its own, and relations are computed for each.

When both the third and the fourth case apply, or the second and the fourth, nothing is used.

**Fit:** the crowns are dated after the backbone, with their stem ages given. Exact relations give the age. Bounds limit the present estimate from the barcodes, as in step 2 above. An event that the backbone also uses keeps the age it was given there, and the same draw. Crowns do not feed back to the backbone. A lower bound above the stem age is reported as a conflict.

## Arms

| Arm | Backbone | Crown ages of genera |
| --- | --- | --- |
| R | `report` (frozen) | as frozen |
| P | `principle` | as frozen |
| PC | `principle` | `principle` |

All arms run on the Iberian records of Gate 1 and on the calibration groups of [#83](https://github.com/naturalis/timegraft/issues/83), with R = 100 and every source of uncertainty on, from one commit, one locked cache and one pinned topology. The cache is that of the Gate 1 tree sets, as pinned for Gate 1b. Everything judged runs without network access. Cases, cohorts, roots, the mapping and the checksums are committed under `pinned/` before anything is judged.

**Sensitivity, reported only:** P with every bound left out.

## Rules for adoption

P is judged on rules 1 to 7 and can be adopted alone. PC is judged only if P passes, on rules 1 to 7 and on rule 8. Backbone results never count as evidence for crowns, and the two are not pooled.

| # | Rule | Pass |
| --- | --- | --- |
| 1 | Off means unchanged | R gives the files of the Gate 1 tree set byte for byte, apart from recorded run times |
| 2 | Relations follow the definition | the known-answer test of relations, below |
| 3 | Ages are better where the event differs | the known-answer test of ages, below |
| 4 | The fit is sound | below |
| 5 | Sound tree sets | as rule 2 of Gate 1b: complete, every BIN once, dated and reproducible. *Centred* is judged on nodes with an exact calibration only (median ratio of replicate to point age between 0.95 and 1.05) and reported for the others |
| 6 | Calibrated uncertainty | exact ages that were held out lie within the central 95% in 85% to 98% of cases, on the Iberian backbone and on the calibration groups pooled. The groups are also reported without cand49, which held 96% of these ages at Gate 1 |
| 7 | A full backbone | the relations are computed for the backbone of all of BOLD, with the coverage reported, and it is dated without a failure |
| 8 | Crowns, PC only | the crown tests, below |

**Least numbers.** A cohort needs 30 source events for a rule on ages. An empty or smaller cohort is **inconclusive, and that is not a pass**. It is not pooled with another cohort to reach the number. Rutger Vos then decides, and the reasons go in `REPORT.md` with a date.

**Holding out** is by source event. The event is withheld from every node, bound and crown that uses it, so that it cannot come back through a second query.

### The known-answer test of relations (rule 2)

This tests whether the code follows the definition. The definition itself is not measured, and no result here can relax it. **Every relation has to be right. One wrong relation is a failure.**

**Fixed cases.** Small trees worked out by hand, with the expected relation of every pair of nodes, committed as tests:

1. clades that cross, among them the example with *A* and *C* above;
2. nodes that agree on all shared taxa but one, in either direction, in small clades and in clades of thousands of taxa;
3. a proper subset and a proper superset, at resolved nodes and at polytomies, with one event that bounds several sister clades;
4. a set that lies within the other while the event crosses another clade of the target;
5. missing taxa that leave two nodes with the same ingroup, in the target and in TimeTree;
6. a child clade at a polytomy without mapped taxa;
7. homonyms, merged names, subspecies and taxa of higher rank in the mapping, and a node id or version that does not match;
8. a tree with its root in another place, which must be refused;
9. the root, exact and not exact.

**Simulated cases.** The Iberian backbone, extended with the synthesis around it, is changed into a source tree. Polytomies are resolved at random, genera are moved to a nearby clade, taxa are left out and mappings are made ambiguous, at 30%, 50% and 80% of the taxa mapped and 10%, 25% and 45% of the nodes in conflict, with ten seeds each. The relations are compared with those of a second, separately written program that compares the sets directly.

**Real data.** On the pinned topology, the second program checks every relation in use for Iberia and the calibration groups, and 10,000 relations drawn at random for BOLD.

- **Pass:** all relations equal those worked out by hand or by the second program, for exact, upper, lower, incompatible and unidentifiable alike.
- **Reported:** in the simulated cases the full memberships are known. The share of relations on *U* that also hold for the full clades is given per relation and per share of taxa mapped. It shows how much the missing taxa can hide, and is stated as a limitation of every result. It is no threshold.
- **Reported:** how often the labels `match` and `probed_outside` of the present check agree with the exact comparison.

### The known-answer test of ages (rule 3)

**The dated truth.** The simulator makes three things in this order, before any relation is computed:

1. *The true history:* the Iberian backbone, with polytomies resolved at random and ages drawn under the pure-birth model with the root fixed. The target topology is this tree with the same nodes collapsed again. The true age of a target node is that of its clade in the history.
2. *The source tree:* the history after the moves of rule 2. Every node is a source event with its own full content.
3. *The ages of the source events.* An event with the content of a clade of the history is that event, and has its age. Every other event gets an age of its own, from the root down: log-uniform between the oldest clade of the history that it contains and the youngest of its parent and the clades of the history that contain it. This interval is never empty. True bounds therefore always hold, and the source tree is in order.

**Correspondence is written down** for every pair of a source event and a target node: same, contains, contained, disjoint or crossing. An event that crosses the target topology keeps its own age, is never scored as an age of a target node, and has no true relation.

**Noise** is drawn once per source event, with an uncertainty drawn from the events in the pinned topology. All queries that return the event get the same age.

**The simulator is checked first,** and its checks are committed as tests. They are trees small enough to work out by hand, with bounds in both directions, mixed bounds on one event, sister clades under one bound, overlapping events and one event returned twice. In every simulated case it is also checked that each true relation agrees with the true ages.

**Nodes that are scored** are fixed by the truth, and committed before any arm runs. A node is scored whatever relation is found for it, also if that leaves it without an age of its own:

- *D*: target nodes for which the query of the frozen pipeline returns an event that is truly not theirs;
- *E*: those for which it returns their own event;
- *B*: those without an event of their own in the source tree, and with at least one true bound, from an event that crosses nothing;
- *all*: every target node below the root.

The setting is 50% of the genera and 25% of the nodes in conflict, with seeds 201 to 210. The other eight settings are reported.

- **Pass:** over *D*, the median absolute log error against the true ages is lower with `principle` than with `report` in at least 8 of the 10 seeds.
- **Pass:** over *E* and over *all*, it is at most 1.05 times that of `report`, pooled over the seeds.
- **Pass:** the central 95% of the replicates hold the true age in 85% to 98% of cases, over *all* and over *B*, both pooled.
- **Reported:** the same for interpolated nodes, with a history that is not pure-birth, and with the true relations of the full clades given to the fit. The last separates the effect of missing taxa from errors of the fit.

### The fit is sound (rule 4)

In every build of every arm with `principle`:

- **Optimal:** the gap between the fit and its dual bound is at most one millionth of the objective, or of 1 where the objective is smaller. On the small trees of rule 3 the ages also agree with an independent general solver to 0.01%.
- **In order:** no node is older than its parent, and no node or τ breaks a relation in use.
- **One term per event:** the number of terms equals the number of source events in use. Asking the same question twice changes no age.
- **Soft:** in a fixed test where stronger ages contradict a bound, the bound gives way by the amount worked out by hand. In a second one, an age on the allowed side is not moved.
- **Flagged:** every event whose τ is more than three times its uncertainty from TimeTree's age is listed as an outlier.

### The crown tests (rule 8, PC only)

- **Relations:** rule 2 again for crowns, at the level of species, and again without a single wrong relation. The fixed cases have one or more for each case under "Crown ages", among them congeners that are not sampled, a genus that is not monophyletic, a species of another genus inside, and a divided genus with a target per unit. The simulated cases use the genus subtrees of the Iberian reference run, with 30%, 50% and 80% of the species mapped, and 0%, 10% and 25% of the genera made non-monophyletic.
- **Ages:** the test of rule 3 on these crowns, with the same three passes, scored on crowns only. The true ages are drawn for all species of the genus, sampled or not.
- **Used in earnest:** at least 30 Iberian crowns have an established relation that enters the fit, at least 10 of them exact. For every one of them, the report gives the node and the memberships. A test shows that changing the age of an exact crown event changes that crown, and that moving one shared species across the clade takes it out of direct use.
- **Held out:** exact crown ages are withheld from both arms, by source event. The median error factor of PC is at most 1.05 times that of R over the same crowns, in Iberia and in the calibration groups pooled.
- **Reported for crowns alone:** coverage of the held-out ages, broken bounds, and the genera left out because they are split, by cause.

## What is reported and can stop the gate

These do not decide by themselves. Beyond the stated limit the cause is found and written up, and Rutger Vos decides before anything is adopted.

| Measure | Limit |
| --- | --- |
| Error on held-out exact events that R and P have in common, the event withheld from both | median error factor more than 1.05 times that of R |
| Error against the calibration trees, on the targets of Gate 1b rule 6 that both arms recover | median error factor more than 1.05 times that of R |
| Half of the genera of the run dropped: relations of shared clades that change. They should not, since all mapped taxa of the source trees count and not those of the run | any |
| Bounds on held-out exact nodes: how often, and by how much, they are broken | more than 10% broken beyond their uncertainty |
| Coverage of held-out crown ages in PC | outside 85% to 98% |
| Stability metrics 5a to 5f, 6c, 6e and 6f of the release gate | none; reported next to R |

**Stability is not a rule here.** It was what kept `report` in [#108](https://github.com/naturalis/timegraft/issues/108) and [#204](https://github.com/naturalis/timegraft/pull/204). A wrong calibration used consistently is stable, so stability cannot decide which event an age belongs to.

**Also reported:** the coverage by relation. The ratio of stem and crown ages to R, per class. Faith's PD, MPD and UniFrac with intervals, on the samples of Gate 1b. The full release gate as first scored against `legacy`, as a diagnostic. Run time and memory.

The test trees (`set` = `test` in `data/validation/split.tsv`) play no part. No arm is scored on them.

## Outcomes

| P | PC | Next |
| --- | --- | --- |
| passes | passes | PC becomes the reference of Gate 1b |
| passes | fails or inconclusive | P becomes the reference of Gate 1b. Crown ages stay as frozen, with the limitation stated |
| the topology is not available | not judged | The gate has not started. This goes back to Rutger Vos as a question of planning, and the standard stays as it is |
| fails or inconclusive | not judged | Not adopted. The cause is found and a dated amendment reviewed. Until then Gate 1b waits |

**The planning date is not a criterion.** For planning, Rutger Vos looks at the state of the topology on 29 January 2027. If the gate cannot start, or has not passed later on, work may go on with `report` as a limited baseline for research, named as such. That is no evidence that `report` is valid, and it changes no rule here.

Passing does not make a release by itself. The adopted mode enters the one candidate that Gate 1b names, and that candidate is built for all of BOLD and tagged there.

## Order of work

| Step | Delivers | Depends on |
| --- | --- | --- |
| 1. Declaration | this file on `main` | approval by Rutger Vos |
| 2. Agreement with TimeTree | what can be had, in which form, and what may be stored and published | the request to TimeTree; related to [#140](https://github.com/naturalis/timegraft/issues/140) |
| 3. Correspondence layer | the comparison and the second program, with the fixed and simulated cases of rule 2 | 1 |
| 4. Fit and simulator | one age per event, and rules 3 and 4 on simulated trees | 1 |
| 5. Pinned topology | topology, mapping, roots and coverage report, with the check on real data of rule 2 | 2 and 3 |
| 6. Judging | rules 1 to 8, `REPORT.md` | 4 and 5 |
| 7. Gate 1b | on the adopted calibration | 6 |

Steps 3 and 4 use simulated trees only and need nothing from TimeTree. No age under `principle` is computed on real data before rules 2 to 4 pass on simulated trees and the topology is pinned. Dates are in the [roadmap](../../../docs/technical/roadmap.md).
