# Calibration gate: how TimeTree ages are used

**Draft for review, 28 December 2026, revised on 29 December after a review of [#281](https://github.com/naturalis/timegraft/pull/281) that asked for changes before it is declared.** It is declared once Rutger Vos has approved it and it is on `main`. Until then nothing here is decided except the principle and the order. Changes after that are dated and say what was known at the time.

The [calibration principle](../../../docs/science/calibration-principle.md) (Rutger Vos, 27 December 2026) says what a TimeTree age may be used for. On 28 December he chose to settle its implementation before [Gate 1b](../gate-1b/GATE.md) is run. This file fixes how that implementation is judged, before it is written. The judgement goes in `REPORT.md` next to this file.

## What the gate decides

Whether a new mode of the node check, `ages.node_check.mode: principle`, becomes the default, for the backbone alone or for the backbone and the crown ages of genera.

**The principle is not on trial.** If the implementation fails, it is not adopted until its cause is found and mended. A failure is no evidence for `report`, which uses the ages of other events directly.

The first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) and the tag `gate-1` do not change, whatever comes out.

## Known when declaring

- **Labels of the present check.** In the BOLD build 1,831 of 11,372 answers are `match`, 4,614 `probed_outside`, 3,469 `wider`, 202 `narrower`, 1,121 `overlap` or `mismatch` and 135 `unchecked`. The same counts for Iberia are on the page of the principle.
- **Stability of the older modes** ([#204](../../iberia/consistency/benchmark/results_204/README.md)). None passed its criterion. The median node age hardly changed between them (106 to 109 Ma). Bounds did not always settle, and one in use was broken by a factor of 3.4 in a build with noisy ages.
- **Disagreement with the 2015 TimeTree of Life** ([#118](https://github.com/naturalis/timegraft/issues/118)). It held 29% of the Iberian genera in a usable way. Of the 300 backbone nodes it could be compared with, 170 matched and 130 conflicted.
- **A sketch of the relations test** (29 December 2026). The rules under "Relations" below were tried on made-up trees of ten taxa, 60% of them with one taxon moved. With every taxon known to both sources, no relation was wrong. With 80%, 50% and 30% of the taxa shared, 4%, 11% and 16% of the exact relations were wrong. These figures say nothing about real data, but they show two things. Sparse sampling is where a wrong relation comes from, and the 95% of rule 2 is not met by the definitions alone.
- No age, tree or score under the rules below has been seen for real data.

## The standard of evidence

A TimeTree answer is about one *source event*: one node *t* of TimeTree's tree. The question is where *t* lies in the *target topology*, not which label a query gets. For the backbone the target topology is the Open Tree synthesis, with the whole clade of each node and not only the genera in the run. For crowns it is the genus subtree (see "Crown ages").

### Evidence on membership

Each taxon that is tried gets one of three states for *t*:

- **Inside:** TimeTree lists the taxon among those it recognised, all taxa of the first query are still recognised, and the node id is unchanged.
- **Outside:** the same recognition, and the answer is another node that is not younger than *t*.
- **No evidence:** everything else. That includes a taxon that is ignored, replaced or matched to another name, an answer that loses a taxon found before, and an answer without a node id. An unchanged id alone is never evidence.

Taxa are tried one at a time, so that each answer is about one taxon. Every state is stored with the answer it comes from. Relations are derived from the stored states, and derived again for every topology that is dated.

### Relations

**First, compatibility.** *t* *crosses* a clade of the target topology when that clade has taxa inside and taxa outside *t*, and *t* also has taxa inside that are not in the clade. An event that crosses any clade is in *conflict* with the target topology and is not used anywhere. For example, if *A* and *C* are inside and *B* and *D* outside, then *t* crosses both (*A*,*B*) and (*C*,*D*) in ((*A*,*B*),(*C*,*D*)). It is not narrower than the root of that tree. It is unresolved.

**Then two separate claims** for a target node *v*, each with its own evidence:

- **_t_ contains _v_:** every child clade of *v* has a taxon inside *t*, and no taxon of *v* that was tried is outside.
- **_t_ is contained in _v_:** all taxa known to be inside *t* belong to *v*, and at least one recognised taxon from outside *v* is outside *t*.

| Relation | Claims shown | Use |
| --- | --- | --- |
| **Exact** | both | Direct calibration of *v* |
| **Upper** | *t* contains *v*, and not the other claim | *v* is no older than *t* |
| **Lower** | *t* is contained in *v*, and not the other claim | *v* is no younger than *t* |
| **Unresolved** | neither, or a conflict | Not used |

A bound includes equality. *Upper* is therefore also right for an event that turns out to be the same. If a taxon from outside *v* is known to be inside *t*, the bound is reported as *strictly wider*. If a taxon of *v* is known to be outside *t*, it is reported as *strictly narrower*.

**What follows from these definitions:**

- An answer to a question about *v* often belongs to another node. If its content is that of an ancestor of *v*, it is exact there, and the order of ages carries it to *v*. More taxa are then tried around that ancestor.
- In a resolved part of the target topology, a compatible event is a clade of that topology. Bounds arise at polytomies, where a child clade has no usable taxon, where too little was tried for one of the claims, and where the node of the synthesis is not in the tree of the run.
- A child clade without a taxon that both sources hold is *incomplete sampling*, not conflict. At a node with such a child, containment of the node cannot be shown, so the answer is at most a lower bound there. It can still be an upper bound for the child clades that it contains.
- A taxon that TimeTree does not hold cannot be tried. For it the target topology is assumed. This is why a relation can still be wrong, and why rule 2 measures how often it is.

### How much is tried

- *Inside:* every child clade with a shared taxon, and at least three taxa besides those of the first query, spread over the child clades. If fewer are shared, all of them.
- *Outside:* at least three taxa from the nearest clades around the target that hold shared taxa, nearest first and spread over their subclades. They come from the whole synthesis, so the root of the backbone has them too. If fewer are shared, all of them, and at least one.

**Three is a convention, not a proof.** The numbers, and a least share of sampled taxa below which a claim is not made, are developed on the development seeds of rule 2. They are fixed and committed before an evaluation case is drawn.

**Two grades of evidence.** A relation from tried taxa is *provisional*. A relation from a TimeTree tree that gives the content of its nodes is *full*, for the taxa in it. Both use the definitions above. They are counted apart everywhere, and rule 2 is judged on provisional relations. A change of source is a dated amendment, made before anything is judged.

## How the ages are fitted

**One source event has one age.** Each event *t* gets one unknown age τ in the fit, and one term that measures how far τ is from TimeTree's age, in units of its uncertainty, with the present down-weighting of outliers (Huber). However many queries return *t*, and however many nodes it bears on, there is one term.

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

**Replicates** draw one age per source event, used in all its relations, and repeat both steps with the present draws for interpolated nodes. When a replicate has another topology, its relations are derived again from the stored states.

**The root fails closed.** Every tree that a rule needs has a root age before anything is judged: an exact relation by the standard above, or a configured age with its source, its uncertainty and the clade that the source dates. All of them are committed in `pinned/roots.tsv`. A tree with neither is not built, and the rule that needs it is not passed. There is no fallback to a bound or to the frozen root age. Literature ages for other nodes need a recorded relation in the same way.

**What is not modelled:** doubt about the relation itself, dependence between TimeTree's ages, and TimeTree's own order between its events. All are stated as limitations, and the last is reported.

## Crown ages

**The target** is the most recent common ancestor of the species that are sampled in the run, in one genus or, with [#151](https://github.com/naturalis/timegraft/issues/151), in one graft unit. It is not the crown of all named species of the genus. The target topology is the subtree of the run, with species as taxa, in the point tree and in each replicate.

- **Evidence inside** comes from the sampled species only. The answer *contains* the crown when species on every side of the root of the subtree are inside it.
- **Evidence outside** comes from species of the nearest other units.
- **Congeners that are not sampled** are neutral. They are not members of the target, so one inside or outside *t* shows nothing about the sampled crown. An answer for the whole genus is an upper bound at most, and only if it is shown to contain the sampled crown.
- **A species of another genus inside _t_** makes the answer wider, so an upper bound at most.
- **Abstention:** a species whose BINs are on both sides of the root, or that shares a BIN with another species, gives no evidence. A genus with one sampled species gets no TimeTree crown.
- **Split genera:** if the synthesis separates the sampled species of a genus and the genus is grafted as one unit, no TimeTree crown is used. If #151 divides it, every unit is a target of its own, and relations are established for each. An event that spans two units can only be an upper bound for each of them.

**Fit:** the crowns are dated after the backbone, with their stem ages given. Exact relations give the age. Bounds limit the present estimate from the barcodes, as in step 2 above. An event that the backbone also uses keeps the age it was given there, and the same draw. Crowns do not feed back to the backbone. A lower bound above the stem age is reported as a conflict.

## Arms

| Arm | Backbone | Crown ages of genera |
| --- | --- | --- |
| R | `report` (frozen) | as frozen |
| P | `principle` | as frozen |
| PC | `principle` | `principle` |

All arms run on the Iberian records of Gate 1 and on the calibration groups of [#83](https://github.com/naturalis/timegraft/issues/83), with R = 100 and every source of uncertainty on, from one commit and one locked cache. The starting cache is that of the Gate 1 tree sets, as pinned for Gate 1b. New questions are asked once and added, and no existing answer is replaced. Everything judged runs without network access. Cases, cohorts, roots and the checksum of the cache are committed under `pinned/` before anything is judged.

**Sensitivity, reported only:** P with `probed_outside` answers of the present check also used directly, and P with every bound left out.

## Rules for adoption

P is judged on rules 1 to 7 and can be adopted alone. PC is judged only if P passes, on rules 1 to 7 and on rule 8. Backbone results never count as evidence for crowns, and the two are not pooled.

| # | Rule | Pass |
| --- | --- | --- |
| 1 | Off means unchanged | R gives the files of the Gate 1 tree set byte for byte, apart from recorded run times |
| 2 | Relations are right | the known-answer test of relations, below |
| 3 | Ages are better where the event differs | the known-answer test of ages, below |
| 4 | The fit is sound | below |
| 5 | Sound tree sets | as rule 2 of Gate 1b: complete, every BIN once, dated and reproducible. *Centred* is judged on nodes with an exact calibration only (median ratio of replicate to point age between 0.95 and 1.05) and reported for the others |
| 6 | Calibrated uncertainty | exact ages that were held out lie within the central 95% in 85% to 98% of cases, on the Iberian backbone and on the calibration groups pooled. The groups are also reported without cand49, which held 96% of these ages at Gate 1 |
| 7 | A full backbone | the backbone of all of BOLD is built, with every new question answered, and dated without a failure |
| 8 | Crowns, PC only | the crown tests, below |

**Least numbers.** A cohort needs 30 source events for a rule on ages and 100 cases for a rule on relations. An empty or smaller cohort is **inconclusive, and that is not a pass**. It is not pooled with another cohort to reach the number. Rutger Vos then decides, and the reasons go in `REPORT.md` with a date.

**Holding out** is by source event. The event is withheld from every node, bound and crown that uses it, so that it cannot come back through a second query.

### The known-answer test of relations (rule 2)

**Fixed cases first.** These small trees are worked out by hand, with the expected relation of every node, and committed as tests. All must be right:

1. clades that cross, among them the example with *A* and *C* above;
2. taxa that TimeTree ignores, replaces or loses while the id stays the same;
3. a child clade without shared taxa, at a resolved node and at a polytomy;
4. nesting that seems right on few taxa and is lost when more are sampled, where the claim must fall away once the extra taxon is tried;
5. an event with exact content at an ancestor of the node that was asked about;
6. an event inside a polytomy that bounds several sister clades;
7. one event returned by several queries;
8. the root, with and without an exact answer.

**Then simulated cases.** A stand-in for TimeTree answers the same queries from a tree whose content is known. No request goes to TimeTree, and the classifier sees only what TimeTree would return.

- **The answering tree** is the Iberian backbone, extended with the synthesis around it. Its polytomies are resolved at random, genera are moved to a nearby clade, and genera are then left out at random. Some taxa are ignored or matched to another name, at the rate in the pinned cache.
- **The truth** is the relation between the full sets of taxa of the two clades, before any were left out. Clades that overlap in part have no true relation, so any use of them is an error.
- **Settings:** 30%, 50% and 80% of the genera kept, crossed with enough moves for 10%, 25% and 45% of the nodes to conflict. The outer values bracket what the 2015 tree showed.
- **Seeds:** 1 to 5 for development and from 101 for the evaluation, which is run once. There are at least ten evaluation seeds. Their number is fixed on the development seeds, so that 200 cases are expected for each relation in each setting, and is committed before the evaluation.
- **Pass:** at least 95% of the **exact** relations are exact, at least 95% of the **upper** bounds have an event that truly contains the node, and at least 95% of the **lower** bounds have one that is truly contained in it. Each of the three is judged on its own in each of the nine settings, pooled over the evaluation seeds. The lower end of its 95% interval, from resampling whole seeds, is at least 90%.
- **Reported:** the numerator and denominator of every percentage. The share of the true relations of events that cross nothing that is found and the share left unresolved, per relation. Errors by cause (conflict missed, unsampled child, too few tried), by kind of node (resolved, polytomy, root), by share of taxa sampled and by size of the clade. The same figures for the present labels `match` and `probed_outside`.

A classifier that passes by leaving nearly everything unresolved is of little use. If fewer than half of the true exact relations that the shared taxa could show are found, Rutger Vos decides before anything is adopted.

### The known-answer test of ages (rule 3)

**The dated truth.** The simulator makes three things in this order, before the classifier runs:

1. *The true history:* the Iberian backbone, with polytomies resolved at random and ages drawn under the pure-birth model with the root fixed. The target topology is this tree with the same nodes collapsed again. The true age of a target node is that of its clade in the history.
2. *The source tree:* the history after the moves of rule 2. Every node is a source event with its own full content.
3. *The ages of the source events.* An event with the content of a clade of the history is that event, and has its age. Every other event gets an age of its own, from the root down: log-uniform between the oldest clade of the history that it contains and the youngest of its parent and the clades of the history that contain it. This interval is never empty. True bounds therefore always hold, and the source tree is in order.

**Correspondence is written down** for every pair of a source event and a target node: same, contains, contained, disjoint or crossing. An event that crosses the target topology keeps its own age, is never scored as an age of a target node, and has no true relation.

**Noise** is drawn once per source event, with an uncertainty drawn from the events in the pinned cache. All queries that return the event get the same age.

**The simulator is checked first,** and its checks are committed as tests. They are trees small enough to work out by hand, with bounds in both directions, mixed bounds on one event, sister clades under one bound, overlapping events and one event returned twice. In every simulated case it is also checked that each true relation agrees with the true ages.

**Nodes that are scored** are fixed by the truth, and committed before any arm runs. A node is scored whatever the classifier makes of its answer, also if the answer is left unused:

- *D*: target nodes for which the query of the frozen pipeline returns an event that is truly not theirs;
- *E*: those for which it returns their own event;
- *B*: those without an event of their own in the source tree, and with at least one true bound among the answers, from an event that crosses nothing;
- *all*: every target node below the root.

The setting is 50% of the genera and 25% of the nodes in conflict, with seeds 201 to 210. The other eight settings are reported.

- **Pass:** over *D*, the median absolute log error against the true ages is lower with `principle` than with `report` in at least 8 of the 10 seeds.
- **Pass:** over *E* and over *all*, it is at most 1.05 times that of `report`, pooled over the seeds.
- **Pass:** the central 95% of the replicates hold the true age in 85% to 98% of cases, over *all* and over *B*, both pooled.
- **Reported:** the same for interpolated nodes, with a history that is not pure-birth, and with the true relations given to the fit. The last separates errors of the classifier from errors of the fit.

### The fit is sound (rule 4)

In every build of every arm with `principle`:

- **Optimal:** the gap between the fit and its dual bound is at most one millionth of the objective, or of 1 where the objective is smaller. On the small trees of rule 3 the ages also agree with an independent general solver to 0.01%.
- **In order:** no node is older than its parent, and no node or τ breaks a relation in use.
- **One term per event:** the number of terms equals the number of source events in use. Asking the same question twice changes no age.
- **Soft:** in a fixed test where stronger ages contradict a bound, the bound gives way by the amount worked out by hand. In a second one, an age on the allowed side is not moved.
- **Flagged:** every event whose τ is more than three times its uncertainty from TimeTree's age is listed as an outlier.

### The crown tests (rule 8, PC only)

- **Relations:** a known-answer test as in rule 2, at the level of species. It uses the genus subtrees of the Iberian reference run, with 30%, 50% and 80% of the species known to TimeTree, crossed with 0%, 10% and 25% of the genera made non-monophyletic by moving species. Genera also get congeners that are not sampled. The fixed cases include a whole-genus answer wider than the sampled crown, an answer that misses one side of the root, a species of another genus inside, and a divided genus with a target per unit. The same 95% holds for exact, upper and lower, each on its own.
- **Ages:** the test of rule 3 on these crowns, with the same three passes, scored on crowns only. The true ages are drawn for all species of the genus, sampled or not.
- **Used in earnest:** at least 30 Iberian crowns have an established relation that enters the fit, at least 10 of them exact. For every one of them, the report lists the species that show it. A test shows that changing the age of an exact crown answer changes that crown, and that removing its evidence takes it out of use.
- **Held out:** exact crown ages are withheld from both arms, by source event. The median error factor of PC is at most 1.05 times that of R over the same crowns, in Iberia and in the calibration groups pooled.
- **Reported for crowns alone:** coverage of the held-out ages, broken bounds, and the genera left out because they are split, by cause.

## What is reported and can stop the gate

These do not decide by themselves. Beyond the stated limit the cause is found and written up, and Rutger Vos decides before anything is adopted.

| Measure | Limit |
| --- | --- |
| Error on held-out exact events that R and P have in common, the event withheld from both | median error factor more than 1.05 times that of R |
| Error against the calibration trees, on the targets of Gate 1b rule 6 that both arms recover | median error factor more than 1.05 times that of R |
| Half of the genera dropped: shared clades that go from one established relation to *another* | more than 1% |
| The same: shared clades that go from established to unresolved, or back | none; counted apart |
| Bounds on held-out exact nodes: how often, and by how much, they are broken | more than 10% broken beyond their uncertainty |
| Coverage of held-out crown ages in PC | outside 85% to 98% |
| Stability metrics 5a to 5f, 6c, 6e and 6f of the release gate | none; reported next to R |

**Stability is not a rule here.** It was what kept `report` in [#108](https://github.com/naturalis/timegraft/issues/108) and [#204](https://github.com/naturalis/timegraft/pull/204). A wrong calibration used consistently is stable, so stability cannot decide which event an age belongs to.

**Also reported:** the share of nodes per relation and grade of evidence, for Iberia, the calibration groups and BOLD. The ratio of stem and crown ages to R, per class. Faith's PD, MPD and UniFrac with intervals, on the samples of Gate 1b. The full release gate as first scored against `legacy`, as a diagnostic. Run time, and the number of questions to TimeTree.

The test trees (`set` = `test` in `data/validation/split.tsv`) play no part. No arm is scored on them.

## Outcomes

| P | PC | Next |
| --- | --- | --- |
| passes | passes | PC becomes the reference of Gate 1b |
| passes | fails or inconclusive | P becomes the reference of Gate 1b. Crown ages stay as frozen, with the limitation stated |
| fails or inconclusive | not judged | Not adopted. The cause is found and a dated amendment reviewed. Until then Gate 1b waits |

**The planning date is not a criterion.** For planning, Rutger Vos looks at the state of this gate on 5 February 2027. If it has not passed, work may go on with `report` as a limited baseline for research, named as such. That is no evidence that `report` is valid, and it changes no rule here.

Passing does not make a release by itself. The adopted mode enters the one candidate that Gate 1b names, and that candidate is built for all of BOLD and tagged there.

## Order of work

1. This file on `main`.
2. The simulator, with its checks. Then the classifier and the fit as options, off by default. Development on seeds 1 to 5 only.
3. The numbers of the standard and of the evaluation seeds fixed. Then the evaluation of rules 2 to 4, and of the known-answer tests of rule 8, before any age under `principle` is computed on real answers.
4. The new questions to TimeTree, asked once. For all of BOLD this may be several per answer, so tens of thousands. TimeTree is told beforehand.
5. Cache and cases pinned, the arms judged, `REPORT.md`.
