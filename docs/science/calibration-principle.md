# Which node a divergence time may calibrate

**Methodological decision by Rutger Vos (PI), 27 December 2026.** It holds for every use of a divergence time in timegraft. The first two sections are the decision; the definition of an event by its clade was added by Rutger Vos the same day. The rest is an assessment of what it means for the code and the gates as they are today, and proposes nothing as decided.

## The principle

A divergence time estimate pertains to a specific evolutionary event. It cannot legitimately be used as a direct calibration of a different evolutionary event. Where the topologies of TimeTree and the Open Tree of Life differ:

| Relation of the TimeTree node to the target node | What its age may be used for |
| --- | --- |
| **Exact correspondence**: both represent the same evolutionary divergence | A direct calibration |
| **Wider**: demonstrably ancestral to the target node | An upper-bound constraint |
| **Narrower**: demonstrably descended from the target node | A lower-bound constraint |
| **Incompatible or unresolved**: neither equivalence nor an ancestor–descendant relationship can be established | Neither a direct calibration nor a directional constraint |

**An event is defined by its clade, not by the split between two lineages.** Two nodes represent the same divergence when they are the common ancestor of the same clade. That TimeTree's answer separates the same two lineages as the target node is not enough: if its node holds the whole target clade and also a lineage that the Open Tree of Life puts outside it, it is a wider node.

- Differences in taxon sampling alone do not necessarily imply different evolutionary events, so node correspondence must be assessed carefully.
- TimeTree ages are themselves uncertain estimates, so directional constraints should generally be formulated probabilistically rather than as hard numerical bounds.

## What a gate can and cannot decide

**The principle is not subject to empirical GO/NO-GO criteria.** It follows from the biological meaning of divergence times and the temporal ordering of phylogenetic nodes.

**Our implementation of it is**: how we establish node correspondence, formulate directional constraints, propagate uncertainty, resolve conflicting evidence and fit node ages jointly.

If an implementation fails a benchmark, that is grounds for investigating the implementation, the statistical model or the suitability of the benchmark. It is not grounds for reverting to the treatment of demonstrably non-equivalent nodes as equivalent calibrations.

Stability under taxon subsampling is desirable, but it is not sufficient evidence of biological accuracy: a consistently incorrect calibration can outperform a scientifically defensible but uncertain estimate on a stability metric.

**Planning is separate.** The decision does not in itself reopen Gate 1, interrupt the BOLD build of [#152](https://github.com/naturalis/timegraft/issues/152), change the frozen configuration or modify the January milestone. When and how the implementation is brought into line is decided separately.

## Where the pipeline stands

The settings frozen at [Gate 1](../../data/gates/gate-1/GATE.md) do not follow the principle. The node check ([#108](https://github.com/naturalis/timegraft/issues/108)) records whether each TimeTree answer dates the intended node, but with `ages.node_check.mode: report` every answer that is otherwise eligible is a direct calibration, whatever the outcome.

This was once different. `reject` was the default until the release gate of #108 failed on metric 6f, a stability metric, and the default became `report` ([record](../../data/iberia/consistency/benchmark/results_108/README.md)). [#204](https://github.com/naturalis/timegraft/pull/204) then compared ten treatments on stability, none met the criterion, and `report` stayed ([record](../../data/iberia/consistency/benchmark/results_204/README.md)). Those results stand as measurements of stability. Under the principle they are not a reason to prefer `report`.

How many answers it concerns, by the outcome of the node check:

| | Direct calibrations of the archived Iberian reference run | Recorded answers, Iberia, after the new queries of [#210](https://github.com/naturalis/timegraft/issues/210) | Recorded answers, first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) |
| --- | --- | --- | --- |
| Total | 387 | 437 | 11,372 |
| `match` | 222 | 222 | 1,831 |
| `probed_outside` | 87 | 90 | 4,614 |
| `wider` | 42 | 97 | 3,469 |
| `narrower` | 19 | 12 | 202 |
| `overlap`, `mismatch` (no direction) | not told apart then | 11 | 1,121 |
| `unchecked` | 17 | 5 | 135 |

**These outcomes are labels of a heuristic check, not established relations.**

- `wider` and `narrower` compare lists of genera, by NCBI lineages and at most three probes each way. That is evidence of nesting, not a demonstration of it (implication 1).
- `probed_outside` is not established equivalence. It says that TimeTree's answer has no name, that the NCBI taxon around it holds genera outside the target, and that the few of those tried were not in TimeTree's node. Others may be.
- `match` rests on the genera of the run, so it too can miss a difference.

**How many are in use.** In the archived Iberian run, 61 of 387 calibrations (16%) are labelled `wider` or `narrower`. They are the stem node of 61 of 1,186 genera, with 820 of 23,150 BINs. In the BOLD build 4,797 of the 11,372 recorded answers (42.2%) are flagged, and 2,559 of the 9,012 that give their node its age (28.4%). In the Gate 1 Iberian run, counted in the same way, that is 27.5% and 14.3% ([acceptance results](../../data/builds/bold-coi-1/acceptance/README.md)). A flag there is any outcome that says another node, or an outlier of the fit. It does not say that the age is wrong, and how far off it is was not measured. Interpolated nodes next to flagged ones are not counted.

What each mode does, against the principle:

| Outcome | Principle, if the outcome is right | `report` (frozen) and `off` | `downweight` | `bound` | `reject` |
| --- | --- | --- | --- | --- | --- |
| `wider`, `narrower` | one-sided constraint | direct | direct, weaker | one-sided | not used |
| `overlap`, `mismatch` | not used | direct | direct, weaker | **direct, weaker** | not used |
| `probed_outside` | direct only once equivalence is established | direct | direct | **direct** | **direct** |
| `unchecked` | not used | direct | direct | **direct** | **direct** |

- `off` makes no check, so nothing is recorded either. The ages are those of `report`.
- `attach` moves a named answer with one of the flagged outcomes to the backbone node that holds exactly the run's genera of the taxon TimeTree reports, if that node keeps no answer of its own. It becomes a direct calibration there. The other flagged answers are treated as in `reject`. `attach_bound` does the same, and treats the others as in `bound`. Moving an answer to the node it does date is in the spirit of the principle, but the match is again on the genera of the run only.
- **The root is an exception in every mode:** it keeps its answer as a direct calibration whatever the check says, also with `reject`, because nothing else would date it.

**No existing mode follows the principle completely.** All of them calibrate directly with `unchecked` and `probed_outside` answers, and with any answer at the root. `bound` and `attach_bound` also keep `overlap` and `mismatch` answers, with less weight. `reject` and `attach` leave the information in the bounds unused. A larger sigma is no remedy: it says that an age is less certain, not that it belongs to another event.

## The gate criteria, reassessed

No gate file changes with this page, and no verdict already given. "Correspondence" below stands for any choice about which node an age belongs to and how it may be used.

| Criterion | What it can still decide | What it cannot decide |
| --- | --- | --- |
| Release gate 5a to 5f, 6c, 6f; the criterion of #204 (stability under dropped genera or noisy ages) | Whether the implementation is consistent. 5c and 5d compare the common ancestor of the same genera in both trees. Stability can be expected only where both runs identify the same event with enough evidence. A switch between two established outcomes then points to a fault. A change to `unresolved` because the dropped genera were the evidence is legitimate, and the age may move with it | Whether non-equivalent ages may be used directly. A failure calls for an investigation, not a return to `report` |
| Release gate 2a, 2b (residuals of the calibrations) | Internal conflict, within one set of calibrations | A comparison of treatments that use different calibrations |
| Release gate 4a, 4b; Gate 1 metric 3; Gate 1b rule 4 (held-out TimeTree ages) | Prediction and coverage at nodes with established correspondence | Accuracy at the others: there the "truth" is the age of another event. As computed, they include such nodes. Held-out bounds need another score: how often, and by how much, they are broken |
| Gate 1 metrics 2a, 2b, 4 to 8 (produced, reproducible, method rule, cost, no test trees used, register, tests) | Unaffected | |
| Gate 1 metric 2c (iii) (the point age is the median of the replicates) | Unaffected for direct calibrations | With one-sided constraints the median need not equal the point age, so what "centred" means has to be stated first |
| Gate 1b rule 3 (the release gate again) | As above | It carries the stability metrics over as *must* metrics, which would again let them veto a treatment of correspondence. That does not matter for [#199](https://github.com/naturalis/timegraft/issues/199) and [#151](https://github.com/naturalis/timegraft/issues/151) themselves, but this rule should not be copied unchanged into a gate on calibration |
| Gate 1b rule 6 (ages against the calibration trees) | Error at clades that the arm recovers | It scores every target at the common ancestor of its BINs, also where that clade is not recovered. There the ancestor holds other species too, and may be another event. Reporting recovered and unrecovered targets apart would show how much this matters |
| Gate 2, G2.1 and G2.2 (coverage and error against independent trees) | The best evidence on accuracy available. The verdict is already on matching nodes only (decision of 25 December 2026) | G2.2 reports error by source of the age. Reporting it by correspondence as well (exact, wider, narrower, unresolved) would test the implementation directly. That has to be declared before the trees are scored |

## What still needs empirical validation

1. **Establishing correspondence.** How often are `match`, `wider` and `narrower` right? This needs cases with a known answer, such as a dated reference tree whose nodes are known, with taxa removed and moved on purpose. The three probes per answer and the `tolerance` of 0.1 are conventions, not measured error rates.
2. **Dependence on the sample.** Given enough evidence, the same two nodes should not go from one established relation to another because other genera are sampled. Losing the evidence may turn the outcome into unresolved. The two should be counted apart. Comparing whole clades (`basis: clade`) comes close, but leaves most answers undecided.
3. **The form of the constraint.** How soft a bound is, and what the age does away from the bound.
4. **Uncertainty.** Whether intervals cover independent ages once constraints are one-sided and correspondence itself is uncertain.
5. **Conflicts.** What happens when an upper bound falls below a lower bound of a descendant. In #204 one bound in use was still broken by a factor of 3.4, in a build with noisy ages.
6. **The joint fit.** How far ages between constraints depend on the pure-birth model rather than on data.
7. **Accuracy.** Error against independent trees, per kind of correspondence.
8. **The benchmarks.** Whether each measures what it is used for, as in the table above.

## Implications that need attention

In order of how much depends on them.

**1. The clade definition rules out one reading, but a label is not yet a bound.** We ask TimeTree for the common ancestor of genera A and B on either side of a node. Its answer can be read as the age of the split between A and B, whatever else TimeTree puts inside that clade. The definition above rules that reading out as a reason for a direct calibration. In the clean Iberian build after #210, at least 61 of the 97 `wider` answers were asked only with taxa from within the target node, so there the extra genera come from TimeTree's topology and not from our query.

Such an answer is an upper bound only if its event is demonstrably an ancestor of the target event. That takes more than the label:

- *Nesting is conditional on the target topology.* The bound holds for the backbone as it is: the event TimeTree dated has to be placed in that topology, above the target for an upper bound and below it for a lower one. Where the two topologies contradict each other, that place may not exist, and the relation is then unresolved.
- *Set inclusion on incomplete taxa does not show nesting.* The two sources share only part of their taxa. One list of shared genera can contain another while the full clades overlap, or are the same.
- *TimeTree's age is a summary.* It [collects the estimates](https://timetree.org/faqs) that compare any member of one side of its node with any member of the other, so it can rest on several splits at once.

An established bound includes equality: it still holds if the two events turn out to be the same. That is a reason to prefer a bound over a direct calibration where nesting *or* equality is established and only the choice between them is in doubt. It is no reason to use a bound where the relation itself is in doubt.

**2. The burden of proof decides more than the choice of mode.** The principle asks for correspondence that is established. On the 437 answers above, 103 are a `match` when whole clades are compared and 270 are `unchecked`. Compared on the genera of the run, 222 are a `match`, and another 90 are `probed_outside`. So the share that would be used directly runs from about a quarter to 70%, depending on the evidence asked for; the upper end counts `probed_outside`, which is not established equivalence. In the BOLD build the choice weighs more: 1,831 answers (16%) are a `match` and 4,614 (41%) are `probed_outside`. This standard should be set, with reasons, before its effect on ages is seen.

**3. TimeTree's adjusted times carry dependence and smoothing bias.** Where TimeTree's ancestor is younger than its descendant, smoothing gives both the same time. That does not make it the age of another event: a constrained estimator may assign equal values to two events and still estimate each of them. The concerns are others:

- *Dependence.* The adjusted time of one node also rests on the evidence for its neighbours, while our fit treats every calibration as independent.
- *Smoothing bias.* The time is pulled towards that of the neighbours, by an amount we do not know.
- *Uncertainty.* The interval that sets a calibration's weight is that of the summary, not of the adjusted time.

With `timetree_time.use: replace` the backbone uses the adjusted time where it differs from the summary by more than a factor 1.5: 17 of 387 calibrations in the archived reference run. This is a matter of the statistical model, not of correspondence.

**4. Crown ages of genera can have the same problem, and are not checked for it.** In the reference run, 262 genera take a TimeTree crown age directly. The code calls that age a lower bound in one place (`otol_static`: the species asked about need not span the crown) and an upper bound in another (`dating`). Either can be true, or neither, depending on the genus:

- For 167 of the 245 crowns based on sampled species, the answer rests on fewer species than the run holds (we ask about at most twelve, and TimeTree does not know all of them). That number does not settle the relation: a few species can span the same crown as all of them. The age is a lower bound only if they are shown not to.
- For 17 genera the crown is that of the whole genus instead of the species sampled. It is an upper bound only if the crown of the sampled species is shown to be nested in it, and may be the same event.
- For a genus that is not a natural group, the common ancestor can be far older than any group within it.

So these counts say how many crowns need a check, not how many are wrong. In the BOLD build TimeTree gave 6,025 crown answers, and whether they are of the right group is not checked either.

The plausibility test against the barcodes catches gross cases only. It tests the age, not the correspondence.

**5. Unresolved nodes of the Open Tree are the same problem in another form.** A genus on such a node takes the node's age as its stem, although it may have split off later. That age is an upper bound on the stem, used as an estimate. [#199](https://github.com/naturalis/timegraft/issues/199) is thus partly a calibration question.

**6. Tree sets need a one-sided model of their own.** Replicates now draw every calibration on both sides of its age, so where the age belongs to another event the interval is centred on the age of that event, and more replicates do not help. Switching `mode` to `bound` would not solve this: a bound in use becomes an ordinary calibration that is drawn on both sides, and a bound not in use is not passed on to the replicates. Doubt about correspondence is a source of uncertainty that no replicate draws at present.

**7. One answer is one piece of evidence.** Nested backbone nodes can get the same TimeTree node as their answer. An upper bound on a node already bounds all its descendants, and a lower bound all its ancestors, so repeating it adds nothing and should add no weight. The most informative use of a wider or narrower answer is as a direct calibration of the node it does date, where the backbone has that node.

**8. Following the principle will probably make some ages less certain, and may shift them.** Bounds say less than point ages, so more of the backbone will rest on the pure-birth model, and intervals can be expected to widen. A joint fit does not guarantee that for each node. In which direction ages would shift is not known. `wider` answers far outnumber `narrower` ones, but that does not show a net bias in the ages: the joint fit weighs each answer against its neighbours, and an age labelled `wider` can still be close to that of the target. In #204 the median node age hardly changed between the modes (106 to 109 Ma), but single clades can move far.

**9. Constants fitted to TimeTree ages inherit the problem.** The spread of the calibrations (`interval_sigma_factor`), the shape of the crown draws and the support for the midpoint were set on TimeTree ages without regard to correspondence. They need another look once it is settled.

**10. The principle reaches beyond TimeTree.** It applies equally to literature crown ages, to a dated reference tree ([#118](https://github.com/naturalis/timegraft/issues/118)) and to scoring against independent trees. The root deserves a separate look, because the node check never acts on it and every other age hangs from it. In the reference run its answer is a `match`.

## Open decisions

- *Decided on 29 December 2026 (Rutger Vos):* the standard of evidence for the same clade (2) and for nesting (1). A node divides all taxa into ingroup and outgroup, and two nodes correspond only if these divisions agree for every taxon that both trees hold. One shared taxon on the wrong side rules out direct use. Trying some taxa can disprove a match but never establish one, so `match` and `probed_outside` of the present check do not count as evidence of the same clade. Missing taxa are reported as missing, not as agreement. This needs the topology behind TimeTree's ages, which is now a dependency of the plan. The [calibration gate](../../data/gates/gate-calibration/GATE.md) (draft) works it out.
- Whether crown ages (4) are brought into line together with the backbone or later. The same draft proposes to judge them in the same gate, after the backbone.
- *Decided on 28 December 2026 (Rutger Vos):* the place in the plan. The use of TimeTree ages is settled first, and [Gate 1b](../../data/gates/gate-1b/GATE.md) runs after that, on the adopted calibration.
- The [manuscript](../manuscript/manuscript.md) describes the pipeline as it is, with every answer used directly. Its methods and limitations should state the principle and how far the released trees follow it.

## Where the numbers come from

- **Reference run:** `data/iberia/iberia-reference.tar.gz`. `backbone/node_ages.tsv` (`calibration_age`, `timetree_node_check`), `backbone/crown_ages.tsv` and `provenance.tsv`. This archive predates the outcomes `overlap` and `mismatch`, and the queries of #210.
- **BOLD build and Gate 1 Iberian run:** `data/builds/bold-coi-1/acceptance/README.md` and `2026-12-28/causes_*/answers.tsv` next to it ([#279](https://github.com/naturalis/timegraft/pull/279)). An answer is one that the build recorded, at most one per node.
- **After #210:** `data/iberia/consistency/benchmark/results_204/modes.tsv`. The "at least 61" is the 97 `wider` answers minus all 36 answers of that build that were asked with an enclosing taxon.
- **Code:** `backbone_build._other_node_use` (what each mode does), `replicates` (draws), `otol_static.crown_ages` and `dating.crown_age` (crowns).
