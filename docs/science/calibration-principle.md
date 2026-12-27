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

The settings frozen at [Gate 1](../../data/gates/gate-1/GATE.md) do not follow the principle. The node check ([#108](https://github.com/naturalis/timegraft/issues/108)) records whether each TimeTree answer dates the intended node, but with `ages.node_check.mode: report` every answer is a direct calibration whatever the outcome.

This was once different. `reject` was the default until the release gate of #108 failed on metric 6f, a stability metric, and the default became `report` ([record](../../data/iberia/consistency/benchmark/results_108/README.md)). [#204](https://github.com/naturalis/timegraft/pull/204) then compared ten treatments on stability, none met the criterion, and `report` stayed ([record](../../data/iberia/consistency/benchmark/results_204/README.md)). Those results stand as measurements of stability. Under the principle they are not a reason to prefer `report`.

How many answers it concerns, on the Iberian data:

| | Direct calibrations of the archived reference run | All answers after the new queries of [#210](https://github.com/naturalis/timegraft/issues/210) (`results_204`, clean build) |
| --- | --- | --- |
| Total | 387 | 437 |
| `match` | 222 | 222 |
| `probed_outside` (passed a few probes) | 87 | 90 |
| `wider` | 42 | 97 |
| `narrower` | 19 | 12 |
| `overlap`, `mismatch` (no direction) | not told apart then | 11 |
| `unchecked` | 17 | 5 |

The columns count different things: an answer equal to that of an ancestor is no calibration of its own. In the reference run, 61 of 387 calibrations (16%) carry the age of a wider or narrower node. They are the stem node of 61 of 1,186 genera, with 820 of 23,150 BINs. Interpolated nodes next to them are affected as well, which is not counted here.

**The BOLD build** ([#152](https://github.com/naturalis/timegraft/issues/152)) probably has a larger share, but the exact figure is not known yet. Its quality report counts 4,901 flags on TimeTree answers, next to 9,165 backbone nodes and 4,335 genus crowns that TimeTree dates: 36 per 100, against 20 per 100 for the Gate 1 Iberian run counted in the same way (126 over 369 and 257). These counts cannot be compared with the 16% above: they also hold outliers of the fit, crowns that are too young, and flagged answers that no node was dated with. Its `node_ages.tsv` gives the split per outcome without a new run.

What each mode does, against the principle:

| Outcome | Principle | `report` (frozen) | `downweight` | `bound` | `reject` |
| --- | --- | --- | --- | --- | --- |
| `wider`, `narrower` | one-sided constraint | direct | direct, weaker | one-sided | not used |
| `overlap`, `mismatch` | not used | direct | direct, weaker | **direct, weaker** | not used |
| `unchecked` | not used | direct | direct | **direct** | **direct** |

**No existing mode follows the principle completely.** `bound` comes closest, but still calibrates with answers that have no established correspondence. `reject` breaks it only for `unchecked` answers, and leaves the information in the bounds unused. A larger sigma is no remedy: it says that an age is less certain, not that it belongs to another event.

## The gate criteria, reassessed

No gate file changes with this page, and no verdict already given. "Correspondence" below stands for any choice about which node an age belongs to and how it may be used.

| Criterion | What it can still decide | What it cannot decide |
| --- | --- | --- |
| Release gate 5a to 5f, 6c, 6f; the criterion of #204 (stability under dropped genera or noisy ages) | Whether the implementation is consistent. 5c and 5d compare the same common ancestor in both trees. The event does not change when genera are dropped, so neither should its correspondence: a switch is a fault worth finding | Whether non-equivalent ages may be used directly. A failure calls for an investigation, not a return to `report` |
| Release gate 2a, 2b (residuals of the calibrations) | Internal conflict, within one set of calibrations | A comparison of treatments that use different calibrations |
| Release gate 4a, 4b; Gate 1 metric 3; Gate 1b rule 4 (held-out TimeTree ages) | Prediction and coverage at nodes with established correspondence | Accuracy at the others: there the "truth" is the age of another event. As computed, they include such nodes. Held-out bounds need another score: how often, and by how much, they are broken |
| Gate 1 metrics 2a, 2b, 4 to 8 (produced, reproducible, method rule, cost, no test trees used, register, tests) | Unaffected | |
| Gate 1 metric 2c (iii) (the point age is the median of the replicates) | Unaffected for direct calibrations | With one-sided constraints the median need not equal the point age, so what "centred" means has to be stated first |
| Gate 1b rule 3 (the release gate again) | As above | It carries the stability metrics over as *must* metrics, which would again let them veto a treatment of correspondence. That does not matter for [#199](https://github.com/naturalis/timegraft/issues/199) and [#151](https://github.com/naturalis/timegraft/issues/151) themselves, but this rule should not be copied unchanged into a gate on calibration |
| Gate 1b rule 6 (ages against the calibration trees) | Error at clades that the arm recovers | It scores every target at the common ancestor of its BINs, also where that clade is not recovered. There the ancestor holds other species too, and may be another event. Reporting recovered and unrecovered targets apart would show how much this matters |
| Gate 2, G2.1 and G2.2 (coverage and error against independent trees) | The best evidence on accuracy available. The verdict is already on matching nodes only (decision of 25 December 2026) | G2.2 reports error by source of the age. Reporting it by correspondence as well (exact, wider, narrower, unresolved) would test the implementation directly. That has to be declared before the trees are scored |

## What still needs empirical validation

1. **Establishing correspondence.** How often are `match`, `wider` and `narrower` right? This needs cases with a known answer, such as a dated reference tree whose nodes are known, with taxa removed and moved on purpose. The three probes per answer and the `tolerance` of 0.1 are conventions, not measured error rates.
2. **Independence of the sample.** The same two nodes should get the same outcome whatever genera a run holds. Comparing whole clades (`basis: clade`) comes close, but leaves most answers undecided.
3. **The form of the constraint.** How soft a bound is, and what the age does away from the bound.
4. **Uncertainty.** Whether intervals cover independent ages once constraints are one-sided and correspondence itself is uncertain.
5. **Conflicts.** What happens when an upper bound falls below a lower bound of a descendant. In #204 one bound in use was still broken by a factor of 3.4, in a build with noisy ages.
6. **The joint fit.** How far ages between constraints depend on the pure-birth model rather than on data.
7. **Accuracy.** Error against independent trees, per kind of correspondence.
8. **The benchmarks.** Whether each measures what it is used for, as in the table above.

## Implications that need attention

In order of how much depends on them.

**1. Defining the event by its clade settles most `wider` answers, and leaves two points.** We ask TimeTree for the common ancestor of genera A and B on either side of a node. Its answer can be read as the age of the split between A and B, whatever else TimeTree puts inside that clade. The definition above rules that reading out: if TimeTree's node holds the whole target clade and also genus C, which the Open Tree puts outside, its age is an upper bound.

- *How often it matters.* At least 61 of the 97 `wider` answers above were asked only with taxa from within the target node, so the extra genera come from TimeTree's topology and not from our query. On the other reading these could have stayed direct calibrations.
- *Why it is also the safer reading.* TimeTree [collects the estimates](https://timetree.org/faqs) that compare any member of one side of its node with any member of the other, so the age can rest partly or wholly on the split between A and C. And a clade that holds all taxa of another is at least as old in any one tree, possibly equally old, so an upper bound still holds where the two events turn out to be the same. A direct calibration has no such protection.
- *Still to be set.* Clades can only be compared on the taxa both sources hold, since a difference in sampling alone is not another event. How doubt between "exact" and "directional" is treated is open; the proposal is to use the bound, for the reason just given.

One condition remains: all of this takes the backbone as true. Where the Open Tree is wrong and TimeTree right, the target event never took place, and no treatment of the age repairs that.

**2. The burden of proof decides more than the choice of mode.** The principle asks for correspondence that is established. On the 437 answers above, 103 are a `match` when whole clades are compared and 270 are `unchecked`. Compared on the genera of the run, 222 are a `match` and another 90 passed a few probes. So between about a quarter and 70% of the answers qualify as direct calibrations, depending on the evidence asked for. This standard should be set, with reasons, before its effect on ages is seen.

**3. TimeTree's adjusted times can break the principle at a node that corresponds exactly.** Where TimeTree's ancestor is younger than its descendant, smoothing gives both one shared time, so that time is no longer an estimate of one event. With `timetree_time.use: replace` the backbone uses the adjusted time where it differs from the summary by more than a factor 1.5: 17 of 387 calibrations in the reference run, 10 of them a `match`. The summary is not free of trouble there either, since it conflicts with its neighbours.

**4. Crown ages of genera have the same problem, and no check at all.** In the reference run, 262 genera take a TimeTree crown age directly. The code calls that age a lower bound in one place (`otol_static`: the species asked about need not span the crown) and an upper bound in another (`dating`). Both can be true, for different genera:

- For 167 of the 245 crowns based on sampled species, the answer rests on fewer species than the run holds (we ask about at most twelve, and TimeTree does not know all of them). Unless those span the crown, the age is a lower bound.
- For 17 genera the crown is that of the whole genus instead of the species sampled, which points to an upper bound.
- For a genus that is not a natural group, the common ancestor can be far older than any group within it.

The plausibility test against the barcodes catches gross cases only. It tests the age, not the correspondence.

**5. Unresolved nodes of the Open Tree are the same problem in another form.** A genus on such a node takes the node's age as its stem, although it may have split off later. That age is an upper bound on the stem, used as an estimate. [#199](https://github.com/naturalis/timegraft/issues/199) is thus partly a calibration question.

**6. Tree sets need a one-sided model of their own.** Replicates now draw every calibration on both sides of its age, so where the age belongs to another event the interval is centred on the wrong value, and more replicates do not help. Switching `mode` to `bound` would not solve this: a bound in use becomes an ordinary calibration that is drawn on both sides, and a bound not in use is not passed on to the replicates. Doubt about correspondence is a source of uncertainty that no replicate draws at present.

**7. One answer is one piece of evidence.** Nested backbone nodes can get the same TimeTree node as their answer. An upper bound on a node already bounds all its descendants, and a lower bound all its ancestors, so repeating it adds nothing and should add no weight. The most informative use of a wider or narrower answer is as a direct calibration of the node it does date, where the backbone has that node.

**8. Following the principle makes some ages less certain, and may shift them.** Bounds say less than point ages, so more of the backbone will rest on the pure-birth model, and intervals should widen. Wider answers outnumber narrower ones (97 against 12), so at present more nodes are likely to be too old than too young. In #204 the median node age hardly changed between the modes (106 to 109 Ma), but single clades can move far.

**9. Constants fitted to TimeTree ages inherit the problem.** The spread of the calibrations (`interval_sigma_factor`), the shape of the crown draws and the support for the midpoint were set on TimeTree ages without regard to correspondence. They need another look once it is settled.

**10. The principle reaches beyond TimeTree.** It applies equally to literature crown ages, to a dated reference tree ([#118](https://github.com/naturalis/timegraft/issues/118)) and to scoring against independent trees. The root deserves a separate look, because the node check never acts on it and every other age hangs from it. In the reference run its answer is a `match`.

## Open decisions

- The standard of evidence for the same clade (2), and whether doubt between exact and directional is treated as a bound (1).
- Whether crown ages (4) are brought into line together with the backbone or later.
- The place in the plan. Gate 1b judges [#199](https://github.com/naturalis/timegraft/issues/199) and [#151](https://github.com/naturalis/timegraft/issues/151) on backbones dated with `report`. If the calibrations change afterwards, its results on ages may have to be checked again before a public release.
- The [manuscript](../manuscript/manuscript.md) describes the pipeline as it is, with every answer used directly. Its methods and limitations should state the principle and how far the released trees follow it.

## Where the numbers come from

- **Reference run:** `data/iberia/iberia-reference.tar.gz`. `backbone/node_ages.tsv` (`calibration_age`, `timetree_node_check`), `backbone/crown_ages.tsv` and `provenance.tsv`. This archive predates the outcomes `overlap` and `mismatch`, and the queries of #210.
- **After #210:** `data/iberia/consistency/benchmark/results_204/modes.tsv`. The "at least 61" is the 97 `wider` answers minus all 36 answers of that build that were asked with an enclosing taxon.
- **Code:** `backbone_build._other_node_use` (what each mode does), `replicates` (draws), `otol_static.crown_ages` and `dating.crown_age` (crowns).
