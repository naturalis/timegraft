# Calibration gate: how TimeTree ages are used

**Draft for review, 28 December 2026.** It is declared once Rutger Vos has approved it and it is on `main`. Until then nothing here is decided except the principle and the order. Changes after that are dated and say what was known at the time.

The [calibration principle](../../../docs/science/calibration-principle.md) (Rutger Vos, 27 December 2026) says what a TimeTree age may be used for. On 28 December he chose to settle its implementation before [Gate 1b](../gate-1b/GATE.md) is run. This file fixes how that implementation is judged, before it is written. The judgement goes in `REPORT.md` next to this file.

## What the gate decides

Whether a new mode of the node check, `ages.node_check.mode: principle`, becomes the default, for the backbone alone or for the backbone and the crown ages of genera.

**The principle is not on trial.** If the implementation fails, it is not adopted until its cause is found and mended. A failure is no evidence for `report`, which uses the ages of other events directly.

The first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) and the tag `gate-1` do not change, whatever comes out.

## Known when declaring

- **Labels of the present check.** In the BOLD build 1,831 of 11,372 answers are `match`, 4,614 `probed_outside`, 3,469 `wider`, 202 `narrower`, 1,121 `overlap` or `mismatch` and 135 `unchecked`. The same counts for Iberia are on the page of the principle.
- **Stability of the older modes** ([#204](../../iberia/consistency/benchmark/results_204/README.md)). None passed its criterion. The median node age hardly changed between them (106 to 109 Ma). Bounds did not always settle, and one in use was broken by a factor of 3.4 in a build with noisy ages.
- **Disagreement with the 2015 TimeTree of Life** ([#118](https://github.com/naturalis/timegraft/issues/118)). It held 29% of the Iberian genera in a usable way. Of the 300 backbone nodes it could be compared with, 170 matched and 130 conflicted.
- No age, tree or score under the rules below has been seen.

## The standard of evidence

A relation is *established* when it meets the conditions below. Everything else is *unresolved*.

**What is compared.** The target clade is the whole clade of the backbone node in the Open Tree synthesis, not the genera that happen to be in the run. It is compared with TimeTree's node on the taxa that both sources hold (*shared taxa*). A taxon is inside TimeTree's node when adding it to the query leaves TimeTree's own node id (`mrca_ttid`) unchanged, or when TimeTree's tree, if we get it, shows it there. A shared NCBI lineage alone shows neither.

| Relation | Conditions | Use |
| --- | --- | --- |
| **Exact** | Two or more child clades of the target have a taxon inside TimeTree's node. No shared taxon of the target that was tried is outside it. No shared taxon from outside the target that was tried is inside it. Both kinds were tried as set out below | Direct calibration |
| **Wider** | As for exact, but at least one shared taxon from outside the target is inside TimeTree's node | Upper bound |
| **Narrower** | At least one shared taxon of the target is outside TimeTree's node, and no shared taxon from outside the target that was tried is inside it | Lower bound |
| **Unresolved** | Anything else: taxa of the target outside *and* others inside, too few taxa to try, answers that lose or replace a taxon found before | Not used |

**What has to be tried.**

- *Inside the target:* every child clade with a shared taxon, and at least three taxa besides those of the first query, spread over the child clades. If fewer are shared, all of them.
- *Outside the target:* at least three taxa from the nearest clades around it that hold shared taxa, nearest first, spread over their subclades. They come from the whole synthesis, so the root of the backbone has them too. If fewer are shared, all of them, and at least one.
- *Unresolved target nodes:* the ancestor of a few children of a polytomy need not be the ancestor of all of them. A polytomy is therefore exact only if every child clade with a shared taxon was tried. Otherwise the answer is a lower bound at most.

The number three is a starting value. It may be raised on the development cases of rule 2, and is then fixed before the evaluation cases are drawn.

**There are no exceptions.** The root follows the same rule. If its answer is not exact, the run stops and asks for a configured root age with its source. Configured and literature ages need a recorded relation too.

**With a TimeTree tree.** If TimeTree provides a subtree with the content of its nodes, membership is read from it for all shared taxa, and the numbers above no longer matter. The table stays the same. A change of source is a dated amendment, made before anything is judged.

## How the ages are fitted

- **Bounds are one-sided and soft.** An age on the allowed side costs nothing. Beyond the bound it costs what a direct calibration of the same uncertainty would, with the same down-weighting of outliers.
- **All ages are fitted jointly,** direct calibrations and bounds in one problem, not by adding and releasing bounds in rounds.
- **Interpolated nodes respect the bounds** on them, on their ancestors and on their descendants.
- **One answer counts once.** When several nodes get the same TimeTree node, an exact relation takes precedence. Otherwise an upper bound is kept at the oldest of them and a lower bound at the youngest, since the order of ages carries it to the rest.
- **Replicates draw the bound, not a two-sided age.** In each replicate the age behind a bound is drawn from its uncertainty and then applied on one side.
- **What is not modelled:** doubt about the relation itself, and dependence between TimeTree's own ages. Both are stated as limitations, and the first is probed by a sensitivity run.

## Arms

| Arm | Backbone | Crown ages of genera |
| --- | --- | --- |
| R | `report` (frozen) | as frozen |
| P | `principle` | as frozen |
| PC | `principle` | `principle` |

For PC, a crown answer is compared with the crown of the sampled species in the same way: other species of the genus are the taxa inside, and species of the nearest other genera those outside. A genus whose sampled species are not one clade in the synthesis gets no direct crown calibration.

All arms run on the Iberian records of Gate 1 and on the calibration groups of [#83](https://github.com/naturalis/timegraft/issues/83), with R = 100 and every source of uncertainty on, from one commit and one locked cache. The starting cache is that of the Gate 1 tree sets, as pinned for Gate 1b. New questions are asked once and added, and no existing answer is replaced. Everything judged runs without network access. Cases and the checksum of the cache are committed under `pinned/` before anything is judged.

**Sensitivity, reported only:** P with `probed_outside` answers of the present check also used directly, and P with every bound left out.

## Rules for adoption

P is judged first. PC is judged on the same rules, and is adopted only if P passes.

| # | Rule | Pass |
| --- | --- | --- |
| 1 | Off means unchanged | R gives the files of the Gate 1 tree set byte for byte, apart from recorded run times |
| 2 | Relations are right | the known-answer test of relations, below |
| 3 | Ages are better where relations differ | the known-answer test of ages, below |
| 4 | The fit is sound | in every build the fit reaches its optimum (checked against its optimality conditions), no bound pulls an age that is on its allowed side, and every bound broken by more than three times its uncertainty is flagged as an outlier |
| 5 | Sound tree sets | as rule 2 of Gate 1b: complete, every BIN once, dated and reproducible. *Centred* is judged on nodes with an exact calibration only (median ratio of replicate to point age between 0.95 and 1.05) and reported for the others |
| 6 | Calibrated uncertainty | exact ages that were held out lie within the central 95% in 85% to 98% of cases, on the Iberian backbone and on the calibration groups pooled. Each needs at least 30 held-out nodes, otherwise it is inconclusive |
| 7 | A full backbone | the backbone of all of BOLD is built, with every new question answered, and dated without a failure |

An inconclusive result is not a pass. Rutger Vos then decides, and the reasons go in `REPORT.md` with a date.

### The known-answer test of relations (rule 2)

A stand-in for TimeTree answers the same queries from a tree whose content is known, so the true relation of every node is known as well. No request goes to TimeTree.

- **The answering tree** is the Iberian backbone, extended with the synthesis around it, and changed on purpose. Genera are moved to a nearby clade, and genera are then left out at random. The stand-in returns node ids, recognised taxa and names as TimeTree does. The classifier sees nothing else.
- **The truth** is the relation between the two full sets of taxa, before any were left out.
- **Settings:** 30%, 50% and 80% of the genera kept, crossed with enough moves for 10%, 25% and 45% of the nodes to conflict. The outer values bracket what the 2015 tree showed.
- **Seeds:** 1 to 5 for development and 101 to 110 for the evaluation, which is run once.
- **Pass:** pooled over the evaluation seeds, at least 95% of the relations called exact are exact, and at least 95% of the bounds have the right direction, in each of the nine settings. An answer that is in truth exact counts as right for either bound, since a bound includes equality. A label with fewer than 100 cases in a setting is inconclusive there.
- **Reported:** how many true exact relations are found, errors by size of the clade and by number of taxa tried, and the same figures for the present labels `match` and `probed_outside`.

### The known-answer test of ages (rule 3)

- **True ages** are drawn on the Iberian backbone under the pure-birth model, with the root fixed. The stand-in of rule 2 gives each answer the true age of *its own* node, times an error with the spread that the pipeline assumes. The setting is 50% of the genera and 25% of the nodes in conflict, with seeds 201 to 210.
- **Pass:** over the nodes whose answer is of another event, the median absolute log error is lower with `principle` than with `report` in at least 8 of the 10 seeds.
- **Pass:** over all nodes, it is at most 1.05 times that of `report`, pooled over the seeds.
- **Pass:** the central 95% of the replicates hold the true age in 85% to 98% of cases, over all nodes and over the nodes with only a bound, both pooled.
- **Reported:** the same for interpolated nodes, and with a tree that is not pure-birth.

## What is reported and can stop the gate

These do not decide by themselves. Beyond the stated limit the cause is found and written up, and Rutger Vos decides before anything is adopted.

| Measure | Limit |
| --- | --- |
| Error against the calibration trees, on the targets of Gate 1b rule 6 that the arm recovers | median error factor more than 1.05 times that of R |
| Half of the genera dropped: shared clades that go from one established relation to *another* | more than 1% |
| The same: shared clades that go from established to unresolved, or back | none; counted apart |
| Bounds on held-out exact nodes: how often, and by how much, they are broken | more than 10% broken beyond their uncertainty |
| Stability metrics 5a to 5f, 6c and 6f of the release gate | none; reported next to R |

**Stability is not a rule here.** It was what kept `report` in [#108](https://github.com/naturalis/timegraft/issues/108) and [#204](https://github.com/naturalis/timegraft/pull/204). A wrong calibration used consistently is stable, so stability cannot decide which event an age belongs to.

**Also reported:** the share of nodes per relation, for Iberia, the calibration groups and BOLD. The ratio of stem and crown ages to R, per class. Faith's PD, MPD and UniFrac with intervals, on the samples of Gate 1b. Run time, and the number of questions to TimeTree.

The test trees (`set` = `test` in `data/validation/split.tsv`) play no part. No arm is scored on them.

## Outcomes

| P | PC | Next |
| --- | --- | --- |
| passes | passes | PC becomes the reference of Gate 1b |
| passes | fails | P becomes the reference of Gate 1b. Crown ages stay as frozen, with the limitation stated |
| fails or inconclusive | not judged | Not adopted. The cause is found and a dated amendment reviewed. If that is not done by 5 February 2027, Rutger Vos decides whether Gate 1b runs on `report` with that limitation stated, or waits |

Passing does not make a release by itself. The adopted mode enters the one candidate that Gate 1b names, and that candidate is built for all of BOLD and tagged there.

## Order of work

1. This file on `main`.
2. The classifier, the stand-in and the one-sided fit as options, off by default. Development on seeds 1 to 5 only.
3. The numbers of the standard fixed. Then the evaluation of rules 2 and 3, before any age under `principle` is computed on real answers.
4. The new questions to TimeTree, asked once. For all of BOLD this may be several per answer, so tens of thousands. TimeTree is told beforehand.
5. Cache and cases pinned, the arms judged, `REPORT.md`.
