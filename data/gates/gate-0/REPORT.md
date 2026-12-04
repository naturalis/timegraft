# Gate 0: report

Judgement of the metrics declared in [`GATE.md`](GATE.md) ([#141](https://github.com/naturalis/timegraft/issues/141)), as of 4 December 2026. Metric 5 cannot be judged before TimeTree answers or 31 January 2027, whichever comes first; this report is updated then.

## Summary

| # | Metric | Pass | Result | Judgement |
| --- | --- | --- | --- | --- |
| 1a | Independent COI reference trees, calibration and test sets | at least 10 orders in at least 3 phyla | 17 orders in 4 phyla | **passed** |
| 1b | The same, test set alone | report | 16 orders in 4 phyla | recorded |
| 2a | Independent ITS reference trees, tiers A and B | reported, however few | 3 trees (cand21, cand52, cand53) | **passed** |
| 2b | The same, tier P | report | 0 trees in hand | recorded |
| 3 | Polytomy comparison (#135), framing chosen | reported, and the framing chosen | comparison reported; conditional framing chosen on 4 December 2026 | **passed** |
| 4 | Case-study plan (#139; reworded 4 December 2026) | plan documented and selection criteria fixed | plan merged (PR #186) | **passed** |
| 5 | Rights and licences (#140) | permission, or the fallback chosen, by 31 January 2027 | terms recorded, permission requested, fallback written down | **pending** until TimeTree answers or 31 January 2027 |
| 6 | Pipeline fixes #136, #137, #138 | all three merged | merged (PRs #182, #183, #184) | **passed** |
| 7 | Durations of the remaining phases | report | unchanged | recorded, confirmed |

**The gate is not yet passed.** Every metric but 5 is passed or recorded; metric 5 cannot be judged before TimeTree answers or 31 January 2027. Phase 2 starts now under the change of 4 December 2026 in `GATE.md`, which allows it while metric 5 is pending, provided nothing with TimeTree-derived ages is released (see "Starting phase 2" below). The gate is passed when metric 5 is recorded here.

## Metrics

### 1. Independent reference trees (#24, #176, #179)

Counted on 4 December 2026 with `data/validation/scripts/gate0_metric1.py data/validation`, which applies the five conditions of `GATE.md` to the records in `data/validation/`:

```
Metric 1a (calibration and test sets): 17 orders in 4 phyla
Metric 1b (test set alone): 16 orders in 4 phyla
Waiting on an incomplete record (orders not yet counted): 0
Metric 2a: 3 qualifying of 3 in hand: cand21, cand52, cand53
Metric 2b: 0 qualifying of 0 in hand:
```

- **1a passes.** The 17 orders are in Arthropoda (Coleoptera, Decapoda, Diptera, Hemiptera, Hymenoptera, Mantodea, Odonata, Orthoptera, Scorpiones), Chordata (Apogoniformes, Characiformes, Gobiiformes, Squamata), Cnidaria (Malacalcyonacea, Scleractinia, Scleralcyonacea) and Mollusca (Neogastropoda). When the gate was declared, 4 orders in 2 phyla were known; the threshold was not set to them. The third and fourth phyla came from the search of #179.
- **1b:** the test set alone covers 16 of them; Characiformes is in the calibration set only.
- **2a passes**, as a reported count: three ITS trees qualify. cand52 is tier B on the reading that 5.8S without ITS1 or ITS2 is not ITS in the dated matrix (#176). cand52 is in the calibration set, which is never scored (`GATE.md`), so an accuracy claim for ITS can rest only on the two qualifying test trees, cand21 and cand53, and is limited to what they cover.
- **2b:** no tier P tree is in hand (cand20, cand25 and cand26 are assigned to the test set but not downloaded).

What this does not show: these are counts of trees that may be scored, not scores. No reference tree has been scored against timegraft (#132).

### 3. Polytomy comparison and framing (#135)

The comparison is reported ([`data/iberia/baseline/README.md`](../../iberia/baseline/README.md), PR #178). Its recommendation for the framing is conditional:

- **Standing on the comparison alone:** for Faith's PD across samples spanning many genera, a polytomy tree at timegraft's crown ages ranks samples almost exactly as timegraft does (ρ ≥ 0.96), so the work is not pitched on alpha PD rankings; crown ages and their intervals are what separates a good genus-level tree from a poor one; absolute PD is a property of the release, not the headline.
- **Conditional on [#159](https://github.com/naturalis/timegraft/issues/159):** within congener-rich genera only the barcode subtrees resolve PD and MPD, which is where grafting, beta diversity and the case studies belong, but only if #159 shows the subtrees to be accurate enough against independent trees. If not, the pitch narrows to crown ages and their intervals.

**Decision (Rutger Vos, 4 December 2026):** the conditional framing above is the choice. The work is not pitched on alpha PD rankings; it is pitched on crown ages and their intervals, and, if #159 shows the genus subtrees to be accurate enough against independent trees, on grafting and beta diversity within congener-rich groups. When #159 reports (its Iberian dry run in phase 2, its full results on the BOLD build in phase 3), it decides between the two branches; that outcome is recorded in the roadmap and in #159, and does not reopen this gate.

### 4. Case-study plan (#139)

Passed. [`docs/science/case-studies.md`](../../../docs/science/case-studies.md) (PR #186) fixes the input format, the minimum designs, the taxon scope of each case and six selection criteria before any case-study data is seen. The metric was reworded on 4 December 2026, before #139 reported and with no case-study data in hand (see `GATE.md`). The data intake is #185; the case studies do not hold up phase 2.

### 5. Rights and licences (#140)

Pending. As of 4 December 2026 ([`docs/technical/licences.md`](../../../docs/technical/licences.md), PR #187):

- the published terms of every source are recorded: TimeTree allows personal research and teaching use and does not allow redistribution of its data or their transformations; BOLD's data packages are CC BY-SA 4.0; UNITE and the Catalogue of Life are CC BY 4.0; the Open Tree of Life is CC0;
- TimeTree has been asked for permission to publish cached answers and to release trees with derived ages, under CC BY-SA 4.0 for COI trees; Sudhir Kumar was told that early in the new year is soon enough;
- the TimeTree caches in the repository stay while the request is open, and are removed if it is declined;
- the fallback is written down: unless permission on compatible terms is granted by 31 January 2027, the pipeline is released without TimeTree data.

Judged when TimeTree answers, or on 31 January 2027.

### 6. Pipeline fixes

Passed: #136 (finite saturation factor, PR #182), #137 (constants register, PR #183) and #138 (manuscript on the current pipeline and the reference run, PR #184) are merged. Whole-database builds are not blocked by this metric.

### 7. Durations of the remaining phases

Phase 1 was planned at about two months. Its work was done by 4 December 2026, except the rights, which wait on TimeTree until 31 January 2027 at the latest. The other phases have produced no evidence that changes their estimates (phase 2 three to four months, phase 3 four to six, phase 4 three to four). Two things bear on them:

- the rights decide whether phase 5 can release trees at all, not how long phases 2 to 4 take;
- #159 needs the BOLD build for its full results, so the framing may only be settled in phase 3.

**Confirmed by Rutger Vos on 4 December 2026:** the durations of phases 2 to 4 are unchanged.

## Starting phase 2

`GATE.md` says phase 2 starts when the gate is passed. Its change of 4 December 2026 (decision by Rutger Vos) allows phase 2 to start while metric 5 is pending, as long as every other *must* metric has passed, which they have: metric 5 governs what may be released, not what may be built. Tree sets (#129) and sequence handling (#130) are built and tested in the repository, and **nothing with TimeTree-derived ages is released** before metric 5 is settled.

This report is updated when metric 5 is judged (a reminder is set for 15 January 2027); the gate is then passed in full, or the fallback of `docs/technical/licences.md` is applied and recorded here.
