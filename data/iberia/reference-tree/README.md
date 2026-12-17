# The backbone matched against a dated reference tree (#118)

Step 3 of [#108](https://github.com/naturalis/timegraft/issues/108): date backbone nodes from TimeTree's own tree, matched node by node by the genera they hold, instead of from `mrca` answers checked after the fact. The method is `backbone_build.reference` (`timegraft.ttmatch`; see [provenance](../../../docs/technical/provenance.md#backbone-ages-from-a-reference-tree)).

## The reference trees

TimeTree has not answered the request for its current tree (23 November 2026). Until it does, the reference is the TimeTree of Life of Hedges et al. (2015), from <https://www.biodiversitycenter.org/ttol>:

- `1.TTOL_all_unsmoothed.nwk`: the summary times, with polytomies; the `raw` tree;
- `2.TTOL_all_smoothed.nwk`: smoothed to be ultrametric, polytomies resolved by random placement; the `adjusted` tree.

The site names no licence ("All Rights Reserved"), and TimeTree's terms do not allow redistributing its data, so the trees are not kept in this repository; whether derived values can be is part of #140. Put them in `resources/ttol/` (not tracked).

## Matching the reference run

```bash
tar xzf data/iberia/iberia-reference.tar.gz -C /tmp/iberia-reference ./backbone/
PYTHONPATH=src python data/iberia/reference-tree/match.py /tmp/iberia-reference/backbone \
    resources/ttol/1.TTOL_all_unsmoothed.nwk resources/ttol/2.TTOL_all_smoothed.nwk data/iberia/reference-tree/results
```

This matches every node of the reference run's backbone without rebuilding it, and sets the outcome against how the run dated the node: the calibration of step 2 and the node check of #108. `results/summary.md` gives the coverage of the reference, the nodes by outcome, how the reference times agree with the calibrations, how each outcome of the node check fares, and the test cases of #118 (the shrimp stem of #78, the annelid node, the nested gadiform nodes, the unchecked answers); `results/nodes.tsv` has every node, with the reference's times; it stays local (not tracked) until #140 settles what may be kept, and only the aggregate `summary.md` is committed.

The comparison on the gate's metrics (`results_108` of the benchmark: conflict, hold-out, robustness to noisy ages) follows with backbone builds under `reference.mode: match` and `only`, once the coverage is known.

Matched against the backbone itself, every node matches at its own age, as a check of the script.

## Result against the 2015 trees (12 December 2026)

`results/summary.md`. In short, the 2015 tree cannot replace step 2:

- **Coverage is low.** 344 of the run's 1,186 genera (29%) can be used; the 2015 tree is thin on marine invertebrates. Of 784 backbone nodes, 170 match, 130 conflict, and 484 cannot be tested. It has almost no polytomies (18 in 100,890 nodes), so no node comes out `unresolved`.
- **Its times are older than TimeTree's current answers.** For the 143 matched nodes with a calibration in the run, the 2015 time over the calibration has a median of 1.14, and 31 differ by more than a factor 1.5, 27 of them older (the eels: 200 Ma against 101). Mixing its times with current answers would make the backbone inconsistent.
- **It dates few of the nodes step 2 rejects.** Of the 99 answers dating a wider node, 9 match; of 19 dating a narrower one, 8. The test cases do not resolve: the shrimp stem and the annelid node are untestable (the reference lacks those genera), and of the five nested gadiform nodes one matches, two conflict and two are untestable.
- **Homonyms had to be screened out.** Before the screen, the snailfish *Liparis* matched the orchid *Liparis* and dated the vertebrate nodes above it at 1,514 Ma; three genera are now left out as misplaced and six as scattered.
