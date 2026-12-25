# Gate 1b: revised methodological freeze for COI

Declared on 25 December 2026 for [#257](https://github.com/naturalis/timegraft/issues/257), before either option it judges existed in code and before any comparison was run. It follows the decision of Rutger Vos of the same day. The judgement goes in `REPORT.md` next to this file.

## What the gate decides

Whether these two options become defaults for COI, each on its own:

- **[#199](https://github.com/naturalis/timegraft/issues/199)**, `backbone_build.polytomies.taxonomy`: genera hanging from an unresolved backbone node are grouped by the Open Tree taxonomy. Values: `off` (frozen), `family`, `family_order` and `all_ranks` (every named rank between genus and the node, so tribes and subfamilies as well).
- **[#151](https://github.com/naturalis/timegraft/issues/151)**, graft units: a genus is split where at least one published phylogeny in the synthesis separates its species. It is never split on taxonomy alone.

The first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) finishes on the settings of [Gate 1](../gate-1/GATE.md) and is the reference. Neither it nor the tag `gate-1` changes, whatever this gate decides.

## Known when declaring

Counts on the archived Iberian reference run (`data/iberia/iberia-reference.tar.gz`, 1,186 genera, 23,150 BINs), made without either option:

- 518 genera with 11,429 BINs hang directly from an unresolved node. `family` would group 34 of them (623 BINs), and `family_order` 45 (811 BINs). 341 (8,467 BINs) hang from a node whose genera are all of one family.
- 149 genera (3,769 BINs) are not a node of the synthesis. 359 BINs in 58 of them have a species outside the place where the genus is grafted.
- The six COI calibration trees in the repository hold five genera with two or more species that are not one clade. They cannot validate #151 on their own, hence rule 5.

No age, tree or score with either option on has been seen.

## Arms

All arms use the same code, records, seeds and starting cache. New TimeTree answers go into one cache that every arm then reads.

| Arm | #199 | #151 |
| --- | --- | --- |
| A0 | `off` | off |
| A1, A2, A3 | `family`, `family_order`, `all_ranks` | off |
| B | `off` | on |
| C | the value chosen by rule 7 | on |

They are run on the Iberian reference data (R = 100, every source on) and on the calibration groups of [#83](https://github.com/naturalis/timegraft/issues/83). Boletales is run for A0 to A3 and reported only. The candidate settings are then run once on BOLD and compared with the first build.

## What is reported for every arm

These effects are described and do not decide by themselves:

- **Topology:** clades shared with A0, genera and BINs that moved, new nodes and graft units.
- **Divergence times:** ratio to A0 of stem and crown ages per genus, by class and by source of the age.
- **Placement:** BINs whose neighbour, attachment or age changes, and BINs set aside by screening.
- **Phylogenetic diversity:** Faith's PD, UniFrac and PhyloSor with intervals, on the Iberian samples and on random samples per class.
- The flag rates of the quality report ([#153](https://github.com/naturalis/timegraft/issues/153)), run time, memory and storage.

## Rules for adoption

An option is a candidate default when it meets every rule that applies to it.

| # | Rule | Pass |
| --- | --- | --- |
| 1 | Off means unchanged | A0 gives the same files as the frozen settings of `gate-1` on the Iberian data, byte for byte, for the point tree and the replicates |
| 2 | Construction | #199: every clade of A0's backbone is in the backbone of A1 to A3. #151: every BIN that enters grafting is in exactly one graft unit, and every genus that is not split is one clade |
| 3 | Release gate, version 3 | every *must* metric that passed at Gate 1 passes again on the candidate settings |
| 4 | Calibrated uncertainty and centre | held-out TimeTree ages within the central 95% in 85% to 98% of cases, on the Iberian backbone and on the calibration groups pooled; the median over backbone nodes of the median replicate age over the point age between 0.95 and 1.05 |
| 5 | Known-answer tests | as defined below |
| 6 | Calibration trees | over the nodes whose age differs from A0, the median error factor is at most 1.05 times that of A0. With fewer than 20 such nodes the rule is inconclusive, and Rutger Vos decides with the other evidence in hand |
| 7 | Which value of #199 | the widest value that meets rules 1 to 6, in the order `family`, `family_order`, `all_ranks` |

If C fails a rule that its parts meet, neither is adopted together with the other until the cause is found. A failed rule leaves that option off, and the result is recorded.

### The known-answer tests (rule 5)

**#199, collapsed nodes.** On the Iberian backbone of A0, a random fifth of the resolved internal nodes below the root is collapsed into their parents, with ten seeds. The tree is then dated again, from the same cache, without the option and with each value.
- Pass: the median absolute log error of the stem ages of the affected genera, against the uncollapsed backbone, is lower with the option in at least 8 of the 10 seeds.
- Pass: at least 90% of the nodes the option creates are compatible with the uncollapsed backbone, pooled over seeds. Compatible means that no clade of the backbone overlaps the new one in part.

**#151, two genera under one name.** Fifty random pairs of genera, each a node of the synthesis with at least two BINs, are given one name, with five seeds. A pair is eligible only where a published phylogeny separates the two.
- Pass: at least 95% of the BINs of the pairs end in a graft unit that holds only BINs of their own genus, pooled over seeds.
- Pass: the median absolute log error of the stem ages of these BINs, against the run with the true names, is lower with the option than without in every seed.
- Pass: no genus that is a node of the synthesis, other than the pairs, is split.

## The independent test trees

They play no part here. No arm is scored on a tree whose set is `test` in `data/validation/split.tsv` before the decision. After it, the test set is scored once, for the first BOLD build and the revised one together, by the metrics of Gate 2 as Gate 1 fixed them. Gate 2 is judged on the build that is released, and the other is reported next to it.

## On passing

1. The adopted values become defaults, with entries in the constants register and the documentation.
2. The commit is tagged (annotated, naming this file and `REPORT.md`), and the first public BOLD release is built from that tag.
3. If neither option is adopted, the settings of `gate-1` stay, and the first build remains the candidate for release.

Changes to this file after its merge are dated and say what was known at the time.
