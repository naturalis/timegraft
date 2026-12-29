# Roadmap

Where timegraft stands, where it is going, and how we will know it has got there. Each item links to its issue, where the details and discussion live; each epic links to its child issues.

## Where this is going

timegraft started as a way to date the barcode reference library of one region. The aim now is the **standard dated reference tree for metabarcoding of animals and fungi**:

1. **Tree sets, not a point estimate.** About 100 dated trees per release, as Jetz et al. (2012) did for birds, each one draw from the uncertainty in TimeTree's ages, the Open Tree of Life's topology, the genus trees and the interpolations.
2. **Whole databases.** Tree sets for all of BOLD (COI, about a million BINs) and all of UNITE (ITS), released alongside those databases.
3. **Sequence handling that adapts to the data.** Alignments and maximum-likelihood trees under the best-fit model where sequences allow it, alignment-free k-mer distances otherwise, including ITS.
4. **Validation against fresh, independent trees.** Published trees newer than the latest TimeTree and Open Tree releases, built on other markers and other calibrations, used to score topologies, ages and the honesty of the intervals.
5. **Tools.** Subtrees for a list of taxa, grafting of new sequences into them, and PD metrics with intervals, in Bioconda and Galaxy first, then QIIME 2 and R.
6. **Two case studies.** COI metabarcoding of coastal and aquatic meiofauna (UMinho, CBMA) and soil fungal ITS (eDentity), looking for clusters of samples in UniFrac space that taxonomy alone and a polytomy tree do not show.
7. **A consortium paper** with the groups behind TimeTree, the Open Tree of Life, BOLD, UNITE and the case studies.

### How we will know we are there

An adversarial review on 21 November 2026 rated the pipeline about 6 out of 10 as a methods paper: strong engineering and provenance, but validated only against its own sources, one tree per run, and shown only on regional data. The steps beyond that:

| Score | What a referee or user sees | Requires |
| --- | --- | --- |
| 8 | A sound BOLD tree set with honest validation | Gates 0 to 2 pass for COI; tree sets released with quality reports; the polytomy comparison reported, whatever it shows; tools usable in Bioconda and Galaxy |
| 9 | Intervals that hold up and grafting that works | Intervals contain about 95% of independent ages; grafting accuracy stated and useful (Gate 3); genus-level subtrees beat polytomies within congener-rich genera; one case study shows a changed conclusion |
| 10 | The default dated tree for metabarcoding of animals and fungi | All of 9, plus the UNITE tree set, trees shipped with BOLD and UNITE releases, a funded rebuild per release, the consortium paper, and use by groups beyond the authors |

The step from 8 to 9 is in the results; the step from 9 to 10 is in distribution, upkeep and the consortium. The review's twelve findings, and where each is dealt with, are listed at the end of this page.

## The plan at a glance

Seven epics carry the plan, one per phase or part. Each ends in a gate written down in a committed file before its results exist, as for the consistency layer ([#56](https://github.com/naturalis/timegraft/issues/56)). Durations are rough, assume current staffing, and are revisited at Gate 0; about 14 to 18 months to the first BOLD and UNITE releases.

```mermaid
flowchart TD
    P1["Phase 1, about 2 months<br/>Ready to build (#128)<br/>independent test trees, polytomy comparison,<br/>case-study plan, rights, pipeline fixes"]
    G0{{"Gate 0: framing chosen, test trees fixed,<br/>rights settled or fallback chosen"}}
    P2["Phase 2, about 3 to 4 months<br/>Tree sets (#129) and sequence handling (#130)<br/>on Iberia and an eDentity subset;<br/>per-class thresholds and backbone dating (#131)"]
    G1{{"Gate 1: freeze; settings tagged before whole-database<br/>trees are built or scored"}}
    P3["Phase 3, about 4 to 6 months<br/>BOLD tree set (#131), scored against<br/>independent trees (#132); first tools (#133)"]
    G2{{"Gates 2 and 3: accuracy, intervals and grafting hold up"}}
    P4["Phase 4, about 3 to 4 months<br/>UNITE tree set (#131), scored (#132)"]
    G4{{"Gate 4: ITS scored and released"}}
    P5["Phase 5, from the first BOLD release<br/>releases with BOLD and UNITE, tools in QIIME 2 and R,<br/>case studies (#134), consortium paper"]
    P1 --> G0 --> P2 --> G1 --> P3 --> G2 --> P4 --> G4 --> P5
```

| Epic | Plan part | Gate | Work goes |
| --- | --- | --- | --- |
| [#128](https://github.com/naturalis/timegraft/issues/128) Ready to build | phase 1 | Gate 0 ([#141](https://github.com/naturalis/timegraft/issues/141)) | own branches from `main` |
| [#129](https://github.com/naturalis/timegraft/issues/129) Tree sets | part 1 | Gate 1 ([#147](https://github.com/naturalis/timegraft/issues/147)), shared with [#130](https://github.com/naturalis/timegraft/issues/130) | epic branch, merged after the gate |
| [#130](https://github.com/naturalis/timegraft/issues/130) Sequence handling that adapts to the data | part 3 | Gate 1 | epic branch, merged after the gate |
| [#131](https://github.com/naturalis/timegraft/issues/131) Whole databases | part 2 | first BOLD and UNITE releases | gated route for issues that change trees, own branches otherwise |
| [#132](https://github.com/naturalis/timegraft/issues/132) Validation | part 4 | Gate 2 ([#161](https://github.com/naturalis/timegraft/issues/161)), Gate 4 ([#162](https://github.com/naturalis/timegraft/issues/162)) | own branches from `main` |
| [#133](https://github.com/naturalis/timegraft/issues/133) Tools | part 5 | Gate 3 ([#168](https://github.com/naturalis/timegraft/issues/168)) | own branches from `main` |
| [#134](https://github.com/naturalis/timegraft/issues/134) Case studies | part 6 | results for the paper | own branches from `main` |

## Done

- Reference units from record tables and BOLD data packages (TSV and Parquet), with marker filters, a genetic code per record ([#22](https://github.com/naturalis/timegraft/issues/22)) and one representative per unit
- Dated genus-level backbone from Open Tree of Life release files and TimeTree; undated nodes placed by a pure-birth model on clade sizes in the synthesis ([#16](https://github.com/naturalis/timegraft/issues/16); [results](../science/results/2026-11-interpolation.md))
- One dated subtree per genus (K2P or k-mer distances, BioNJ, tolerant outgroup rooting with the root uncertainty recorded, mean path length or LSD2), grafted onto the backbone ([#19](https://github.com/naturalis/timegraft/issues/19), [#34](https://github.com/naturalis/timegraft/issues/34))
- Crown ages as a range, from a barcode minimum to TimeTree and the stem age, with the bounds recorded and diversity reported at both ([#36](https://github.com/naturalis/timegraft/issues/36), [#42](https://github.com/naturalis/timegraft/issues/42); [results](../science/results/2026-11-dating.md)). Penalised likelihood and rates fitted to TimeTree were tested and not adopted ([#18](https://github.com/naturalis/timegraft/issues/18)); a table for literature crown ages is in place, but filling it systematically was not pursued ([#17](https://github.com/naturalis/timegraft/issues/17))
- Screening of reference units that do not fit their genus, before genus subtrees are built ([#38](https://github.com/naturalis/timegraft/issues/38); [results](../science/results/2026-11-screening.md))
- Placement of units without a genus and of metabarcoding ASVs; Faith's PD, MPD, UniFrac and PhyloSor; validation of barcode distances against a reference tree
- **The consistency layer** ([epic #46](https://github.com/naturalis/timegraft/issues/46), merged in November 2026): checks and corrections between the inputs and the dated tree.
  - Evidence and provenance behind every backbone age ([#47](https://github.com/naturalis/timegraft/issues/47)).
  - The Catalogue of Life as identifier hub ([#48](https://github.com/naturalis/timegraft/issues/48)).
  - Placement concordance checks and re-anchoring of misplaced genera, which fixes *Onchidella* ([#49](https://github.com/naturalis/timegraft/issues/49), [#50](https://github.com/naturalis/timegraft/issues/50)).
  - Majority-clade anchoring ([#51](https://github.com/naturalis/timegraft/issues/51)).
  - A weighted fit of backbone ages ([#52](https://github.com/naturalis/timegraft/issues/52)) and re-queries of conflicting nodes ([#53](https://github.com/naturalis/timegraft/issues/53)).
  - TimeTree crowns of the sampled species with a plausibility test ([#54](https://github.com/naturalis/timegraft/issues/54)).
  - Wider screening with reasons, codon and relative-rate diagnostics ([#55](https://github.com/naturalis/timegraft/issues/55)).
  - A release gate on the Iberian run passed 25 of 28 metrics ([#56](https://github.com/naturalis/timegraft/issues/56); [report](../../data/iberia/consistency/benchmark/REPORT.md)).
- **Follow-ups of the consistency layer** ([epic #89](https://github.com/naturalis/timegraft/issues/89)), done so far:
  - Correction of misplaced genera: only the genus's own species go to TimeTree after re-anchoring, a moved genus is attached within its target family, found by name where OTT gave its name to another taxon, and the lineage check flags on its own at class level or above ([#69](https://github.com/naturalis/timegraft/issues/69), [#70](https://github.com/naturalis/timegraft/issues/70), [#101](https://github.com/naturalis/timegraft/issues/101), [#71](https://github.com/naturalis/timegraft/issues/71)).
  - Memory: the synthesis annotations are read only for the nodes needed ([#72](https://github.com/naturalis/timegraft/issues/72)).
  - Rooting and screening: the rooting effect of the screening fix measured, the long-branch figures redone, and long branches set aside by default ([#75](https://github.com/naturalis/timegraft/issues/75), [#76](https://github.com/naturalis/timegraft/issues/76), [#73](https://github.com/naturalis/timegraft/issues/73)); the second screening search made cheaper ([#85](https://github.com/naturalis/timegraft/issues/85)).
  - Traceability: what changed each node age is recorded ([#84](https://github.com/naturalis/timegraft/issues/84)); the TimeTree cache of the benchmark is kept for offline reruns ([#87](https://github.com/naturalis/timegraft/issues/87)).
  - Re-querying of conflicting nodes kept as a diagnostic only ([#86](https://github.com/naturalis/timegraft/issues/86)); a midpoint crown age is bounded by the barcodes where only the stem bounds it ([#79](https://github.com/naturalis/timegraft/issues/79)).
  - Backbone calibrations use TimeTree's adjusted time where it contradicts the raw one, and record whether a TimeTree answer dates the intended node; the check reports by default and does not reject, since rejecting made ages depend on which genera are sampled ([#108](https://github.com/naturalis/timegraft/issues/108), steps 1 and 2, [#124](https://github.com/naturalis/timegraft/pull/124)).
  - The release gate, tightened in version 2 and with the PD metrics on paired samples in version 3 ([#74](https://github.com/naturalis/timegraft/issues/74), [#104](https://github.com/naturalis/timegraft/issues/104)). The latest gate run, on the pipeline of #108, passes every *must* metric it ran (`data/iberia/consistency/benchmark/results_108/gate/`; the first gate's [report](../../data/iberia/consistency/benchmark/REPORT.md) explains the metrics).
  - A fresh Iberian reference run from `main`, archived as `data/iberia/iberia-reference.tar.gz`, with the manuscript marked as describing the older run ([#77](https://github.com/naturalis/timegraft/issues/77)); the robustness gain of the layer attributed to the weighted age fit ([#80](https://github.com/naturalis/timegraft/issues/80)); the *Onchidella* case closed, its remaining tasks taken over by the quality report of [#153](https://github.com/naturalis/timegraft/issues/153) ([#20](https://github.com/naturalis/timegraft/issues/20)). The epic was closed on 30 November 2026; its open issues moved to the epics below.
  - Representative selection sped up with a vectorised k-mer distance matrix, bit for bit the same ([#112](https://github.com/naturalis/timegraft/issues/112)).
- Decided against: embeddings as a distance method ([#25](https://github.com/naturalis/timegraft/issues/25)). They separate species but are no better than alignment-based or k-mer distances beyond short distances, and need a GPU.

## Phase 1: ready to build ([#128](https://github.com/naturalis/timegraft/issues/128))

What could change the plan comes first: whether independent test trees exist, what barcodes add over polytomies, and whether the trees may be redistributed. Starts now.

| Issue | Topic |
| --- | --- |
| [#24](https://github.com/naturalis/timegraft/issues/24) | E0.1 Select fresh, independent reference trees and declare the test set; the step most likely to fail, above all for fungi |
| [#176](https://github.com/naturalis/timegraft/issues/176) | E0.1b Complete the reference-tree records: calibrations from the papers, missing trees, unverified fields (done: COI metric 1a at 13 orders in 2 phyla) |
| [#179](https://github.com/naturalis/timegraft/issues/179) | E0.1c Third phylum for Gate 0 metric 1a, and other gaps in the COI reference set |
| [#135](https://github.com/naturalis/timegraft/issues/135) | E0.2 Polytomy comparison on the Iberian reference run: what genus-level subtrees add |
| [#136](https://github.com/naturalis/timegraft/issues/136) | E0.3 Keep the plausibility test and the barcode cap on past a root-to-tip of 0.15 |
| [#137](https://github.com/naturalis/timegraft/issues/137) | E0.4 Constants register: every threshold, its value and its origin |
| [#138](https://github.com/naturalis/timegraft/issues/138) | E0.5 Manuscript: methods and numbers of the current pipeline |
| [#139](https://github.com/naturalis/timegraft/issues/139) | E0.6 Case-study plan: CBMA and eDentity, input format, design, selection criteria ([plan](../science/case-studies.md); replaces [#23](https://github.com/naturalis/timegraft/issues/23)) |
| [#140](https://github.com/naturalis/timegraft/issues/140) | E0.7 Rights and licences for released trees; decision by 31 January 2027 ([licences and rights](licences.md)) |
| [#141](https://github.com/naturalis/timegraft/issues/141) | E0.8 Gate 0 ([declaration](../../data/gates/gate-0/GATE.md), [report](../../data/gates/gate-0/REPORT.md): not yet passed: all metrics passed or recorded except 5 (rights), pending until TimeTree answers or 31 January 2027; framing chosen, conditional on #159; phase 2 started on 4 December 2026 under a dated change to the gate file, with nothing released before metric 5 is settled) |

## Part 1: tree sets, not a point estimate ([#129](https://github.com/naturalis/timegraft/issues/129))

| Issue | Topic |
| --- | --- |
| [#142](https://github.com/naturalis/timegraft/issues/142) | E1.1 Replicate dimension: seeds, draws in provenance, storage by parts |
| [#143](https://github.com/naturalis/timegraft/issues/143) | E1.2 Backbone draws: TimeTree times, interpolation and polytomies |
| [#144](https://github.com/naturalis/timegraft/issues/144) | E1.3 Genus draws: crown ages, roots, topologies and stems |
| [#145](https://github.com/naturalis/timegraft/issues/145) | E1.4 Calibrate the uncertainty constants from held-out and noise experiments |
| [#146](https://github.com/naturalis/timegraft/issues/146) | E1.5 Diversity with intervals across a tree set |
| [#147](https://github.com/naturalis/timegraft/issues/147) | E1.6 Gate 1: freeze before whole databases are built |

## Part 3: sequence handling that adapts to the data ([#130](https://github.com/naturalis/timegraft/issues/130))

Done: the epic closed on 25 December 2026, after Gate 1 passed for COI ([report](../../data/gates/gate-1/REPORT.md)). Its open issues moved to part 2.

| Issue | Topic |
| --- | --- |
| [#148](https://github.com/naturalis/timegraft/issues/148) | E2.1 A rule that chooses the tree-building method per genus |
| [#149](https://github.com/naturalis/timegraft/issues/149) | E2.2 Maximum-likelihood genus trees with model selection and bootstrap trees |
| [#150](https://github.com/naturalis/timegraft/issues/150) | E2.3 Cost per 10,000 BINs and a compute plan for the bare-metal nodes |
| [#113](https://github.com/naturalis/timegraft/issues/113) | E2.5 Fungal ITS: reference data, k-mer path and screening on the eDentity subset. It merged the earlier issues on extending to ITS and benchmarking a second data set ([#15](https://github.com/naturalis/timegraft/issues/15), [#82](https://github.com/naturalis/timegraft/issues/82)); generalisation is now tested on held-out taxa instead ([#132](https://github.com/naturalis/timegraft/issues/132)) |
| [#210](https://github.com/naturalis/timegraft/issues/210) | E2.6 Barcode-compliant records, longest representatives, and alignments that overlap (before Gate 1) |

## Part 2: whole databases ([#131](https://github.com/naturalis/timegraft/issues/131))

| Issue | Topic |
| --- | --- |
| [#83](https://github.com/naturalis/timegraft/issues/83) | E3.6 Per-class thresholds, calibrated on groups set aside for calibration |
| [#118](https://github.com/naturalis/timegraft/issues/118) | E3.7 Date the backbone by matching TimeTree's tree (step 3 of [#108](https://github.com/naturalis/timegraft/issues/108)) |
| [#123](https://github.com/naturalis/timegraft/issues/123) | E3.8 Node check: use TimeTree answers that date another node without making ages depend on the sample |
| [#152](https://github.com/naturalis/timegraft/issues/152) | E3.1 BOLD at scale: ingest, filtering and a sharded build on the bare-metal nodes |
| [#153](https://github.com/naturalis/timegraft/issues/153) | E3.2 A quality report with every release, and feedback to the sources |
| [#265](https://github.com/naturalis/timegraft/issues/265) | Acceptance test and handover of the BOLD COI research preview |
| [#154](https://github.com/naturalis/timegraft/issues/154) | E3.3 Release packaging: versions, DOIs, stable identifiers, metadata |
| [#199](https://github.com/naturalis/timegraft/issues/199) | Resolve backbone polytomies by taxonomy where the synthesis is unresolved (from part 3; Gate 1b) |
| [#151](https://github.com/naturalis/timegraft/issues/151) | E2.4 Graft units for genera that are not natural groups (from part 3; Gate 1b) |
| [#201](https://github.com/naturalis/timegraft/issues/201) | Fungal ITS, continued: coarse placement, screening calibration and long branches (from part 3; deferred with [#155](https://github.com/naturalis/timegraft/issues/155)) |
| [#155](https://github.com/naturalis/timegraft/issues/155) | E3.4 UNITE at scale: an ITS backbone with honest intervals |
| [#156](https://github.com/naturalis/timegraft/issues/156) | E3.5 Upkeep: a rebuild for every BOLD and UNITE release |

[#83](https://github.com/naturalis/timegraft/issues/83), [#118](https://github.com/naturalis/timegraft/issues/118) and [#123](https://github.com/naturalis/timegraft/issues/123) change how trees are built and are settled before Gate 1.

On 27 December 2026 Rutger Vos set the [principle for calibrating with TimeTree ages](../science/calibration-principle.md): the age of a demonstrably different node is a one-sided constraint at most. The settings frozen at Gate 1 do not follow it. Bringing them into line comes before Gate 1b (decision of 28 December 2026) and is judged by a gate of its own ([draft](../../data/gates/gate-calibration/GATE.md)). It does not change the BOLD build, Gate 1 or the January milestone.

**This needs TimeTree's topology** (decision of 29 December 2026). Two nodes are the same only if their complete memberships agree on all taxa that both trees hold. A few questions to the API cannot show that. Obtaining the topology behind the ages is therefore part of the plan. The dates below are a proposal, and assume that the topology arrives by 29 January 2027. Every week later moves the steps marked * by a week.

| Step | Delivers | Depends on | Proposed |
| --- | --- | --- | --- |
| Request to TimeTree | what can be had, in which form, and what may be stored and published ([#140](https://github.com/naturalis/timegraft/issues/140)) | | sent by 5 January |
| Correspondence layer, building on the matching code of [#118](https://github.com/naturalis/timegraft/issues/118) | complete comparison of memberships, checked by a second program on simulated trees | the calibration gate approved | 22 January |
| Fit with one age per TimeTree node | one-sided constraints in point tree and replicates, tested on simulated trees | the calibration gate approved | 29 January |
| Topology in hand | versioned topology with memberships, node ids and ages | TimeTree | 29 January; if not, back to Rutger Vos |
| Pinned topology * | mapping to the Open Tree, roots, and how many nodes can be compared | the two above | 5 February |
| Calibration gate judged * | report on Iberia, the calibration groups and the BOLD backbone | all above | 19 February |
| Gate 1b judged * | [#199](https://github.com/naturalis/timegraft/issues/199) and [#151](https://github.com/naturalis/timegraft/issues/151) on the adopted calibration | the calibration gate | 12 March |
| Freeze and second BOLD build * | one candidate, built for all of BOLD | Gate 1b | from 19 March |

If access or terms take longer, the standard stays as it is and the dates move.

[#199](https://github.com/naturalis/timegraft/issues/199) and then [#151](https://github.com/naturalis/timegraft/issues/151) are settled in Gate 1b ([#257](https://github.com/naturalis/timegraft/issues/257)), which has [its own milestone](https://github.com/naturalis/timegraft/milestone/2): the [BOLD COI research preview](https://github.com/naturalis/timegraft/milestone/1) does not wait for it, but what both mean for the genera of its first user is checked before it is handed over ([#265](https://github.com/naturalis/timegraft/issues/265); decision of 26 December 2026). Neither is specific to ITS. [#199](https://github.com/naturalis/timegraft/issues/199) deals with backbone nodes the synthesis leaves unresolved, which give the genera attached there artefactually old stems. [#151](https://github.com/naturalis/timegraft/issues/151) stops forcing every genus to be one clade, so that genera are partitions for the computation and not a biological constraint.

- The first BOLD build ([#152](https://github.com/naturalis/timegraft/issues/152)) finishes unchanged on the settings frozen at Gate 1 and is the reference.
- Both issues are developed and evaluated separately from it, and their effects on topology, divergence times, placement and phylogenetic diversity are quantified.
- Until then they are variants next to the frozen result. Revised defaults are adopted only through a revised methodological freeze, validated and documented: Gate 1b ([#257](https://github.com/naturalis/timegraft/issues/257), [declaration](../../data/gates/gate-1b/GATE.md)).

[#201](https://github.com/naturalis/timegraft/issues/201) stays deferred with the UNITE build ([#155](https://github.com/naturalis/timegraft/issues/155)), which needs all three.

## Part 4: validation against fresh, independent trees ([#132](https://github.com/naturalis/timegraft/issues/132))

| Issue | Topic |
| --- | --- |
| [#157](https://github.com/naturalis/timegraft/issues/157) | E4.1 Scoring against independent trees: topology and ages |
| [#158](https://github.com/naturalis/timegraft/issues/158) | E4.2 Coverage of the tree-set intervals, per source of age |
| [#159](https://github.com/naturalis/timegraft/issues/159) | E4.3 Genus-level subtrees against polytomies and random trees, within genera |
| [#160](https://github.com/naturalis/timegraft/issues/160) | E4.4 The informative window of COI per clade (the scientific question of [#24](https://github.com/naturalis/timegraft/issues/24)) |
| [#161](https://github.com/naturalis/timegraft/issues/161) | E4.5 Gate 2: accuracy and intervals on the BOLD tree set |
| [#162](https://github.com/naturalis/timegraft/issues/162) | E4.6 Gate 4: the UNITE tree set |

## Part 5: tools ([#133](https://github.com/naturalis/timegraft/issues/133))

| Issue | Topic |
| --- | --- |
| [#163](https://github.com/naturalis/timegraft/issues/163) | E5.1 Subtrees for a list of taxa, pruned from a tree set |
| [#21](https://github.com/naturalis/timegraft/issues/21) | E5.7 Grafting within genera on the tree's own time scale; calibration and comparison with EPA-ng |
| [#164](https://github.com/naturalis/timegraft/issues/164) | E5.2 Grafting above genus level |
| [#65](https://github.com/naturalis/timegraft/issues/65) | E5.8 PD metrics with intervals, handed to existing packages where possible |
| [#165](https://github.com/naturalis/timegraft/issues/165) | E5.3 Packaging: Bioconda, Galaxy tools and standard outputs |
| [#166](https://github.com/naturalis/timegraft/issues/166) | E5.4 A QIIME 2 plugin and an R package |
| [#167](https://github.com/naturalis/timegraft/issues/167) | E5.5 User documentation, tutorials and training |
| [#168](https://github.com/naturalis/timegraft/issues/168) | E5.6 Gate 3: grafting accuracy before it is advertised |

## Part 6: case studies ([#134](https://github.com/naturalis/timegraft/issues/134))

The plan for both cases, fixed before any case-study data is seen, is in [case studies](../science/case-studies.md) ([#139](https://github.com/naturalis/timegraft/issues/139)).

| Issue | Topic |
| --- | --- |
| [#185](https://github.com/naturalis/timegraft/issues/185) | E6.0 CBMA data intake: samples, genus list and terms |
| [#266](https://github.com/naturalis/timegraft/issues/266) | E6.0b eDentity data intake: subproject, samples and taxon list |
| [#169](https://github.com/naturalis/timegraft/issues/169) | E6.1 CBMA case study: coastal and aquatic meiofauna, COI |
| [#170](https://github.com/naturalis/timegraft/issues/170) | E6.2 eDentity case study: soil fungi, ITS |

## Part 7: the paper

A consortium paper with the groups behind TimeTree, the Open Tree of Life, BOLD, UNITE and the case studies. It is organised outside the issue tracker. Roles, authorship and whether it is one paper or a resource paper plus a methods paper are agreed early, in phase 1. The pitch: tree sets for whole reference databases, honest intervals, grafting of new sequences, and accuracy within genera rich in congeners; not alpha PD alone. On the Iberian reference run, a polytomy tree with timegraft's crown ages ranks samples spanning many genera almost as timegraft does for Faith's PD (ρ ≥ 0.96), while within congener-rich genera only the barcode subtrees rank samples at all ([#135](https://github.com/naturalis/timegraft/issues/135), [results](../../data/iberia/baseline/README.md)). The framing is chosen at Gate 0.

The [draft preprint](../manuscript/manuscript.md) describes the method and the first application; since [#138](https://github.com/naturalis/timegraft/issues/138) it describes `main`, and every number in its results is computed from the reference run by a script ([status](../manuscript/README.md#status)).

## What else it needs

Conditions that are not paper results, but any one of which can stop or stall a release:

| Condition | What it takes | Where |
| --- | --- | --- |
| Names and quality at scale | Every identifier resolved through the Catalogue of Life; placement checks, re-anchoring, screening and the plausibility test run automatically, with a quality report per release; overrides only for documented exceptions | [#153](https://github.com/naturalis/timegraft/issues/153), [#83](https://github.com/naturalis/timegraft/issues/83) |
| Feedback to the sources | Errors the checks find in BOLD, UNITE, the Open Tree of Life and TimeTree reported back in a form each can act on | [#153](https://github.com/naturalis/timegraft/issues/153) |
| Rights | Permission to redistribute ages derived from TimeTree; BOLD's and UNITE's terms for derived trees; the licence of released trees; decision by 31 January 2027 | [#140](https://github.com/naturalis/timegraft/issues/140) |
| Compute | Builds run on Naturalis's bare-metal nodes; node time and storage per release estimated from the cost per 10,000 BINs | [#150](https://github.com/naturalis/timegraft/issues/150), [#152](https://github.com/naturalis/timegraft/issues/152) |
| Upkeep | A rebuild for every BOLD and UNITE release, stable identifiers, a DOI per release, a named owner (a BGE+ deliverable and the planned additional data steward) | [#154](https://github.com/naturalis/timegraft/issues/154), [#156](https://github.com/naturalis/timegraft/issues/156) |
| Documentation and training | What the intervals mean, tutorials, workshops through iBOL Europe and BGE+ | [#167](https://github.com/naturalis/timegraft/issues/167) |
| People and funding | Who builds what, and which funding line pays for each part | outside the tracker |

## Towards the end state: the review's findings

The review of 21 November 2026 (commit 0c47d9d) listed twelve points a referee would raise. Where each stands and where it is dealt with:

| # | Finding | Status | Dealt with in |
| --- | --- | --- | --- |
| 1 | No external ground truth; tuned and tested on the same Iberian data | Open | [#24](https://github.com/naturalis/timegraft/issues/24), [#176](https://github.com/naturalis/timegraft/issues/176), [#179](https://github.com/naturalis/timegraft/issues/179), [#132](https://github.com/naturalis/timegraft/issues/132) |
| 2 | Unclear what barcodes add: genus crowns hold 10 to 37% of Faith's PD (1 to 20 units per genus) in an uncommitted analysis of the run before the consistency layer | Regenerated on the reference run: 9, 17, 32 and 62% at 1, 2, 5 and 20 units per genus. A star at timegraft's crown age ranks samples of many genera as timegraft does (ρ ≥ 0.96 for Faith's PD); within single genera only the barcode subtree ranks them ([results](../../data/iberia/baseline/README.md)). Accuracy within genera open | [#135](https://github.com/naturalis/timegraft/issues/135), [#159](https://github.com/naturalis/timegraft/issues/159) |
| 3 | Crown-age validation partly circular: the midpoint is scored against TimeTree crowns, about half of them teleosts (128 of 262) | Open | [#157](https://github.com/naturalis/timegraft/issues/157), [#158](https://github.com/naturalis/timegraft/issues/158) |
| 4 | The saturation factor becomes infinite at a root-to-tip of 0.15, switching off the "too old" check and the barcode cap for 50 of 1,039 genera; 21 TimeTree crowns sit below the barcode minimum, as the code documents | Partly: the factor is finite since [#136](https://github.com/naturalis/timegraft/issues/136) (2.56 from 0.9 of the plateau on; no crown age changes on the reference run); calibrating the plateau per class, and the crowns below the barcode minimum, are open | [#136](https://github.com/naturalis/timegraft/issues/136), [#83](https://github.com/naturalis/timegraft/issues/83) |
| 5 | K2P without rate variation, BioNJ without support | Open | [#149](https://github.com/naturalis/timegraft/issues/149), [#148](https://github.com/naturalis/timegraft/issues/148) |
| 6 | Grafted sequences dated on another time scale than the reference units | Open | [#21](https://github.com/naturalis/timegraft/issues/21) |
| 7 | The backbone fit improves consistency, not accuracy (held-out error 1.32 either way) | Partly: the fit gives all of the robustness to noisy ages ([#80](https://github.com/naturalis/timegraft/issues/80)); whether TimeTree dated the intended node is recorded ([#108](https://github.com/naturalis/timegraft/issues/108)) | [#145](https://github.com/naturalis/timegraft/issues/145), [#118](https://github.com/naturalis/timegraft/issues/118), [#123](https://github.com/naturalis/timegraft/issues/123) |
| 8 | Uncertainty is reported (crown bounds, PD at both ends, rooting dependence) but not propagated into a tree set | Open | [#129](https://github.com/naturalis/timegraft/issues/129) |
| 9 | Genera forced to be monophyletic | Open | [#151](https://github.com/naturalis/timegraft/issues/151) |
| 10 | ITS ages within genera are conventions | Open | [#113](https://github.com/naturalis/timegraft/issues/113), [#155](https://github.com/naturalis/timegraft/issues/155), [#164](https://github.com/naturalis/timegraft/issues/164) |
| 11 | Manuscript stale and self-contradictory | Done: methods describe `main`, and every number in the results is computed from the reference run by `docs/manuscript/manuscript_numbers.py`, which a test keeps in step ([#138](https://github.com/naturalis/timegraft/issues/138)) | [#138](https://github.com/naturalis/timegraft/issues/138) |
| 12 | Thresholds set after looking at the Iberian results | Partly: the [constants register](constants.md) ([#137](https://github.com/naturalis/timegraft/issues/137)) states for every numeric setting (69 as of #142) where the value came from and whether it was set before or after the first Iberian results (40 after; 48 conventions, 5 measured); calibrating them is open | [#137](https://github.com/naturalis/timegraft/issues/137), [#83](https://github.com/naturalis/timegraft/issues/83), [#145](https://github.com/naturalis/timegraft/issues/145) |
