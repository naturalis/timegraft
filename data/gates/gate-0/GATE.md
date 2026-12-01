# Gate 0: ready to build

Declared on 1 December 2026 for [#141](https://github.com/naturalis/timegraft/issues/141), the gate that ends phase 1 (epic [#128](https://github.com/naturalis/timegraft/issues/128)). This file is committed on its own, before [#24](https://github.com/naturalis/timegraft/issues/24), [#135](https://github.com/naturalis/timegraft/issues/135) and [#139](https://github.com/naturalis/timegraft/issues/139) report, so that the history shows the order. The judgement of every metric goes in `REPORT.md` next to this file, linked from the roadmap.

## What the gate decides

Whether phase 1 has delivered what phase 2 builds on: independent test trees fixed before any score exists, the framing of the work chosen, the case-study samples agreed, the rights for released trees settled or a fallback chosen, and the current pipeline consistent with its documentation.

## Decision rule

Gate 0 is not a single pass or fail. Each metric below either passes, or its stated consequence is applied and recorded in `REPORT.md`. The gate is **passed** when every metric has one or the other, and phase 2 then starts. The one exception is the last metric: until the pipeline fixes are merged, no whole-database build starts, whatever the other metrics say.

*Report* metrics have no threshold; they are recorded because a later decision depends on them.

## Metrics

| # | Metric | Pass | If it fails | Kind | Known or blind |
| --- | --- | --- | --- | --- | --- |
| 1a | Independent reference trees for COI (#24): distinct orders covered by qualifying trees (see below), calibration and test sets together | at least 10 orders in at least 3 phyla | narrow the accuracy claim to the orders covered by the test set | must | known: 4 orders in 2 phyla when declared |
| 1b | The same, test set alone | none | | report | known: 3 orders in 2 phyla when declared |
| 2a | Independent reference trees for ITS (#24): qualifying trees of tiers A and B | reported, however few | ITS is released without an accuracy claim | must | known: 1 when declared |
| 2b | The same for tier P (fungal trees with ITS among several loci) | reported, however few | none | report | known: 0 when declared |
| 3 | Polytomy comparison (#135) | reported, and the framing chosen (alpha PD, or grafting, intervals and beta diversity) | none: this is a declared outcome, not pass or fail | must | blind |
| 4 | Case-study samples, CBMA and eDentity (#139) | agreed and documented | the case study moves to a later phase; the BOLD build does not wait | must | blind |
| 5 | Rights and licences for released trees (#140) | permission, or the fallback chosen, by 31 January 2027 | switch to the fallback | must | blind |
| 6 | Pipeline fixes: #136 (plausibility test and barcode cap), #137 (constants register), #138 (methods and numbers of the current pipeline) | all three merged | no whole-database build | must | blind |
| 7 | Durations of the remaining phases, revisited (roadmap) | none | | report | blind |

"Known" means the value could be counted when this file was written, from the trees already in hand: Coleoptera, Hymenoptera, Gobiiformes and Characiformes (Arthropoda and Chordata), and the fungal timetree. These counts are upper bounds for now, since condition 5 below (BINs from a BOLD data package) had not been checked for any tree. The threshold of 1a was not set to them. The thresholds of 1a are those proposed in #141, with "across phyla" read as at least 3.

## Qualifying reference trees (metrics 1 and 2)

The candidates, their tiers and their independence records are in `data/validation/` (#24, [PR #172](https://github.com/naturalis/timegraft/pull/172)). A tree counts for metrics 1 and 2 when all of these hold:

1. **Not in timegraft's sources:** absent from the inputs of Open Tree of Life synthesis 16.1 and from TimeTree's study list, as #24 defines it. A tree published before the synthesis was built (20 December 2025) also has TimeTree's ages at its nodes compared with its own, and the comparison is recorded.
2. **Tier A or B** for metrics 1 and 2a, **tier P** for 2b, as defined in `data/validation/README.md`.
3. **The dated tree is in hand**, in `data/validation/trees/` with its source record.
4. **Its independence record is complete:** markers, calibrations taken from the deposit or the paper, and the calibration-overlap check against TimeTree where the calibrated nodes can be placed.
5. **At least 20 ingroup tips map to a BIN** (COI) through COL XR, with BINs from a BOLD data package (`map_tips.py --bcdm`), not from GBIF's partial copy; or **to a UNITE species hypothesis** (ITS).

An order counts once, however many trees cover it. A class-level or deeper tree (such as the fungal timetree) counts for the orders in which it has at least 20 mapped ingroup tips.

## The calibration and test sets

Fixed on 1 December 2026 (approved by Rutger Vos), before any score of any reference tree exists. The **test set** is used for scoring only (#132). The **calibration set** sets the per-class thresholds (#83) and the uncertainty constants (#145) and is never scored as a test.

Rules, in order:

1. Tier P trees go to the test set only: calibrating on them would feed ITS-based ages back into timegraft.
2. Within each class, tier A trees go to the test set first.
3. Where a class has two or more trees, both sets get at least one, so that the per-class thresholds can be set and tested in the same class.
4. Trees with replicate or leave-one-out calibration runs go to the calibration set, because they measure the spread that the uncertainty constants need.
5. A class with a single tree puts it in the test set, so that the accuracy claim covers the class.

### Trees in hand

| Set | id | Tree | Tier | Class |
| --- | --- | --- | --- | --- |
| test | cand03 | *Lathrobium* (Staphylinidae) | A | Insecta |
| test | cand08 | Epeolini (Apidae) | B | Insecta |
| test | cand16 | Gobiiformes | A | Actinopteri |
| test | cand21 | Fungi, genome timetree (ITS) | B | several |
| calibration | cand02 | Manticorini (Cicindelidae) | B | Insecta |
| calibration | cand10 | Vespidae | B | Insecta |
| calibration | cand17 | Alestidae | B | Actinopteri |

### Trees not yet in hand

Assigned now by the same rules, so that no assignment is made after a tree's ages are known.

| Set | id | Tree | Tier | Note |
| --- | --- | --- | --- | --- |
| test | cand01 | Elateriformia (Coleoptera) | B | preprint |
| test | cand04 | Calliphoridae (Diptera) | B | tier A once a dated tree is in hand |
| test | cand11 | Saturniidae (Lepidoptera) | B | tier A once a dated tree is in hand |
| test | cand12 | Euophryini (Salticidae, Araneae) | B | |
| test | cand14 | Heteroconchia (Bivalvia) | B | |
| test | cand15 | Articulata (Crinoidea) | B | tier A once a dated tree is in hand |
| test | cand19 | Agaricaceae s.l. (Agaricales) | B | ITS |
| test | cand20 | wood-inhabiting Russulales | P | ITS, test only |
| test | cand25 | *Phaeolus* (Polyporales) | P | ITS, test only |
| test | cand26 | *Amanita* sect. *Amanita* (Agaricales) | P | ITS, test only |
| calibration | cand07 | Ephydroidea (Drosophilidae, Diptera) | B | few tips |
| calibration | cand09 | Megachilini (Megachilidae) | B | second bee tree after cand08 |
| calibration | cand13 | Miturgidae and Systariidae (Araneae) | B | second spider tree |
| calibration | cand22 | Systellognatha (Plecoptera) | B | dating not confirmed |
| calibration | cand28 | *Thelephora* (Thelephorales), 11 genomes | B | ITS; too small to score |

The groups and reasons per tree are in `data/validation/split.tsv`.

### Changes after this declaration

A tree found later is assigned by the rules above and added here, in a commit of its own, before any score of it is computed. A tree may be dropped from either set (for instance when it fails a criterion above), with the reason recorded here; it may not move between the sets. Every such change is dated.

## What scoring must report apart (for #132)

Declared here so that #132 cannot choose after the fact:

- **Tier P trees**, separately from tiers A and B: they share ITS signal with timegraft.
- **Nodes where a tree's calibration agrees with TimeTree** (TimeTree's age inside the calibration window, as recorded in `data/validation/calibrations/`): agreement with timegraft at those nodes is weak evidence. When declared, these were the goby root and the *Paralates* node (cand16) and the Alestidae root (cand17).
