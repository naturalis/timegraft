# Gate 0: ready to build

Declared on 1 December 2026 for [#141](https://github.com/naturalis/timegraft/issues/141), the gate that ends phase 1 (epic [#128](https://github.com/naturalis/timegraft/issues/128)). This file is committed on its own, before [#24](https://github.com/naturalis/timegraft/issues/24), [#135](https://github.com/naturalis/timegraft/issues/135) and [#139](https://github.com/naturalis/timegraft/issues/139) report, so that the history shows the order. The judgement of every metric goes in `REPORT.md` next to this file, linked from the roadmap.

## What the gate decides

Whether phase 1 has delivered what phase 2 builds on: independent test trees fixed before any score exists, the framing of the work chosen, the case-study plan documented, the rights for released trees settled or a fallback chosen, and the current pipeline consistent with its documentation.

## Decision rule

Gate 0 is not a single pass or fail. Each *must* metric either passes, or its stated consequence is applied and recorded in `REPORT.md`. Metric 3 has no consequence to fall back on: the comparison has to be run and the framing chosen, whatever the comparison shows. Every *report* metric has to be recorded in `REPORT.md` as well. The gate is **passed** when all of this is done, and phase 2 then starts. The one exception is metric 6: until the pipeline fixes are merged, no whole-database build starts, whatever the other metrics say.

*Report* metrics have no threshold, but they are not optional: they are recorded because a later decision depends on them.

## Metrics

| # | Metric | Pass | If it fails | Kind | Known or blind |
| --- | --- | --- | --- | --- | --- |
| 1a | Independent reference trees for COI (#24): distinct orders covered by qualifying trees (see below), calibration and test sets together | at least 10 orders in at least 3 phyla | narrow the accuracy claim to the orders covered by the test set | must | known: 4 orders in 2 phyla when declared |
| 1b | The same, test set alone | none | | report | known: 3 orders in 2 phyla when declared |
| 2a | Independent reference trees for ITS (#24): qualifying trees of tiers A and B | reported, however few | ITS is released without an accuracy claim | must | known: 1 when declared |
| 2b | The same for tier P (fungal trees with ITS among several loci) | reported, however few | none | report | known: 0 when declared |
| 3 | Polytomy comparison (#135) | reported, and the framing chosen (alpha PD, or grafting, intervals and beta diversity) | no fallback: the gate is not passed until the comparison is reported and the framing chosen, whatever the result | must | blind |
| 4 | Case-study plan, CBMA and eDentity (#139); reworded on 4 December 2026, see below | plan documented and selection criteria fixed | the case study moves to a later phase; the BOLD build does not wait | must | blind |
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

The groups and reasons per tree are in `data/validation/split.tsv`. Trees added later are in the amendments below.

### Changes after this declaration

A tree found later is assigned by the rules above and added here, in a commit of its own, before any score of it is computed. A tree may be dropped from either set (for instance when it fails a criterion above), with the reason recorded here; it may not move between the sets. Every such change is dated.

### Amendment, 2 December 2026: trees from the repository scan

26 candidates were added to #24 by a scan of Dryad, Zenodo and figshare for older trees absent from synthesis 16.1 and TimeTree (`data/validation/README.md`, Repository scan). None of their trees had been downloaded, and no score of any of them existed, when they were assigned here. One (cand51, tinamous) fails the source criterion through its preprint and is not assigned.

**Reading of the rules within a class** (approved by Rutger Vos on 2 December 2026). Where a class already has trees in both sets, as Insecta does, the rules are applied per order: an order with a single tree puts it in the test set (rules 2 and 5), and an order with several trees gets at least one in each set (rule 3), the tier A or largest tree going to the test set. Fungal trees deeper than an order are treated alike at their own depth.

| Set | id | Tree | Tier | Marker | Reason |
| --- | --- | --- | --- | --- | --- |
| test | cand29 | Cicadidae (Hemiptera) | B | COI | only Cicadidae tree; Hemiptera has three trees |
| test | cand30 | Paraneoptera (Hemiptera, Thysanoptera, Psocodea) | B | COI | only tree for Thysanoptera and Psocodea |
| test | cand31 | Atyidae: Caridella group (Decapoda) | B | COI | only decapod and malacostracan tree |
| test | cand32 | Cypridinidae (Myodocopida) | B | COI | only ostracod tree |
| test | cand33 | Odonata | A | COI | tier A; first Odonata tree |
| test | cand35 | earthworms (Crassiclitellata) | B | COI | only annelid tree |
| test | cand36 | Anthozoa | B | COI | only cnidarian tree |
| test | cand37 | Ophiuroidea | A | COI | tier A; only brittle-star tree |
| test | cand38 | Echinoidea | B | COI | only sea urchin tree |
| test | cand39 | Scorpiones | B | COI | only scorpion tree |
| test | cand40 | Orthoptera | B | COI | only Orthoptera tree |
| test | cand41 | Phasmatodea | B | COI | only Phasmatodea tree |
| test | cand42 | Mantodea | B | COI | only Mantodea tree |
| test | cand44 | Bibionomorpha (Diptera) | B | COI | Diptera has four trees |
| test | cand47 | Formicidae: Crematogastrini (Hymenoptera) | B | COI | first ant tree; Hymenoptera test set had one tree |
| test | cand48 | Lucanidae (Coleoptera) | B | COI | Coleoptera has five trees |
| test | cand50 | Agamidae (Squamata) | B | COI | only squamate tree |
| test | cand53 | Agaricomycetes | B | ITS | largest Agaricomycetes tree |
| calibration | cand34 | Libellulidae: *Orthetrum* (Odonata) | B | COI | second Odonata tree |
| calibration | cand43 | Nerioidea (Diptera) | B | COI | Diptera has four trees; few ingroup tips |
| calibration | cand45 | Sphingidae (Lepidoptera) | B | COI | Lepidoptera has three trees; cand11 is its test tree |
| calibration | cand46 | Heliozelidae (Lepidoptera) | B | COI | Lepidoptera has three trees; partly secondary calibrations |
| calibration | cand49 | Cucujiformia (Coleoptera) | B | COI | Coleoptera has five trees; deep nodes overlap cand01 |
| calibration | cand52 | Fungi (kingdom) | B | ITS | second kingdom-level fungal tree after cand21 |
| calibration | cand54 | Boletaceae (Boletales) | B | ITS | Agaricomycetes already has two test trees (cand19, cand53) |

### Change, 2 December 2026: cand34 dropped

cand34 (*Orthetrum*, Libellulidae) is dropped from the calibration set. Its deposit, downloaded on 2 December 2026 before any score existed, shows that it was calibrated only with node ages taken from cand33 (Newton et al. 2026), a tree in the test set. Calibrating on it would carry a test tree's ages into the thresholds. It fails the calibration criterion of #24 (secondary calibrations only) and is tier C.

### Change, 3 December 2026: cand45 dropped

cand45 (Sphingidae, Couch et al. 2026) is dropped from the calibration set (#176). The README of its Dryad deposit describes the calibrated input tree as holding "secondary calibrations", so the tree fails the calibration criterion of #24 (secondary calibrations only) and is tier C. The deposited input tree also cannot be the one that was run: it repeats five windows, one of them the root window (76.05 to 102.5 Ma) on an internal node the dated tree puts at 41 Ma. No score of cand45 existed. Lepidoptera has no tree in hand in either set after this; cand11 remains its test tree.

### Change, 4 December 2026: cand38 dropped

cand38 (Echinoidea, Mongiardino Koch et al. 2025) is dropped from the test set (#176). Its total-evidence matrix includes five Sanger loci, COI among them (Figure 1 and Methods of the article), so the tree fails the criterion of no test marker in the dated matrix and is tier C. No score of cand38 existed. It was the only sea urchin tree; Echinoidea has no tree in either set after this.

### Change, 4 December 2026: cand56 assigned

cand56 (Neogastropoda, Fedosov et al. 2026) was found in the third-phylum search (#179) and is assigned to the **test** set: it is the only Neogastropoda tree and the only mollusc tree in hand (rule 5). Its trees were downloaded and its calibrations compared with TimeTree before this assignment; no score of it exists. cand36 (Anthozoa), already in the test set, moves from tier B to tier A now that its fossils are confirmed; its set does not change.

| Set | id | Tree | Tier | Marker | Reason |
| --- | --- | --- | --- | --- | --- |
| test | cand56 | Neogastropoda (Gastropoda) | A | COI | only Neogastropoda and only mollusc tree in hand |

cand56 is tier A (decision by Rutger Vos, 4 December 2026): all 18 node calibrations are fossil bounds, and the secondary root maximum (200 Ma) does not make it tier B. Its set does not change.

### Change, 4 December 2026: metric 4 reworded

Metric 4 read "Case-study samples, CBMA and eDentity (#139): agreed and documented". It now reads "plan documented and selection criteria fixed" (decision by Rutger Vos, 4 December 2026). The samples cannot be agreed in phase 1: the CBMA samples come with Jorge Moutinho's visit in early spring 2027, and the eDentity subproject is chosen with Vincent Merckx when the work is closer. #139 now fixes the plan (input format, minimum design, taxon scope, selection criteria) before any case-study data is seen; getting the data in is #185, which phase 2 does not wait for. #139 had not reported when this change was made, and no case-study data was in hand. The consequence if it fails is unchanged.

### Change, 4 December 2026: phase 2 may start with metric 5 pending

Phase 2 may start before Gate 0 is passed, while metric 5 (rights, #140) is pending, provided every other *must* metric has passed or had its consequence applied (decision by Rutger Vos, 4 December 2026). Metric 5 governs what may be released, not what may be built: until it is judged, no tree, table or other output with ages derived from TimeTree is released outside this repository. Gate 0 itself is passed only when metric 5 is judged, by TimeTree's answer or on 31 January 2027, and recorded in `REPORT.md`; if the fallback applies, it is applied and recorded there. This change was made after metrics 1 to 4, 6 and 7 had been judged, and before metric 5 could be.

## What scoring must report apart (for #132)

Declared here so that #132 cannot choose after the fact:

- **Tier P trees**, separately from tiers A and B: they share ITS signal with timegraft.
- **Nodes where a tree's calibration agrees with TimeTree** (TimeTree's age inside the calibration window, as recorded in `data/validation/calibrations/`): agreement with timegraft at those nodes is weak evidence. When declared, these were the goby root and the *Paralates* node (cand16) and the Alestidae root (cand17).
