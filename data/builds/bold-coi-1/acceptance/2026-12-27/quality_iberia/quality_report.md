# Quality report

All 12 checks passed.

Median replicate crown age over the point crown age, over 1036 genera: median 0.879, quartiles 0.590 and 0.992 (reported, not judged).

No genus report was given, so the genera were not checked.

No reference run was given, so no class was judged by its flag rates.

## Checks

| Check | Result | Value | Detail |
| --- | --- | --- | --- |
| units accounted for | pass | 25166 of 25166 |  |
| no tip or placement without records | pass | 0 |  |
| no unit twice in a tree or in units_placed.tsv | pass | 0 |  |
| every rejection is of a record that was read, once | pass | 0 |  |
| no genus of missing_from_backbone.tsv is in the backbone | pass | 0 |  |
| the tree set has the replicates it should have | pass | 100 of 100 |  |
| grafted.tre holds the tips of its parts, each in one part | pass | 0 |  |
| the files of the tree set are those of its replicates and shards | pass | 100 backbones, 96 genus tables |  |
| every replicate backbone holds the genera of the point backbone | pass | 100 of 100 replicates, 1186 genera |  |
| every replicate backbone holds the clades of the point backbone | pass | 784 nodes, 0 times missing |  |
| point backbone ages at the centre of the replicates (Gate 1, 2c iii) | pass | 1.0136 | median over nodes of the median replicate age over the point age; pass 0.95 to 1.05 |
| every replicate holds the tips of every genus subtree | pass | 103600 of 103600 |  |

## Units

Replicate trees hold the `grafted` units only; `placed` units are in `timegraft.tre` and are replayed on a replicate where one is needed.

| Status | Units | Share |
| --- | --- | --- |
| grafted | 23010 | 91.4% |
| placed | 1782 | 7.1% |
| rejected | 200 | 0.8% |
| not_in_backbone | 164 | 0.7% |
| not_placed | 10 | 0.0% |

### Why a unit is not in `grafted.tre`

| Status | Reason | Units |
| --- | --- | --- |
| placed | placed: screen_other_genus | 655 |
| placed | genus_stem: screen_isolated | 442 |
| placed | placed: screen_rate_outlier | 385 |
| placed | placed: genus_conflict | 199 |
| not_in_backbone | genus not in the backbone | 164 |
| rejected | too_short | 132 |
| rejected | too_ambiguous | 64 |
| placed | genus_stem: screen_rate_outlier | 50 |
| placed | genus_stem: screen_other_genus | 35 |
| placed | placed: screen_isolated | 16 |
| not_placed | unplaced: genus_conflict | 6 |
| rejected | too_ambiguous; too_short | 3 |
| not_placed | unplaced: screen_rate_outlier | 2 |
| not_placed | unplaced: screen_isolated | 2 |
| rejected | reverse_complement | 1 |

## Where the ages come from

Backbone nodes by the class of all genera below them; `(above class)` are nodes that span classes.

| Class | Nodes | timetree | reference tree | higher taxa | configured | interpolated |
| --- | --- | --- | --- | --- | --- | --- |
| Anthozoa | 5 | 20% | 0% | 0% | 0% | 80% |
| Asteroidea | 1 | 0% | 0% | 0% | 0% | 100% |
| Bivalvia | 20 | 60% | 0% | 0% | 0% | 40% |
| Branchiopoda | 10 | 40% | 0% | 10% | 0% | 50% |
| Cephalopoda | 16 | 50% | 0% | 6% | 0% | 44% |
| Clitellata | 20 | 15% | 0% | 5% | 0% | 80% |
| Copepoda | 32 | 9% | 0% | 0% | 0% | 91% |
| Demospongiae | 21 | 24% | 0% | 5% | 0% | 71% |
| Echinoidea | 3 | 67% | 0% | 0% | 0% | 33% |
| Elasmobranchii | 28 | 61% | 0% | 4% | 0% | 36% |
| Gastropoda | 129 | 28% | 0% | 5% | 0% | 67% |
| Gymnolaemata | 23 | 9% | 0% | 4% | 0% | 87% |
| Holothuroidea | 1 | 0% | 0% | 100% | 0% | 0% |
| Hydrozoa | 10 | 10% | 0% | 0% | 0% | 90% |
| Malacostraca | 128 | 38% | 0% | 9% | 0% | 53% |
| Octocorallia | 6 | 17% | 0% | 33% | 0% | 50% |
| Ophiuroidea | 1 | 0% | 0% | 0% | 0% | 100% |
| Ostracoda | 1 | 0% | 0% | 0% | 0% | 100% |
| Petromyzonti | 1 | 100% | 0% | 0% | 0% | 0% |
| Polychaeta | 54 | 0% | 0% | 0% | 0% | 100% |
| Polyplacophora | 6 | 33% | 0% | 33% | 0% | 33% |
| Scyphozoa | 5 | 0% | 0% | 20% | 0% | 80% |
| Teleostei | 214 | 74% | 0% | 0% | 0% | 26% |
| Thecostraca | 11 | 64% | 0% | 0% | 0% | 36% |
| (above class) | 38 | 61% | 0% | 8% | 0% | 32% |
| (all) | 784 | 43% | 0% | 4% | 0% | 53% |

Genus crowns, for genera with at least two units.

| Class | Crowns | timetree | midpoint | barcode cap | other |
| --- | --- | --- | --- | --- | --- |
| Anthozoa | 6 | 17% | 67% | 17% | 0% |
| Asteroidea | 3 | 0% | 67% | 33% | 0% |
| Bivalvia | 29 | 31% | 69% | 0% | 0% |
| Branchiopoda | 17 | 18% | 82% | 0% | 0% |
| Cephalopoda | 15 | 33% | 67% | 0% | 0% |
| Clitellata | 48 | 19% | 81% | 0% | 0% |
| Copepoda | 35 | 3% | 97% | 0% | 0% |
| Cubozoa | 1 | 0% | 100% | 0% | 0% |
| Demospongiae | 23 | 17% | 83% | 0% | 0% |
| Echinoidea | 1 | 100% | 0% | 0% | 0% |
| Elasmobranchii | 25 | 44% | 52% | 4% | 0% |
| Gastropoda | 290 | 13% | 85% | 2% | 0% |
| Gymnolaemata | 20 | 10% | 90% | 0% | 0% |
| Holocephali | 1 | 0% | 100% | 0% | 0% |
| Holothuroidea | 2 | 0% | 100% | 0% | 0% |
| Hydrozoa | 9 | 11% | 78% | 11% | 0% |
| Malacostraca | 184 | 22% | 76% | 1% | 1% |
| Octocorallia | 2 | 0% | 100% | 0% | 0% |
| Ophiuroidea | 1 | 100% | 0% | 0% | 0% |
| Ostracoda | 4 | 0% | 100% | 0% | 0% |
| Petromyzonti | 1 | 100% | 0% | 0% | 0% |
| Polychaeta | 103 | 0% | 100% | 0% | 0% |
| Polyplacophora | 7 | 0% | 100% | 0% | 0% |
| Scyphozoa | 6 | 0% | 100% | 0% | 0% |
| Sipuncula | 1 | 100% | 0% | 0% | 0% |
| Staurozoa | 1 | 0% | 100% | 0% | 0% |
| Teleostei | 189 | 66% | 33% | 0% | 1% |
| Thecostraca | 12 | 33% | 67% | 0% | 0% |
| (all) | 1036 | 25% | 74% | 1% | 0% |

## Flag rates per class (Gate 2, G2.4)

Per 1,000 units of the class, which is what G2.4 judges. In brackets, for information, per 1,000 of its units with a genus, the only ones that can be flagged. Units whose records name conflicting genera are listed and count for no rate.

| Class | Units | Units with a genus | Genus conflicts | genera flagged | units set aside | crowns demoted | timetree flagged | Flagged | Flagged if only units with a genus counted |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Anthozoa | 34 | 32 | 2 | 0.00 (0.00) | 58.82 (62.50) | 29.41 (31.25) | 58.82 (62.50) | not judged: small | not judged: small |
| Asteroidea | 14 | 13 | 0 | 0.00 (0.00) | 71.43 (76.92) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Bivalvia | 431 | 424 | 4 | 0.00 (0.00) | 120.65 (122.64) | 4.64 (4.72) | 6.96 (7.08) | not judged: small | not judged: small |
| Branchiopoda | 760 | 750 | 1 | 0.00 (0.00) | 39.47 (40.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Cephalopoda | 241 | 235 | 2 | 0.00 (0.00) | 37.34 (38.30) | 4.15 (4.26) | 12.45 (12.77) | not judged: small | not judged: small |
| Clitellata | 2661 | 2625 | 28 | 0.00 (0.00) | 36.83 (37.33) | 0.00 (0.00) | 0.75 (0.76) | not judged: no baseline | not judged: no baseline |
| Copepoda | 551 | 529 | 4 | 0.00 (0.00) | 103.45 (107.75) | 0.00 (0.00) | 5.44 (5.67) | not judged: small | not judged: small |
| Cubozoa | 6 | 6 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Demospongiae | 312 | 309 | 3 | 0.00 (0.00) | 131.41 (132.69) | 28.85 (29.13) | 3.21 (3.24) | not judged: small | not judged: small |
| Echinoidea | 11 | 11 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 90.91 (90.91) | not judged: small | not judged: small |
| Elasmobranchii | 283 | 278 | 1 | 0.00 (0.00) | 35.34 (35.97) | 3.53 (3.60) | 21.20 (21.58) | not judged: small | not judged: small |
| Florideophyceae | 1 | 1 | 0 | 0.00 (0.00) | 1000.00 (1000.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Gastropoda | 6544 | 6445 | 76 | 0.15 (0.16) | 58.83 (59.74) | 0.15 (0.16) | 2.29 (2.33) | not judged: no baseline | not judged: no baseline |
| Gymnolaemata | 329 | 321 | 5 | 0.00 (0.00) | 173.25 (177.57) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Hexacorallia | 1 | 1 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Holocephali | 20 | 20 | 0 | 0.00 (0.00) | 0.00 (0.00) | 50.00 (50.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Holothuroidea | 116 | 108 | 0 | 0.00 (0.00) | 43.10 (46.30) | 8.62 (9.26) | 0.00 (0.00) | not judged: small | not judged: small |
| Hydrozoa | 143 | 143 | 0 | 0.00 (0.00) | 27.97 (27.97) | 6.99 (6.99) | 0.00 (0.00) | not judged: small | not judged: small |
| Malacostraca | 6248 | 6173 | 26 | 0.00 (0.00) | 55.54 (56.21) | 0.16 (0.16) | 3.20 (3.24) | not judged: no baseline | not judged: no baseline |
| Octocorallia | 11 | 10 | 1 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Ophiuroidea | 85 | 85 | 0 | 0.00 (0.00) | 35.29 (35.29) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Ostracoda | 112 | 108 | 0 | 0.00 (0.00) | 53.57 (55.56) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Petromyzonti | 16 | 14 | 0 | 0.00 (0.00) | 62.50 (71.43) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Phaeophyceae | 1 | 1 | 0 | 0.00 (0.00) | 1000.00 (1000.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Polychaeta | 2930 | 2849 | 44 | 0.00 (0.00) | 115.02 (118.29) | 0.00 (0.00) | 0.00 (0.00) | not judged: no baseline | not judged: no baseline |
| Polyplacophora | 148 | 147 | 0 | 0.00 (0.00) | 27.03 (27.21) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Scyphozoa | 86 | 86 | 0 | 0.00 (0.00) | 34.88 (34.88) | 0.00 (0.00) | 11.63 (11.63) | not judged: small | not judged: small |
| Sipuncula | 32 | 31 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Staurozoa | 2 | 2 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Teleostei | 2867 | 2836 | 8 | 0.00 (0.00) | 40.81 (41.26) | 1.05 (1.06) | 20.23 (20.45) | not judged: no baseline | not judged: no baseline |
| Thecostraca | 170 | 168 | 0 | 0.00 (0.00) | 94.12 (95.24) | 0.00 (0.00) | 17.65 (17.86) | not judged: small | not judged: small |
| (all) | 25166 | 24761 | 205 | 0.04 (0.04) | 63.06 (64.09) | 0.87 (0.89) | 5.01 (5.09) |  |  |
