# Quality report

All 15 checks passed.

Median replicate crown age over the point crown age, over 35328 genera: median 0.636, quartiles 0.470 and 0.967 (reported, not judged).

17 classes are flagged by their rates, and G2.4 asks for the cause of each: Amphibia, Aves, Bivalvia, Branchiopoda, Chilopoda, Chromadorea, Clitellata, Copepoda, Eurotatoria, Gymnolaemata, Hydrozoa, Malacostraca, Mammalia, Ophiuroidea, Polychaeta, Reptilia, Teleostei.

## Checks

| Check | Result | Value | Detail |
| --- | --- | --- | --- |
| the manifest is that of the run | pass | the manifest.json of the output folder |  |
| the records are those of the manifest | pass |  |  |
| units accounted for | pass | 1313767 of 1313767 |  |
| no tip or placement without records | pass | 0 |  |
| no unit twice in a tree or in units_placed.tsv | pass | 0 |  |
| every rejection is of a record that was read, once | pass | 0 |  |
| no genus of missing_from_backbone.tsv is in the backbone | pass | 0 |  |
| the tree set has the replicates it should have | pass | 100 of 100 |  |
| grafted.tre holds the tips of its parts, each in one part | pass | 0 |  |
| the files of the tree set are those of its replicates and shards | pass | 100 backbones, 96 genus tables |  |
| every replicate backbone holds the genera of the point backbone | pass | 100 of 100 replicates, 55072 genera |  |
| every replicate backbone holds the clades of the point backbone | pass | 20851 nodes, 0 times missing |  |
| point backbone ages at the centre of the replicates (Gate 1, 2c iii) | pass | 1.0345 | median over nodes of the median replicate age over the point age; pass 0.95 to 1.05 |
| every replicate holds the tips of every genus subtree | pass | 3532800 of 3532800 |  |
| genera accounted for | pass | 61399 of 61399 |  |

## Units

Replicate trees hold the `grafted` units only; `placed` units are in `timegraft.tre` and are replayed on a replicate where one is needed.

| Status | Units | Share |
| --- | --- | --- |
| placed | 771394 | 58.7% |
| grafted | 493712 | 37.6% |
| not_placed | 28209 | 2.1% |
| not_in_backbone | 13722 | 1.0% |
| rejected | 6730 | 0.5% |

### Why a unit is not in `grafted.tre`

| Status | Reason | Units |
| --- | --- | --- |
| placed | placed: no_genus | 724867 |
| not_placed | unplaced: no_genus | 27910 |
| placed | placed: screen_other_genus | 25680 |
| not_in_backbone | genus not in the backbone | 13722 |
| placed | placed: genus_conflict | 8753 |
| placed | placed: screen_rate_outlier | 8007 |
| rejected | too_ambiguous | 4329 |
| placed | genus_stem: screen_isolated | 3070 |
| rejected | too_short | 1928 |
| placed | genus_stem: screen_other_genus | 629 |
| placed | genus_stem: screen_rate_outlier | 307 |
| rejected | stop_codon | 280 |
| not_placed | unplaced: genus_conflict | 184 |
| rejected | too_ambiguous; too_short | 170 |
| not_placed | unplaced: screen_isolated | 89 |
| placed | placed: screen_isolated | 81 |
| not_placed | unplaced: screen_other_genus | 26 |
| rejected | stop_codon; too_short | 20 |
| rejected | stop_codon; too_ambiguous | 2 |
| rejected | stop_codon; too_ambiguous; too_short | 1 |

## Genera

| Outcome | Genera |
| --- | --- |
| subtree | 35328 |
| single_unit | 19744 |
| not_in_backbone | 3719 |
| no_unit | 2608 |

## Where the ages come from

Backbone nodes by the class of all genera below them; `(above class)` are nodes that span classes.

| Class | Nodes | timetree | reference tree | higher taxa | configured | interpolated |
| --- | --- | --- | --- | --- | --- | --- |
| Acoelomorpha | 10 | 0% | 0% | 0% | 0% | 100% |
| Allomalorhagida | 2 | 0% | 0% | 0% | 0% | 100% |
| Amphibia | 394 | 80% | 0% | 0% | 0% | 20% |
| Anthozoa | 83 | 28% | 0% | 2% | 0% | 70% |
| Arachnida | 746 | 24% | 0% | 2% | 0% | 74% |
| Archiacanthocephala | 2 | 0% | 0% | 0% | 0% | 100% |
| Ascidiacea | 7 | 57% | 0% | 0% | 0% | 43% |
| Asteroidea | 47 | 0% | 0% | 0% | 0% | 100% |
| Aves | 1561 | 66% | 0% | 0% | 0% | 34% |
| Bivalvia | 136 | 33% | 0% | 7% | 0% | 60% |
| Branchiopoda | 34 | 38% | 0% | 6% | 0% | 56% |
| Calcarea | 3 | 67% | 0% | 0% | 0% | 33% |
| Caudofoveata | 6 | 17% | 0% | 0% | 0% | 83% |
| Cephalocarida | 1 | 100% | 0% | 0% | 0% | 0% |
| Cephalopoda | 117 | 37% | 0% | 0% | 0% | 63% |
| Cestoda | 25 | 16% | 0% | 0% | 0% | 84% |
| Chilopoda | 22 | 68% | 0% | 0% | 0% | 32% |
| Chondrostei | 3 | 33% | 0% | 0% | 0% | 67% |
| Chromadorea | 138 | 23% | 0% | 0% | 0% | 77% |
| Cladistii | 1 | 100% | 0% | 0% | 0% | 0% |
| Clitellata | 69 | 14% | 0% | 0% | 0% | 86% |
| Collembola | 86 | 15% | 0% | 7% | 0% | 78% |
| Copepoda | 194 | 2% | 0% | 0% | 0% | 98% |
| Crinoidea | 31 | 26% | 0% | 0% | 0% | 74% |
| Cubozoa | 9 | 0% | 0% | 0% | 0% | 100% |
| Cyclorhagida | 1 | 0% | 0% | 0% | 0% | 100% |
| Demospongiae | 128 | 18% | 0% | 0% | 0% | 82% |
| Diplopoda | 68 | 16% | 0% | 1% | 0% | 82% |
| Diplura | 6 | 33% | 0% | 17% | 0% | 50% |
| Dipneusti | 2 | 100% | 0% | 0% | 0% | 0% |
| Echinoidea | 61 | 34% | 0% | 0% | 0% | 66% |
| Elasmobranchii | 157 | 42% | 0% | 0% | 0% | 58% |
| Enoplea | 26 | 12% | 0% | 4% | 0% | 85% |
| Enteropneusta | 3 | 0% | 0% | 33% | 0% | 67% |
| Entoprocta_class_incertae_sedis | 3 | 33% | 0% | 0% | 0% | 67% |
| Eoacanthocephala | 1 | 0% | 0% | 0% | 0% | 100% |
| Eurotatoria | 16 | 0% | 0% | 0% | 0% | 100% |
| Eutardigrada | 11 | 18% | 0% | 0% | 0% | 82% |
| Gastropoda | 512 | 29% | 0% | 1% | 0% | 70% |
| Gastrotricha_class_incertae_sedis | 12 | 0% | 0% | 0% | 0% | 100% |
| Gnathostomulida_class_incertae_sedis | 2 | 0% | 0% | 0% | 0% | 100% |
| Gordioida | 4 | 0% | 0% | 0% | 0% | 100% |
| Gymnolaemata | 188 | 14% | 0% | 0% | 0% | 86% |
| Heterotardigrada | 5 | 0% | 0% | 0% | 0% | 100% |
| Hexacorallia | 6 | 0% | 0% | 0% | 0% | 100% |
| Hexactinellida | 37 | 57% | 0% | 0% | 0% | 43% |
| Holocephali | 5 | 100% | 0% | 0% | 0% | 0% |
| Holostei | 2 | 100% | 0% | 0% | 0% | 0% |
| Holothuroidea | 56 | 38% | 0% | 0% | 0% | 62% |
| Homoscleromorpha | 3 | 33% | 0% | 0% | 0% | 67% |
| Hoplonemertea | 20 | 0% | 0% | 0% | 0% | 100% |
| Hydrozoa | 153 | 7% | 0% | 1% | 0% | 92% |
| Ichthyostraca | 7 | 14% | 0% | 14% | 0% | 71% |
| Insecta | 9673 | 36% | 0% | 1% | 0% | 64% |
| Leptocardii | 1 | 100% | 0% | 0% | 0% | 0% |
| Lingulata | 1 | 100% | 0% | 0% | 0% | 0% |
| Malacostraca | 717 | 36% | 0% | 1% | 0% | 63% |
| Mammalia | 853 | 85% | 0% | 0% | 0% | 15% |
| Merostomata | 1 | 100% | 0% | 0% | 0% | 0% |
| Monogenea | 9 | 11% | 0% | 11% | 0% | 78% |
| Monoplacophora | 1 | 0% | 0% | 0% | 0% | 100% |
| Myxini | 2 | 50% | 0% | 0% | 0% | 50% |
| Octocorallia | 71 | 25% | 0% | 0% | 0% | 75% |
| Ophiuroidea | 27 | 41% | 0% | 0% | 0% | 59% |
| Ostracoda | 24 | 21% | 0% | 12% | 0% | 67% |
| Palaeacanthocephala | 4 | 0% | 0% | 0% | 0% | 100% |
| Palaeonemertea | 3 | 0% | 0% | 0% | 0% | 100% |
| Pauropoda | 3 | 0% | 0% | 33% | 0% | 67% |
| Petromyzonti | 1 | 100% | 0% | 0% | 0% | 0% |
| Phoronida_class_incertae_sedis | 1 | 100% | 0% | 0% | 0% | 0% |
| Phylactolaemata | 4 | 25% | 0% | 0% | 0% | 75% |
| Pilidiophora | 10 | 10% | 0% | 0% | 0% | 90% |
| Platyhelminthes_incertae_sedis | 10 | 0% | 0% | 0% | 0% | 100% |
| Polychaeta | 171 | 7% | 0% | 0% | 0% | 93% |
| Polyplacophora | 32 | 31% | 0% | 0% | 0% | 69% |
| Priapulida_class_incertae_sedis | 2 | 50% | 0% | 0% | 0% | 50% |
| Protura | 4 | 25% | 0% | 0% | 0% | 75% |
| Pycnogonida | 12 | 17% | 0% | 0% | 0% | 83% |
| Remipedia | 5 | 40% | 0% | 0% | 0% | 60% |
| Reptilia | 605 | 79% | 0% | 0% | 0% | 21% |
| Rhabditophora | 6 | 0% | 0% | 0% | 0% | 100% |
| Rhynchonellata | 13 | 15% | 0% | 31% | 0% | 54% |
| Sagittoidea | 6 | 17% | 0% | 0% | 0% | 83% |
| Scaphopoda | 6 | 67% | 0% | 0% | 0% | 33% |
| Scyphozoa | 24 | 8% | 0% | 4% | 0% | 88% |
| Sipuncula | 7 | 57% | 0% | 0% | 0% | 43% |
| Solenogastres | 12 | 8% | 0% | 8% | 0% | 83% |
| Staurozoa | 5 | 0% | 0% | 0% | 0% | 100% |
| Stenolaemata | 8 | 0% | 0% | 0% | 0% | 100% |
| Symphyla | 2 | 50% | 0% | 0% | 0% | 50% |
| Teleostei | 2877 | 61% | 0% | 0% | 0% | 39% |
| Tentaculata | 1 | 0% | 0% | 0% | 0% | 100% |
| Thecostraca | 95 | 38% | 0% | 1% | 0% | 61% |
| Trematoda | 77 | 1% | 0% | 0% | 0% | 99% |
| Udeonychophora | 3 | 100% | 0% | 0% | 0% | 0% |
| (no class) | 28 | 0% | 0% | 0% | 0% | 100% |
| (above class) | 212 | 51% | 0% | 4% | 0% | 45% |
| (all) | 20851 | 43% | 0% | 1% | 0% | 56% |

Genus crowns, for genera with at least two units.

| Class | Crowns | timetree | midpoint | barcode cap | other |
| --- | --- | --- | --- | --- | --- |
| Acoelomorpha | 18 | 0% | 100% | 0% | 0% |
| Allomalorhagida | 3 | 0% | 100% | 0% | 0% |
| Amphibia | 331 | 58% | 40% | 0% | 1% |
| Anthozoa | 32 | 6% | 88% | 6% | 0% |
| Arachnida | 2340 | 6% | 92% | 1% | 1% |
| Archiacanthocephala | 3 | 0% | 67% | 33% | 0% |
| Ascidiacea | 7 | 0% | 100% | 0% | 0% |
| Asteroidea | 98 | 0% | 90% | 10% | 0% |
| Aves | 900 | 51% | 44% | 0% | 5% |
| Bivalvia | 305 | 11% | 84% | 5% | 0% |
| Branchiopoda | 69 | 10% | 87% | 3% | 0% |
| Calcarea | 5 | 20% | 60% | 20% | 0% |
| Catenulida | 1 | 0% | 100% | 0% | 0% |
| Caudofoveata | 4 | 0% | 100% | 0% | 0% |
| Cephalocarida | 1 | 0% | 100% | 0% | 0% |
| Cephalopoda | 89 | 12% | 85% | 1% | 1% |
| Cestoda | 36 | 8% | 92% | 0% | 0% |
| Chilopoda | 41 | 17% | 78% | 5% | 0% |
| Chondrostei | 2 | 0% | 100% | 0% | 0% |
| Chromadorea | 173 | 4% | 93% | 3% | 0% |
| Cladistii | 1 | 100% | 0% | 0% | 0% |
| Clitellata | 256 | 5% | 92% | 2% | 0% |
| Collembola | 146 | 1% | 98% | 1% | 0% |
| Copepoda | 256 | 0% | 97% | 2% | 0% |
| Crinoidea | 45 | 13% | 80% | 4% | 2% |
| Cubozoa | 7 | 0% | 86% | 14% | 0% |
| Cyclorhagida | 1 | 0% | 100% | 0% | 0% |
| Demospongiae | 99 | 7% | 81% | 12% | 0% |
| Diplopoda | 157 | 1% | 97% | 2% | 1% |
| Diplura | 5 | 0% | 100% | 0% | 0% |
| Dipneusti | 2 | 0% | 100% | 0% | 0% |
| Echinoidea | 54 | 11% | 87% | 2% | 0% |
| Elasmobranchii | 113 | 19% | 81% | 0% | 0% |
| Enoplea | 14 | 0% | 100% | 0% | 0% |
| Enteropneusta | 5 | 0% | 100% | 0% | 0% |
| Entoprocta_class_incertae_sedis | 2 | 0% | 100% | 0% | 0% |
| Eurotatoria | 38 | 0% | 100% | 0% | 0% |
| Eutardigrada | 24 | 0% | 92% | 8% | 0% |
| Gastropoda | 1714 | 8% | 87% | 1% | 3% |
| Gastrotricha_class_incertae_sedis | 22 | 0% | 95% | 5% | 0% |
| Gnathostomulida_class_incertae_sedis | 1 | 0% | 100% | 0% | 0% |
| Gordioida | 5 | 0% | 80% | 20% | 0% |
| Gymnolaemata | 129 | 3% | 95% | 2% | 0% |
| Heterotardigrada | 9 | 0% | 100% | 0% | 0% |
| Hexacorallia | 5 | 0% | 100% | 0% | 0% |
| Hexactinellida | 15 | 7% | 93% | 0% | 0% |
| Holocephali | 4 | 0% | 100% | 0% | 0% |
| Holostei | 2 | 100% | 0% | 0% | 0% |
| Holothuroidea | 79 | 13% | 81% | 6% | 0% |
| Homoscleromorpha | 5 | 0% | 80% | 20% | 0% |
| Hoplonemertea | 25 | 0% | 88% | 12% | 0% |
| Hydrozoa | 150 | 3% | 93% | 4% | 0% |
| Ichthyostraca | 8 | 0% | 88% | 12% | 0% |
| Insecta | 21471 | 7% | 90% | 1% | 1% |
| Leptocardii | 2 | 100% | 0% | 0% | 0% |
| Lingulata | 1 | 0% | 100% | 0% | 0% |
| Malacostraca | 1424 | 11% | 88% | 1% | 0% |
| Mammalia | 554 | 54% | 36% | 0% | 10% |
| Merostomata | 2 | 50% | 50% | 0% | 0% |
| Monogenea | 4 | 25% | 50% | 0% | 25% |
| Monogononta | 1 | 0% | 100% | 0% | 0% |
| Myxini | 3 | 0% | 100% | 0% | 0% |
| Nuda | 1 | 0% | 100% | 0% | 0% |
| Octocorallia | 28 | 4% | 86% | 7% | 4% |
| Ophiuroidea | 100 | 49% | 47% | 4% | 0% |
| Ostracoda | 72 | 3% | 93% | 4% | 0% |
| Palaeacanthocephala | 6 | 0% | 100% | 0% | 0% |
| Palaeonemertea | 6 | 0% | 100% | 0% | 0% |
| Pauropoda | 7 | 0% | 100% | 0% | 0% |
| Petromyzonti | 6 | 50% | 50% | 0% | 0% |
| Phoronida_class_incertae_sedis | 2 | 0% | 100% | 0% | 0% |
| Phylactolaemata | 2 | 0% | 100% | 0% | 0% |
| Pilidiophora | 22 | 0% | 100% | 0% | 0% |
| Platyhelminthes_incertae_sedis | 16 | 6% | 94% | 0% | 0% |
| Polychaeta | 432 | 1% | 95% | 4% | 0% |
| Polyplacophora | 38 | 11% | 89% | 0% | 0% |
| Priapulida_class_incertae_sedis | 2 | 0% | 100% | 0% | 0% |
| Protura | 7 | 0% | 100% | 0% | 0% |
| Pycnogonida | 29 | 0% | 100% | 0% | 0% |
| Remipedia | 6 | 0% | 100% | 0% | 0% |
| Reptilia | 444 | 50% | 49% | 0% | 0% |
| Rhabditophora | 5 | 0% | 100% | 0% | 0% |
| Rhynchonellata | 5 | 0% | 100% | 0% | 0% |
| Sagittoidea | 16 | 0% | 94% | 6% | 0% |
| Scaphopoda | 7 | 0% | 100% | 0% | 0% |
| Scyphozoa | 23 | 0% | 96% | 4% | 0% |
| Sipuncula | 11 | 55% | 45% | 0% | 0% |
| Solenogastres | 21 | 0% | 100% | 0% | 0% |
| Staurozoa | 5 | 0% | 100% | 0% | 0% |
| Stenolaemata | 12 | 0% | 100% | 0% | 0% |
| Symphyla | 2 | 0% | 100% | 0% | 0% |
| Teleostei | 2457 | 39% | 59% | 0% | 2% |
| Tentaculata | 1 | 0% | 100% | 0% | 0% |
| Thecostraca | 89 | 11% | 88% | 1% | 0% |
| Trematoda | 78 | 3% | 97% | 0% | 0% |
| Udeonychophora | 16 | 44% | 56% | 0% | 0% |
| (no class) | 36 | 0% | 100% | 0% | 0% |
| (all) | 35328 | 12% | 85% | 1% | 1% |

## Flag rates per class (Gate 2, G2.4)

Per 1,000 units of the class, which is what G2.4 judges. In brackets, for information, per 1,000 of its units with a genus, the only ones that can be flagged. Units whose records name conflicting genera are listed and count for no rate.

| Class | Units | Units with a genus | Genus conflicts | genera flagged | units set aside | crowns demoted | timetree flagged | Flagged | Flagged if only units with a genus counted |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Acoelomorpha | 148 | 129 | 1 | 0.00 (0.00) | 202.70 (232.56) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Allomalorhagida | 17 | 17 | 0 | 0.00 (0.00) | 58.82 (58.82) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Amphibia | 5960 | 5461 | 145 | 0.00 (0.00) | 48.49 (52.92) | 0.84 (0.92) | 22.15 (24.17) | crowns demoted;timetree flagged | crowns demoted;timetree flagged |
| Anthozoa | 285 | 180 | 59 | 0.00 (0.00) | 28.07 (44.44) | 24.56 (38.89) | 80.70 (127.78) | not judged: small | not judged: small |
| Appendicularia | 1 | 1 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Arachnida | 63002 | 37647 | 344 | 0.10 (0.16) | 44.35 (74.22) | 0.06 (0.11) | 1.49 (2.50) | no | no |
| Archiacanthocephala | 13 | 12 | 0 | 0.00 (0.00) | 76.92 (83.33) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Ascidiacea | 60 | 48 | 4 | 0.00 (0.00) | 116.67 (145.83) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Asteroidea | 831 | 725 | 35 | 0.00 (0.00) | 55.35 (63.45) | 0.00 (0.00) | 1.20 (1.38) | not judged: small | not judged: small |
| Aves | 6266 | 6131 | 40 | 0.48 (0.49) | 26.81 (27.40) | 0.16 (0.16) | 79.32 (81.06) | genera flagged;timetree flagged | genera flagged;timetree flagged |
| Bivalvia | 2914 | 2567 | 93 | 0.69 (0.78) | 121.83 (138.29) | 2.06 (2.34) | 7.89 (8.96) | genera flagged | genera flagged |
| Branchiopoda | 1417 | 1327 | 8 | 0.71 (0.75) | 74.10 (79.13) | 0.71 (0.75) | 1.41 (1.51) | genera flagged;crowns demoted;timetree flagged | genera flagged;crowns demoted;timetree flagged |
| Calcarea | 25 | 20 | 1 | 0.00 (0.00) | 280.00 (350.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Catenulida | 2 | 2 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Caudofoveata | 38 | 33 | 0 | 0.00 (0.00) | 210.53 (242.42) | 26.32 (30.30) | 0.00 (0.00) | not judged: small | not judged: small |
| Cephalocarida | 3 | 3 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Cephalopoda | 754 | 695 | 27 | 0.00 (0.00) | 64.99 (70.50) | 3.98 (4.32) | 31.83 (34.53) | not judged: small | not judged: small |
| Cestoda | 314 | 282 | 3 | 0.00 (0.00) | 89.17 (99.29) | 0.00 (0.00) | 3.18 (3.55) | not judged: small | not judged: small |
| Chilopoda | 1999 | 1640 | 9 | 0.00 (0.00) | 27.01 (32.93) | 0.50 (0.61) | 0.50 (0.61) | crowns demoted | no |
| Chondrostei | 16 | 16 | 0 | 0.00 (0.00) | 312.50 (312.50) | 62.50 (62.50) | 62.50 (62.50) | not judged: small | not judged: small |
| Chromadorea | 2356 | 1645 | 10 | 0.00 (0.00) | 40.32 (57.75) | 1.27 (1.82) | 5.52 (7.90) | crowns demoted;timetree flagged | crowns demoted |
| Cladistii | 20 | 20 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Clitellata | 7789 | 6171 | 128 | 0.13 (0.16) | 60.21 (76.00) | 0.00 (0.00) | 0.13 (0.16) | genera flagged | genera flagged;units set aside |
| Coelacanthi | 2 | 2 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Collembola | 14037 | 2711 | 29 | 0.14 (0.74) | 26.79 (138.69) | 0.07 (0.37) | 1.07 (5.53) | no | genera flagged |
| Copepoda | 3619 | 2233 | 30 | 0.28 (0.45) | 115.50 (187.19) | 0.00 (0.00) | 1.11 (1.79) | genera flagged | genera flagged |
| Craniata | 1 | 1 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Crinoidea | 357 | 302 | 19 | 0.00 (0.00) | 70.03 (82.78) | 0.00 (0.00) | 2.80 (3.31) | not judged: small | not judged: small |
| Cubozoa | 34 | 33 | 0 | 0.00 (0.00) | 88.24 (90.91) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Cyclorhagida | 28 | 27 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Demospongiae | 972 | 760 | 62 | 0.00 (0.00) | 130.66 (167.11) | 25.72 (32.89) | 22.63 (28.95) | not judged: small | not judged: small |
| Diplopoda | 2368 | 1687 | 8 | 0.00 (0.00) | 25.76 (36.16) | 0.00 (0.00) | 2.11 (2.96) | no | no |
| Diplura | 145 | 38 | 0 | 0.00 (0.00) | 41.38 (157.89) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Dipneusti | 10 | 10 | 0 | 0.00 (0.00) | 100.00 (100.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Echinoidea | 378 | 341 | 12 | 7.94 (8.80) | 42.33 (46.92) | 0.00 (0.00) | 29.10 (32.26) | not judged: small | not judged: small |
| Elasmobranchii | 825 | 796 | 26 | 0.00 (0.00) | 58.18 (60.30) | 16.97 (17.59) | 50.91 (52.76) | not judged: small | not judged: small |
| Enoplea | 166 | 105 | 0 | 0.00 (0.00) | 60.24 (95.24) | 0.00 (0.00) | 6.02 (9.52) | not judged: small | not judged: small |
| Enteropneusta | 63 | 23 | 2 | 0.00 (0.00) | 31.75 (86.96) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Entoprocta_class_incertae_sedis | 18 | 15 | 0 | 0.00 (0.00) | 277.78 (333.33) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Eoacanthocephala | 2 | 2 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Eurotatoria | 1134 | 1020 | 2 | 1.76 (1.96) | 75.84 (84.31) | 0.00 (0.00) | 0.00 (0.00) | genera flagged | genera flagged |
| Eutardigrada | 592 | 496 | 10 | 0.00 (0.00) | 126.69 (151.21) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Gastropoda | 25709 | 22350 | 539 | 0.16 (0.18) | 66.55 (76.55) | 0.23 (0.27) | 2.76 (3.18) | no | no |
| Gastrotricha_class_incertae_sedis | 206 | 202 | 1 | 0.00 (0.00) | 145.63 (148.51) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Gnathostomulida_class_incertae_sedis | 8 | 8 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Gordioida | 54 | 51 | 1 | 0.00 (0.00) | 222.22 (235.29) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Gymnolaemata | 1155 | 1065 | 32 | 0.00 (0.00) | 205.19 (222.54) | 0.87 (0.94) | 10.39 (11.27) | crowns demoted;timetree flagged | crowns demoted;timetree flagged |
| Heterotardigrada | 182 | 157 | 1 | 0.00 (0.00) | 120.88 (140.13) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Hexacorallia | 23 | 19 | 2 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Hexactinellida | 94 | 78 | 2 | 10.64 (12.82) | 74.47 (89.74) | 31.91 (38.46) | 85.11 (102.56) | not judged: small | not judged: small |
| Holocephali | 44 | 42 | 1 | 0.00 (0.00) | 90.91 (95.24) | 45.45 (47.62) | 0.00 (0.00) | not judged: small | not judged: small |
| Holostei | 11 | 11 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Holothuroidea | 701 | 607 | 8 | 2.85 (3.29) | 72.75 (84.02) | 2.85 (3.29) | 8.56 (9.88) | not judged: small | not judged: small |
| Homoscleromorpha | 39 | 38 | 1 | 0.00 (0.00) | 25.64 (26.32) | 76.92 (78.95) | 0.00 (0.00) | not judged: small | not judged: small |
| Hoplonemertea | 609 | 508 | 7 | 0.00 (0.00) | 39.41 (47.24) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Hydrozoa | 1215 | 1045 | 20 | 0.00 (0.00) | 83.13 (96.65) | 0.82 (0.96) | 4.94 (5.74) | units set aside;timetree flagged | units set aside;timetree flagged |
| Ichthyostraca | 60 | 51 | 0 | 0.00 (0.00) | 50.00 (58.82) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Insecta | 1086765 | 377359 | 5503 | 0.01 (0.02) | 22.39 (64.48) | 0.09 (0.26) | 2.03 (5.85) | no | no |
| Leptocardii | 12 | 9 | 0 | 166.67 (222.22) | 83.33 (111.11) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Lingulata | 5 | 5 | 0 | 0.00 (0.00) | 200.00 (200.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Malacostraca | 22544 | 18675 | 423 | 0.13 (0.16) | 84.37 (101.85) | 0.22 (0.27) | 5.94 (7.18) | genera flagged | genera flagged;timetree flagged |
| Mammalia | 5437 | 5237 | 108 | 0.00 (0.00) | 30.90 (32.08) | 0.18 (0.19) | 33.47 (34.75) | timetree flagged | timetree flagged |
| Merostomata | 8 | 8 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Monogenea | 72 | 69 | 0 | 0.00 (0.00) | 55.56 (57.97) | 0.00 (0.00) | 13.89 (14.49) | not judged: small | not judged: small |
| Monogononta | 14 | 4 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Monoplacophora | 6 | 5 | 0 | 0.00 (0.00) | 166.67 (200.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Myxini | 43 | 43 | 0 | 0.00 (0.00) | 93.02 (93.02) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Nuda | 5 | 5 | 0 | 0.00 (0.00) | 400.00 (400.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Octocorallia | 250 | 169 | 24 | 0.00 (0.00) | 108.00 (159.76) | 8.00 (11.83) | 56.00 (82.84) | not judged: small | not judged: small |
| Oligostraca_class_incertae_sedis | 1 | 1 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Ophiuroidea | 1324 | 1116 | 33 | 0.00 (0.00) | 77.04 (91.40) | 2.27 (2.69) | 0.76 (0.90) | units set aside;crowns demoted;timetree flagged | units set aside;crowns demoted;timetree flagged |
| Ostracoda | 843 | 583 | 8 | 1.19 (1.72) | 103.20 (149.23) | 0.00 (0.00) | 3.56 (5.15) | not judged: small | not judged: small |
| Palaeacanthocephala | 37 | 34 | 0 | 0.00 (0.00) | 81.08 (88.24) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Palaeonemertea | 169 | 140 | 4 | 0.00 (0.00) | 59.17 (71.43) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Pauropoda | 115 | 50 | 3 | 0.00 (0.00) | 156.52 (360.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Petromyzonti | 31 | 30 | 0 | 0.00 (0.00) | 96.77 (100.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Phoronida_class_incertae_sedis | 30 | 28 | 1 | 0.00 (0.00) | 133.33 (142.86) | 33.33 (35.71) | 0.00 (0.00) | not judged: small | not judged: small |
| Phylactolaemata | 18 | 14 | 0 | 0.00 (0.00) | 55.56 (71.43) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Pilidiophora | 451 | 271 | 9 | 0.00 (0.00) | 90.91 (151.29) | 0.00 (0.00) | 2.22 (3.69) | not judged: small | not judged: small |
| Placozoa_class_incertae_sedis | 1 | 1 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Platyhelminthes_incertae_sedis | 192 | 171 | 0 | 0.00 (0.00) | 10.42 (11.70) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Polychaeta | 7246 | 5583 | 184 | 0.28 (0.36) | 137.59 (178.58) | 0.14 (0.18) | 0.97 (1.25) | genera flagged;crowns demoted;timetree flagged | genera flagged;crowns demoted;timetree flagged |
| Polyplacophora | 498 | 443 | 13 | 0.00 (0.00) | 92.37 (103.84) | 2.01 (2.26) | 20.08 (22.57) | not judged: small | not judged: small |
| Priapulida_class_incertae_sedis | 9 | 9 | 0 | 0.00 (0.00) | 111.11 (111.11) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Protura | 62 | 42 | 0 | 0.00 (0.00) | 258.06 (380.95) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Pycnogonida | 613 | 511 | 8 | 0.00 (0.00) | 109.30 (131.12) | 0.00 (0.00) | 3.26 (3.91) | not judged: small | not judged: small |
| Remipedia | 23 | 23 | 0 | 0.00 (0.00) | 43.48 (43.48) | 0.00 (0.00) | 43.48 (43.48) | not judged: small | not judged: small |
| Reptilia | 5697 | 5611 | 37 | 0.00 (0.00) | 39.49 (40.10) | 1.05 (1.07) | 28.96 (29.41) | crowns demoted;timetree flagged | crowns demoted;timetree flagged |
| Rhabditophora | 35 | 34 | 0 | 0.00 (0.00) | 85.71 (88.24) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Rhynchonellata | 38 | 37 | 0 | 0.00 (0.00) | 26.32 (27.03) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Sagittoidea | 224 | 204 | 2 | 0.00 (0.00) | 129.46 (142.16) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Scaphopoda | 52 | 46 | 3 | 0.00 (0.00) | 192.31 (217.39) | 19.23 (21.74) | 57.69 (65.22) | not judged: small | not judged: small |
| Scyphozoa | 226 | 214 | 1 | 0.00 (0.00) | 57.52 (60.75) | 0.00 (0.00) | 8.85 (9.35) | not judged: small | not judged: small |
| Sipuncula | 210 | 162 | 4 | 0.00 (0.00) | 95.24 (123.46) | 4.76 (6.17) | 0.00 (0.00) | not judged: small | not judged: small |
| Solenogastres | 262 | 125 | 0 | 0.00 (0.00) | 53.44 (112.00) | 3.82 (8.00) | 7.63 (16.00) | not judged: small | not judged: small |
| Staurozoa | 32 | 29 | 0 | 0.00 (0.00) | 125.00 (137.93) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Stenolaemata | 115 | 92 | 2 | 0.00 (0.00) | 226.09 (282.61) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Symphyla | 215 | 70 | 0 | 0.00 (0.00) | 51.16 (157.14) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Teleostei | 25840 | 24520 | 813 | 0.35 (0.37) | 58.82 (61.99) | 0.77 (0.82) | 40.25 (42.41) | genera flagged | genera flagged;timetree flagged |
| Tentaculata | 5 | 5 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Thaliacea | 1 | 1 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| Thecostraca | 804 | 733 | 11 | 0.00 (0.00) | 133.08 (145.98) | 1.24 (1.36) | 28.61 (31.38) | not judged: small | not judged: small |
| Trematoda | 742 | 609 | 9 | 0.00 (0.00) | 47.17 (57.47) | 0.00 (0.00) | 2.70 (3.28) | not judged: small | not judged: small |
| Udeonychophora | 365 | 337 | 1 | 0.00 (0.00) | 41.10 (44.51) | 10.96 (11.87) | 0.00 (0.00) | not judged: small | not judged: small |
| Xenacoelomorpha_class_incertae_sedis | 6 | 6 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | not judged: small | not judged: small |
| (no class) | 2983 | 244 | 11 | 0.00 (0.00) | 11.06 (135.25) | 0.00 (0.00) | 0.00 (0.00) |  |  |
| (all) | 1313767 | 545323 | 8937 | 0.04 (0.10) | 28.84 (69.48) | 0.18 (0.43) | 3.73 (8.99) |  |  |
