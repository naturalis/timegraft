# Case studies: plan

The plan for the two case studies of epic [#134](https://github.com/naturalis/timegraft/issues/134), agreed in [#139](https://github.com/naturalis/timegraft/issues/139) before any case-study data is in hand. It fixes what the data have to look like, how many samples are needed, and what makes a case worth reporting, so that the choice of samples cannot be fitted to the results. Getting the data in (samples, curated genus lists, terms of use, the choice of eDentity subproject) is [#185](https://github.com/naturalis/timegraft/issues/185), which starts when the data are available; nothing in phase 1 waits for it.

| Case | Marker | Data | Status (December 2026) |
| --- | --- | --- | --- |
| CBMA (UMinho; Jorge Moutinho, Filipe Costa) | COI | Aquatic meiofauna along a stream, upstream of, at and downstream of a fish farm | Samples come with Jorge's visit to Naturalis in early spring 2027; a first genus list is in `data/iberia/allgenus_nocf_13nov26.txt`, to be curated by Jorge |
| eDentity (Vincent Merckx) | ITS2 | Soil fungi from one of eDentity's subprojects | Samples exist; which subproject is used is decided with Vincent Merckx when the work is closer |

## Why these cases

timegraft's trees should change a conclusion, not just reproduce one ([#134](https://github.com/naturalis/timegraft/issues/134)). The polytomy comparison of [#135](https://github.com/naturalis/timegraft/issues/135) shows where that can happen. On the Iberian reference run, genus crowns hold 9% of Faith's PD in samples of 100 genera with one unit each, and 32% with five units each; with one unit per genus, a star tree at timegraft's crown ages ranks samples almost exactly as timegraft does. The tree adds information where samples hold several congeners, and where many sequences match no genus, so that their place in the tree comes from placement rather than from a name. A case study is chosen to have those properties, and to ask a question where species-level measures are known to fall short.

## Input format

Each case provides three tables. The first two are what timegraft already reads (`asvs` and `asv_table` in `config/config.yaml`); the third is read by the case-study analyses, not by the pipeline.

| File | Content | Notes |
| --- | --- | --- |
| `asvs.fasta` | ASV sequences, one record per ASV id | Required. A table of taxon names alone is not enough: sequences that match no species or genus are placed by sequence, and that is where timegraft can add something |
| `asv_table.tsv` | `sample`, `asv_id`, `reads` | Read counts, not rarefied or converted to presence; controls and contaminants removed, with how this was done stated |
| `samples.tsv` | `sample`, `site`, `position` (for example distance along the stream, upstream negative), `replicate`, `date`, `marker`, `primers`, `batch` (extraction or PCR), and any further covariates | `position` and `replicate` define the design; `batch` lets the analysis check that batches do not explain the clusters |

Data held as Darwin Core (Occurrence with the DNA-derived data extension), as QIIME 2 artefacts or as BIOM files are converted to these tables by a small script committed with the case, not read by a second input path. The script is `python -m timegraft.case_study convert`; `check` checks the tables and the design, and `share` measures criterion 2 from where the ASVs went on a tree ([CBMA data and dry run](../../data/cbma/README.md)). Darwin Core remains the format for publishing the case-study data, if their terms allow.

The primer pair is recorded because it decides which part of the marker the ASVs cover, and so how matching and placement behave: the Leray fragment or the full Folmer region for COI. For eDentity it is ITS2, between the primer sites of ITS3ngs and ITS4ngs, the same data as the AI sequence identification project (to be confirmed by the lab).

## Taxon scope of the trees

Each case uses a tree pruned to a list of taxa. Until the whole-database tree sets exist ([#131](https://github.com/naturalis/timegraft/issues/131)), a regional build serves as the dry run; once they exist, the same list prunes the released tree set.

- **CBMA, COI:** the genera in Jorge's list where his marker column includes COI, curated by him (names cleaned to genera, standardised against the Catalogue of Life eXtended Release, phylum added to anchor homonyms). Genera found only with another marker (probably 18S) are recorded as out of scope, not built. Dry run: the Iberian reference run.
- **eDentity, ITS:** the fungi of the Dutch species register (Nederlands Soortenregister, NSR; ChecklistBank dataset 2014, 12,509 accepted fungal species), limited to those with a UNITE species hypothesis (SH). The reference unit is the ITS2 part of each SH. Species without an ITS sequence are left out rather than added as polytomies, since the tree is for placing ASVs. Dry run: a build of this scope ([#113](https://github.com/naturalis/timegraft/issues/113)).

Open steps for the ITS scope, done in #266 before the case is committed to:

1. **NSR to UNITE matching.** How many NSR fungal species match an SH by name, how many SHs carry no species name, and how many SHs share an identical ITS2 (SHs are delimited on the full ITS). If too few NSR species match, the scope is reconsidered before any analysis.
2. **Cutting out ITS2.** At the primer sites, as the AI sequence identification project does, so that reference units and ASVs cover the same stretch; or at the region boundaries with ITSx, as #113 plans. One is chosen and recorded. ITS2 amplicons from ITS3ngs carry almost no 5.8S, so coarse placement on 5.8S ([#113](https://github.com/naturalis/timegraft/issues/113)) does not apply to these data.
3. **Padding thin genera.** Whether genera with few NSR species are topped up with congeners from outside the register, and from where (neighbouring countries first, or a fixed minimum per genus). Soil ASVs from species missing from the register will be common, which makes this more pressing for ITS than for COI. Added units are marked, so that diversity can also be reported without them.
4. **UNITE release.** The release used by the AI sequence identification project (19 February 2025) keeps the two comparable; a newer one adds SHs. The release is named either way.

The backbone of the ITS tree is built with Fungi as its context taxon. TimeTree and the Open Tree cover fungi less well than animals, so more of its nodes will be interpolated than in the Iberian run.

## How many samples

The question is not whether there is an ecological effect but whether phylogenetic measures (Faith's PD, MPD, UniFrac) separate the sampling units better than richness and taxonomic distances (Bray-Curtis, Jaccard) do. That needs the variation within sites to set against the variation between them, so replicates matter more than many sites.

| Case | Minimum | Better |
| --- | --- | --- |
| CBMA | At least 4 positions along the stream (upstream, at the farm, and at least two distances downstream), each with at least 3 biological replicates, and at least 15 samples in all | A second season, which tests whether a pattern holds: about 30 to 50 samples |
| eDentity | One contrast or gradient of the subproject with at least 3 levels, each with at least 3 replicates, and at least 20 samples in all; a contrast of two levels qualifies only with at least 10 replicates per level | More levels of the same gradient rather than more subprojects |

The minimum is the floor that criterion 6 checks: a design below it fails that criterion. Jorge's existing design decides most of the CBMA numbers; the plan only asks that it meets the minimum. Computing cost does not limit the number of samples: the trees are pruned, not built per case.

## Selection criteria

Fixed here before any case-study data is seen. A case, or an eDentity subproject, is used when it meets all of them; where it meets them only in part, its intake issue (#185 for CBMA, #266 for eDentity) records which and why it is used anyway.

1. **A question with an expected direction**, where species-level measures are known to fall short. For CBMA: Jorge's species diversity measures did not separate the positions along the stream well. A phylogenetic hypothesis is that the farm's effluent filters out whole lineages, giving phylogenetic clustering (low MPD for a given richness) below the farm and recovery downstream. A case is useful whether or not this holds, as long as the comparison is fixed before the data are analysed.
2. **Data where the tree can make a difference**: at least a quarter of the ASVs either belong to a genus that has at least two units, or matched ASVs, in the same sample, or match no genus and are placed. The share is counted per ASV over the whole ASV table, matched and placed against the dry-run tree, before the case is committed to; the same share weighted by reads, and the two parts separately, are reported alongside it. The threshold of a quarter is a convention, set here before any data is seen: with two units per genus, genus crowns already hold 17% of Faith's PD on the Iberian reference run (#135). *Clarified on 26 December 2026 (Rutger Vos), before any data was seen:* an ASV matches no genus when it is below the matching identity (97% for COI) to every unit of the tree, also where its nearest unit makes the genus fairly clear.
3. **A comparison fixed in advance**, in #169 or #170, before the data are analysed, and reported whatever its outcome.
4. **Usable data**: no embargo that outlasts the paper, permission to deposit the ASV sequences (`asvs.fasta`), the ASV table and the sample metadata, since the analysis cannot be reproduced without the sequences, and complete metadata (the `samples.tsv` columns above).
5. **Independent of development**: samples used to set or tune timegraft's ITS settings ([#113](https://github.com/naturalis/timegraft/issues/113)) are not the samples of the case study. Either the case study uses another eDentity subproject than the development work, or the samples are split before either starts, and the split is recorded.
6. **A design that meets the minimum** in "How many samples" above.

### eDentity subprojects

To be filled in with Vincent Merckx in #266, one row per candidate subproject. The number of candidates is not yet known.

| Subproject | Question and expected direction (1) | Share of ASVs in genera with at least two units per sample, or without a genus match; at least a quarter (2) | Terms: embargo, deposit (4) | Used for ITS development? (5) | Design: levels × replicates (6) | Use? |
| --- | --- | --- | --- | --- | --- | --- |
| | | | | | | |

## Comparisons

The comparisons themselves are set out in [#169](https://github.com/naturalis/timegraft/issues/169) (CBMA) and [#170](https://github.com/naturalis/timegraft/issues/170) (eDentity): sample clustering on UniFrac from timegraft's tree set against Bray-Curtis and Jaccard on the same ASV tables and against UniFrac on the polytomy tree, with intervals over the tree set, and which taxa drive any difference. Each is committed to a file under `data/cbma/` or `data/edentity/` before the data are analysed, as the gates are. For CBMA, alpha diversity along the stream is compared as well: Faith's PD and MPD against richness, by position.

## Agenda for Jorge's visit

- The data: ASV sequences and reads per sample (not rarefied), how controls and contaminants were removed, and the `samples.tsv` columns.
- The sampling design: positions along the stream and their distances from the farm, replicates per position, dates or seasons, batches.
- The primer pair, and whether another marker (18S) was sequenced as well.
- The curated genus list, with its marker column.
- His hypothesis for the stream, written down before the analysis, and which of his species-level results it should be set against.
- Terms: what may be published, deposited and when; authorship of the case study in the consortium paper.

## Dry run

Before real data arrive, the input path and the comparison scripts can be tried on a synthetic design: samples drawn from the Iberian reference run with a stream-like structure (sites that share a pool of genera, with a lineage removed below a "farm"). This is optional, and only checks that the plumbing works; it says nothing about the cases.
