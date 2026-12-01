# Reference trees for validation (#24)

This directory holds the candidate trees that timegraft will be scored against (#132), and the record of why each one is independent of timegraft's own sources. It is the first deliverable of #24 (E0.1, epic #128) and feeds Gate 0 (#141).

**State on 1 December 2026.** 28 candidates found (24 in the first search, 4 more fungal ones in a second), freshness checked by script, tiers assigned. Seven dated trees are in `trees/`, their tips mapped (lower bounds, see below), the calibrations of five trees compared with TimeTree, and a calibration/test split proposed in `split.tsv`. Not yet done: the remaining tree files, BIN mapping against a BOLD data package, the calibrations of trees that do not deposit them, and approval of the split. Fields marked `unverified` could not be read from the publisher's page and still need checking against the paper.

## Files

| File | Content |
| --- | --- |
| `candidates.tsv` | One row per candidate tree, with the fields #24 asks for (reference, group, markers, calibrations, date, tip mapping rate, independence checks); column `bibkey` links to the library |
| `references.bib` | BibTeX library: every candidate, the data deposits of the trees where known, and TimeTree 5 |
| `scripts/fetch_source_lists.sh` | Downloads OpenTree's study list, the synthesis source list and TimeTree's study list (not committed: TimeTree's terms do not allow redistribution) |
| `scripts/check_fresh.py` | Looks up every candidate in those lists, by DOI and by title |
| `scripts/refresh_bib.py` | Replaces incomplete library entries with the publishers' records, fetched by DOI from doi.org |
| `trees/manifest.tsv` | Every known deposited file for the reference trees: source, record, licence and download status |
| `trees/<id>/` | Downloaded dated trees, with a `SOURCE.md` giving the record, licence, download date and SHA-256 per file |
| `scripts/fetch_trees.py` | Downloads the files in the manifest from Zenodo, figshare and Dryad into a local cache |
| `scripts/map_tips.py` | Maps tree tips to species, COL XR, and BINs (COI) or UNITE species hypotheses (ITS) |
| `mappings/<id>.tsv`, `mappings/summary.tsv` | Per-tip mappings and mapping rates per tree |
| `scripts/calibration_overlap.py` | Compares each tree's calibrated nodes with TimeTree's age for the same split |
| `calibrations/<id>.tsv`, `calibrations/summary.tsv` | Per-node results of that comparison |
| `split.tsv` | Proposed calibration and test sets, with the reason per tree (awaiting approval) |

## What "fresh" means here

#24 asks for trees that cannot have fed timegraft's sources. The two sources and their dates:

- **Open Tree of Life synthesis 16.1**, the release in `config/config.yaml`. Its `about` call reports it was built on 20 December 2025 from 1,931 studies (2,064 trees). The newest inputs are from 2025.
- **TimeTree**, as queried by the pipeline. The cache of the Iberian run records database version `20260820`. TimeTree's published list of studies has 5,072 entries, the newest from 2025.

The criterion is that a tree is not among timegraft's sources: it is absent from the inputs of synthesis 16.1 and from TimeTree's study list. Searching recent publications is only how candidates were found; "fresh" in this directory means meeting that criterion, whatever the publication date. Presence in OpenTree's phylesystem alone does not count against it: timegraft reads the synthesis, not the phylesystem, so a study uploaded after 16.1 was built cannot have fed it. The check still looks every candidate up among all 5,769 phylesystem studies and reports what it finds, because such a study will be in the next release. A study counts as a match on the same DOI, or when the titles share at least 70% of the candidate's content words and the first author or the year (within one) agrees as well. Weaker evidence is reported as `possible` for a look by hand: the title test without author or year, or the same first author and year with at least 40% title overlap, as after a retitling. The matcher finds known positives in both lists (Espeland et al. 2018, Portik et al. 2023, Skojec et al. 2024), flags a lookalike title with the wrong author and year as `possible`, and was run on 1 December 2026.

Freshness is decided by absence from the lists, not by publication date: a paper from before the synthesis build that the synthesis did not use is as independent of it as a later one. Four candidates were published before 20 December 2025 (cand04, cand06, cand07, cand21; column `before_synthesis`). They get a closer look for one reason: the database version TimeTree serves (`20260820`) can be newer than its published study list, so a 2025 study could be behind TimeTree's ages without being on the list. For these four, the TimeTree ages at their nodes should be compared with the tree's before scoring.

Result: all 28 candidates are fresh. One, the fungal timetree of Szánthó et al. (2025), is in the phylesystem (`ot_3138`) but not among the inputs of 16.1. It is fresh for this release and will not be for the next one.

As #24 says, this makes the trees independent of the synthesis, not fully independent. They may still share fossil calibrations or GenBank sequences with TimeTree's sources, and that is recorded per tree.

## Tiers

| Tier | Meaning | Count |
| --- | --- | --- |
| A | Fresh; dated matrix without the test marker; fossil calibrations; dated tree deposited | 2 |
| B | Fresh and independent as far as checked, but something is unconfirmed (calibrations, deposit, dating itself), or the tree is a preprint or has few tips. cand04, cand11 and cand15 meet every other A criterion and move to A once a dated tree is in hand | 17 |
| P | Fungi only: fresh, fossil-calibrated multi-locus tree with ITS as one of the loci in the dated matrix. Admitted for the ITS test, but scored and reported apart from tiers A and B (partial dependence) | 3 |
| C | Fails a criterion: COI in the dated matrix (mitogenomes or Sanger sets), most calibrations are secondary, or the dated tree is not available. Kept as a record, not used | 6 |

Tier is a working label for this pass. The final call per tree is made when the independence record below is complete.

Tier P was added on 1 December 2026 (decision by Rutger Vos, option 2 below) because fungal trees dated within genera nearly always include ITS. It applies to fungi only: animal trees with COI in the dated matrix stay in tier C, since fresh COI-free trees exist for most animal groups. Agreement between timegraft and a tier P tree is weaker evidence than agreement with an A or B tree, because both share ITS signal, and #132 must report the two separately.

## Independence record

Freshness is "absent" from both lists for every tree below unless stated. "Calibration overlap" is the check that the tree's calibrations differ from those behind TimeTree's ages for the same nodes; see Calibration overlap below for the five trees that deposit their calibrations.

### COI test (animals)

| id | Group | Data independence | Calibrations | Remarks |
| --- | --- | --- | --- | --- |
| cand01 | Elateriformia (Coleoptera) | c. 4,200 nuclear orthologs; no mitochondrial data mentioned | 14 fossils, re-evaluated | Preprint; deep nodes only |
| cand02 | Manticorini (Cicindelidae) | genomic-scale; details unverified | unverified | Publisher page not readable |
| cand03 | *Lathrobium* (Staphylinidae) | UCEs; COI trees were dated separately, from the UCE ages | 6 fossils, 1 secondary root | Use the UCE chronogram only; barcodes in BOLD (DS-LATHRO) |
| cand04 | Calliphoridae (Diptera) | anchored hybrid enrichment | fossils as minimum ages; root maximum from the fossil record | Online in late 2025, shortly before 16.1 was built, yet not in the phylesystem |
| cand07 | Ephydroidea (Diptera) | up to 1,606 nuclear genes | 4 nodes from 3 fossils | 33 tips |
| cand08 | Epeolini (Apidae) | UCEs | unverified | Within-genus test |
| cand09 | Megachilini (Megachilidae) | UCEs | unverified | |
| cand10 | Vespidae | nuclear orthologs and UCEs | unverified | Chronograms on Dryad; article not yet in Crossref |
| cand11 | Saturniidae (Lepidoptera) | UCEs | unverified | All genera; preprint since 2022, also absent from both lists |
| cand12 | Euophryini (Salticidae) | UCEs | salticid fossils | 300 tips |
| cand13 | Miturgidae, Systariidae (Araneae) | UCEs | unverified | |
| cand14 | Heteroconchia (Bivalvia) | nuclear BUSCO genes from genomes | 14 fossils | Deep nodes, few tips |
| cand15 | Articulata (Crinoidea) | transcriptomes and exon capture | unverified | Dating files on Dryad |
| cand16 | Gobiiformes | UCEs | 9 fossils; root prior from earlier studies | Check separately against McCraney et al. 2025 |
| cand17 | Alestidae (Characiformes) | UCEs (dated alone) | 3 fossils and a root constraint | 38 tips; 2025 SSRN preprint also absent from both lists |
| cand22 | Systellognatha (Plecoptera) | nuclear genomes and transcriptomes | unverified | Dating not confirmed |
| cand05, 06, 23, 24 | Luciliinae, Chloropidae, Lygaeoidea, Triozidae | COI in the dated matrix | | Tier C |

### ITS test (fungi)

| id | Group | Data independence | Calibrations | Remarks |
| --- | --- | --- | --- | --- |
| cand19 | Agaricaceae s.l. | genome-scale backbone; ITS in the multi-locus set | unverified | Online 23 December 2025, three days after 16.1 was built; usable only if the dated tree is the genome-scale one |
| cand21 | Fungi | genomes | 27 fossils and 17 relative constraints from gene transfers | Class and order depths; in the phylesystem, not in 16.1 |
| cand18 | Basidiomycota | 1,123 BUSCO genes, 353 genomes | 3 fixed ages in r8s, no maxima | Tier C: the dated tree is only a figure |
| cand28 | *Thelephora* | single-copy orthologs, 11 genomes | 3 fossil-based node ranges | Only one split within the genus |
| cand20 | Russulales | ITS one of 4 loci (ITS, LSU, *rpb2*, *tef1*) | fossils | Tier P; family and genus depths |
| cand25 | *Phaeolus* | ITS one of 2 loci (ITS, nLSU) | unverified | Tier P; genus level; strongest dependence |
| cand26 | *Amanita* sect. *Amanita* | ITS one of 4 loci (ITS, LSU, RPB2, TEF1); the 467-gene tree is undated | unverified | Tier P; section level |
| cand27 | *Trichoderma* | 436 orthogroups from genomes | root fixed at 394 Ma from TimeTree | Tier C: calibrated on TimeTree |

## Coverage and gaps

**COI.** The A and B trees cover 10 orders across 4 phyla: Coleoptera, Diptera, Hymenoptera, Lepidoptera, Plecoptera and Araneae (Arthropoda); Bivalvia (Mollusca); Crinoidea (Echinodermata); Gobiiformes and Characiformes (Chordata). On paper that meets the threshold proposed for Gate 0 (#141: at least 10 orders or families across phyla). It will not hold if tip mapping or the unverified fields remove trees, so the count must be redone after both.

Groups searched without a fresh, usable candidate: Hemiptera (only mitogenome trees), Trichoptera, Ephemeroptera, Odonata, Orthoptera, Collembola, Acari, Myriapoda, Crustacea (a peracarid and a copepod phylogenomic study were found, but dating is not confirmed), Annelida, Cnidaria, Platyhelminthes, Nematoda, amphibians. Hemiptera and Crustacea matter most for BOLD and marine invertebrates.

**ITS.** Three usable candidates (cand19, cand21, cand28). Two are dated at family depth or deeper; the third (*Thelephora*) adds a single split within a genus. A second, targeted search for genus-level fungal trees (ectomycorrhizal genera, *Aspergillus*, *Penicillium*, *Fusarium*, *Trichoderma*, lichens, early-diverging lineages) found the same pattern each time:

- trees dated within a genus or section put ITS in the dated matrix, usually with LSU, *rpb2* and *tef1* (*Phaeolus*, *Amanita*, Russulales, Hymenochaetales);
- trees dated on genomes, without ITS, have few tips per genus (*Thelephora*, a 17-genome *Butyriboletus* study), or borrow their calibrations from TimeTree (*Trichoderma*).

Under the original rule, the ITS test could only be scored at family depth and above. Two ways forward were considered:

1. **Keep the rule** and release ITS without an accuracy claim below family level, as the Gate 0 proposal allows.
2. **Admit multi-locus trees that include ITS** for fungi, as a separate tier that is reported apart from the independent ones. That would bring in cand20, cand25 and cand26 and give genus-level tests. The price is partial dependence: ITS is one of two to five loci in those matrices, so agreement with timegraft is weaker evidence than for an ITS-free tree.

**Decision (1 December 2026): option 2.** cand20, cand25 and cand26 form tier P. The ITS test is now scored at two levels: family depth and above on the independent trees (cand19, cand21, cand28), and down to genus and section level on tier P, reported separately. Tier P trees still need their calibrations checked: a tree calibrated on TimeTree or on ITS-based secondary ages would drop to C.

## Next steps

1. **Approve or change the split** in `split.tsv` (see Proposed calibration and test sets), then fix the test set in the Gate 0 file (#141) before any score is computed.
2. **Rerun the BIN mapping against a BOLD data package** (`map_tips.py --bcdm`); the current COI rates are lower bounds from GBIF's subset of BOLD.
3. **Calibrations from the papers** for the trees that do not deposit them (cand02, cand10, cand21, and every tree still to be downloaded), with the shared-fossil check that TimeTree cannot answer.
4. **Get the remaining dated trees**: publisher supplements by hand, author requests (cand07, cand11, cand15 and the trees without a deposit), or a rerun of the crinoid dating from its deposited inputs.
5. **Fill the unverified fields** from the papers' full texts, and add the vespid article's DOI once it is out.
6. **Check the calibrations of the tier P trees** (cand20, cand25, cand26) against the same rule as the others, and search for more of them.
7. **Search again** for the gaps above, above all Hemiptera and Crustacea.

## Tree files

`trees/manifest.tsv` lists every deposited file found so far, `trees/<id>/` holds the files committed. Only openly licensed deposits (CC0, CC BY) are committed; publisher supplements under other terms are not. State on 1 December 2026:

| Status | Trees |
| --- | --- |
| Committed | cand02 (Manticorini), cand03 (*Lathrobium*), cand08 (*Triepeolus*), cand10 (Vespidae), cand16 (Gobiiformes), cand17 (Alestidae), cand21 (Fungi) |
| Deposit without the dated tree | cand11 (Saturniidae: alignments only), cand15 (Crinoidea: MCMCTree inputs only, committed for their calibrations) |
| No deposit found yet | cand01, cand04, cand09, cand12, cand13, cand14, cand19, cand20, cand22, cand25, cand26 |
| No usable deposit | cand07 (Zenodo record restricted), cand28 (figshare record has no tree) |

Time units differ: cand03 and cand10 (MCMCTree) are in units of 100 million years, the others in Ma. Each `SOURCE.md` states the unit, the root age and what must be pruned.

Deposits were found by searching DataCite for datasets that cite each article's DOI, and Zenodo and figshare by title. What blocks the rest:

- **Dryad** serves files only to authenticated API clients, and refuses its web download route to scripts. `fetch_trees.py` uses an API account if `DRYAD_CLIENT_ID` and `DRYAD_CLIENT_SECRET` are set (never commit them); otherwise the files must be downloaded by hand from the DOI pages into the cache. Downloads are handed over to `dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com`, which must be reachable.
- **figshare** hands downloads over to Cloudflare R2 storage (`*.r2.cloudflarestorage.com`), which must be reachable from where the script runs.
- **Publisher supplements** (Wiley, Oxford, Elsevier, Royal Society, MDPI, bioRxiv) refuse scripted access. For trees with no deposit, the supplement has to be checked by hand, or the authors asked.

```bash
python3 -I data/validation/scripts/fetch_trees.py data/validation/trees/manifest.tsv /tmp/treecache
```

## Tip mappings

`scripts/map_tips.py` maps every tip of the seven trees in hand, in three steps:

1. **Label to name**, by each tree's own rule: voucher and specimen codes dropped, abbreviated genera expanded (`l_` is *Lathrobium*), code tables applied (cand10, cand21). Tips named only to genus, and labels whose abbreviation the deposit does not explain (`l_mbe_sibiricum`, `synl_lobrathiforme`, `o_lapidicola`), are not mapped further.
2. **Name to COL XR**, with `timegraft.col.resolve_name` against the release the pipeline uses (316691, COL26.10 XR), with the tree's family, order or class as context.
3. **COL name to units.** For COI, the BINs of BOLD records identified as the tip name or COL's accepted name. For ITS, the UNITE species hypotheses under the species in UNITE's checklist.

| Tree | Ingroup tips | Mapped to a BIN or SH | Rate | Exactly one unit (all tips) |
| --- | --- | --- | --- | --- |
| cand02 Manticorini (Cicindelinae) | 36 | 11 | 0.31 | 17 |
| cand03 *Lathrobium* | 68 | 32 | 0.47 | 25 |
| cand08 Epeolini | 84 | 48 | 0.57 | 44 |
| cand10 Vespidae | 81 | 48 | 0.59 | 23 |
| cand16 Gobiiformes | 268 | 197 | 0.74 | 102 |
| cand17 Alestidae | 37 | 26 | 0.70 | 16 |
| cand21 Fungi (ITS) | 114 | 80 | 0.70 | 30 |

Ingroups are defined in the script, per tree: the tiger beetles without the 13 ground beetle genera, `l_` tips for *Lathrobium*, the genera of Epeolini, Vespidae without the bee outgroups, Gobiiformes without the two beryciform and holocentriform outgroups, Alestidae without *Hepsetus*, and for the fungi the smallest clade holding every tip COL places in a fungal phylum (which takes in one aphelid, *Paraphelidium*).

**The COI rates are lower bounds.** BOLD's portal refuses scripted queries, so BINs come from GBIF's copy of the BOLD public records (dataset iBOL), which is a subset: common North American species such as *Triepeolus cameroni* have no records there at all. GBIF also files these records under their BIN and keeps BOLD's species identification only in `verbatimIdentification`, which cannot be filtered on; the script therefore reads all records of each genus once. The proper source is the BOLD data package the pipeline reads: `map_tips.py --bcdm BOLD_Public.tsv` (or `.parquet`) uses it instead, and should be run before the rates are used for anything.

Several units per species are kept and counted (`units`, `n_units`): split BINs are common, and UNITE species carry SHs at several distance thresholds. Which BIN or SH stands for a tip is a decision for the scoring (#132).

## Calibration overlap

`scripts/calibration_overlap.py` takes each calibrated node of a tree, finds the split at that node in the reference tree, and asks TimeTree for the age of the same split. The two sides go to TimeTree as NCBI ids of their genera, or of their species when both sides fall in one genus, found through COL XR. A COL match whose lineage contradicts the tree (a spider genus *Meta* for a crinoid code `META`) is rejected.

Five trees deposit their calibrations: *Lathrobium* and the crinoids as MCMCTree bounds in the input tree, *Triepeolus*, the gobies and Alestidae as BEAST priors (central 95% given below).

| Tree | Calibrated nodes | TimeTree dates the split | TimeTree inside the window |
| --- | --- | --- | --- |
| cand03 *Lathrobium* | 6 | 0 | 0 |
| cand15 Crinoidea | 13 | 1 | 0 |
| cand08 Epeolini | 1 | 1 | 0 |
| cand16 Gobiiformes | 10 | 6 | 2 |
| cand17 Alestidae | 4 | 3 | 1 |

What it shows:

- **Little overlap.** TimeTree has an age for 11 of the 34 calibrated nodes, and only 3 of those fall inside the calibration window. At the other nodes, the calibrations put the reference ages where TimeTree does not. Often the reference tree is much younger: the goby *Simpsonigobius* calibration (16.9 to 19.8 Ma) against TimeTree's 36.7 Ma from 17 studies.
- **The three nodes where they agree** are the goby root (TimeTree 95.6 Ma, prior 94.3 to 106.0 Ma, a secondary prior from earlier phylogenomic studies), the goby *Paralates* node (35.9 against 33.9 to 38.2 Ma) and the Alestidae root constraint against *Hepsetus* (79.7 against 60.5 to 107.5 Ma). Agreement between timegraft and the reference tree at these nodes is weak evidence, and #132 should report them apart.
- ***Lathrobium* and the crinoids** sit almost entirely outside TimeTree: none of *Lathrobium*'s calibrated nodes and one of the crinoids' are dated there. Their ages cannot echo TimeTree's at those nodes.
- **What it cannot show** is a shared fossil: TimeTree does not report which fossils its studies used. That part of the independence criterion stays with the papers.

The tiger beetle, vespid and fungal deposits do not include their calibrations, so those three need the papers.

## Proposed calibration and test sets

**Proposal, awaiting approval.** `split.tsv` assigns all 22 tier A, B and P candidates: the seven trees in hand definitively, the others provisionally. Rules:

1. Tier P trees go to the test set only: calibrating on them would feed ITS-based ages back into timegraft.
2. Within each class, tier A trees go to the test set first.
3. Where a class has two or more trees, both sets get at least one, so that the per-class thresholds (#83) can be set and tested in the same class.
4. Trees with replicate or leave-one-out calibration runs go to the calibration set, because they measure the spread that the uncertainty constants (#145) need.
5. A class with a single tree puts it in the test set, so the accuracy claim covers the class.

For the trees in hand:

| Set | Trees |
| --- | --- |
| Test | cand03 *Lathrobium* (A), cand08 Epeolini, cand16 Gobiiformes (A), cand21 Fungi |
| Calibration | cand02 Manticorini, cand10 Vespidae (seven leave-one-out runs), cand17 Alestidae |

Once approved, the test set goes into the Gate 0 file (#141), which has to be committed before #24 reports any score. Trees that arrive later are assigned by the same rules before any score of them is computed.

## Citing the trees

`references.bib` has one entry per candidate (38 entries in all), keyed as in the `bibkey` column, separate `@misc` entries for the data deposits of cand02, cand08, cand10, cand11, cand15, cand16 and cand17 (keys ending in `_data`), the preprints of cand11 and cand17, and TimeTree 5. Article data come from Crossref and deposit data from the Dryad and Zenodo records (1 December 2026). Deposit titles are kept as the repository gives them, including "Phylogenomic of extant Crinoidea".

Each entry has `x-check`: `complete` (32 entries) or `incomplete` (6), with what is missing in `x-todo`. Four of the incomplete ones are articles published online and not yet in an issue (cand11, cand12, cand14, cand16), which only lack volume and issue. The others are the vespid article, which is not yet in Crossref, and the *Trichoderma* article, whose record could not be read. The extra fields are ignored by BibTeX and biblatex.

To fill the gaps from the publishers' metadata:

```bash
python3 -I data/validation/scripts/refresh_bib.py data/validation/references.bib
```

This fetches BibTeX from doi.org for every incomplete entry with a DOI, keeps the citation keys and `keywords`, and marks the entry complete; the old file is kept as `references.bib.bak`. Run it once the online-first articles have been given an issue, and review the diff. Only the vespid article has no DOI yet.

## Rerunning the freshness check

```bash
bash data/validation/scripts/fetch_source_lists.sh /tmp/sources
python3 -I data/validation/scripts/check_fresh.py \
  /tmp/sources/all_studies.json /tmp/sources/synth_about.json \
  /tmp/sources/timetree_refs.json data/validation/candidates.tsv
```

The output gives, per candidate, the phylesystem study id (or `possible: <id>`, or `absent`), whether it is in synthesis 16.1, the matching TimeTree study (likewise), `fresh` (`yes`, `no`, or `check` when a `possible` needs a look by hand) and `before_synthesis`. Both scripts stop with an error if a download fails or a list comes back empty, so a failed fetch cannot pass as "absent everywhere".

To rerun the mappings and the calibration check (both cache their web queries in a JSON file outside the repository):

```
python3 -I data/validation/scripts/map_tips.py data/validation CACHE.json [--bcdm BOLD_Public.tsv]
python3 -I data/validation/scripts/calibration_overlap.py data/validation CACHE.json BEAST_XML_DIR
```

`BEAST_XML_DIR` holds the BEAST 2 input files of cand08, cand16 and cand17 as `<id>.xml`, taken from their Dryad deposits (see `trees/manifest.tsv`); they are 14 MB together and not committed.
