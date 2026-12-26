# Reference trees for validation (#24)

This directory holds the candidate trees that timegraft will be scored against (#132), and the record of why each one is independent of timegraft's own sources. It is the first deliverable of #24 (E0.1, epic #128) and feeds Gate 0 (#141).

**State on 3 December 2026.** 54 candidates: 28 from two literature searches and 26 from a scan of the data repositories (see Repository scan). Freshness is checked by script and tiers are assigned. 28 dated trees are in `trees/`. The tips of 27 are mapped, with COI BINs from the BOLD data package `BOLD_Public.30-Oct-2026` and ITS species hypotheses from UNITE. The calibrations of 15 are compared with TimeTree, and the calibration and test sets are fixed in the Gate 0 file. Not yet done: the calibrations of trees that do not deposit them, and the tree files of candidates without a usable deposit. Fields marked `unverified` still need checking against the paper or the deposit.

**Update, 3 and 4 December 2026 (#176).** Calibrations are now recorded and checked against TimeTree for 27 trees, thirteen of them new: from the papers and their supplements (cand02, cand10, cand21, cand31, cand35, cand39, cand42, cand52) and from deposited input files (cand29, cand41, cand44, cand47, cand53). cand45 is tier C and dropped from the calibration set (secondary calibrations only), and cand38 from the test set (COI in the dated matrix). A BEAST 2 prior with `useOriginate="true"` is now placed on the stem; of the BEAST inputs read so far only cand47 uses it. The Gate 0 count is in Gate 0 count below.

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
| `trees/<id>/calibrations.tsv` | Calibrations transcribed from a paper or from a deposited input file the comparison cannot read, with their source (#176) |
| `scripts/gate0_metric1.py` | Counts Gate 0 metrics 1a, 1b, 2a and 2b from these records |
| `scoring.tsv` | The dated COI trees as `score_trees.py` reads them: file, format, time unit in Ma, and the set and phylum of `split.tsv` |
| `scripts/score_trees.py` | Scores a run against these trees: Gate 2 metrics G2.1 to G2.3 (#157 to #159), see Scoring below |
| `inventory.tsv`, `scripts/scoring_inventory.py` | The inputs of the scoring with their checksums, and the candidates that are declared but have no tree to score |
| `scan/` | Scripts and results of the repository scan: every deposit found, its freshness and what was decided |
| `split.tsv` | Calibration and test sets, with the reason per tree (approved 1 December 2026; fixed in the Gate 0 file) |

## What "fresh" means here

#24 asks for trees that cannot have fed timegraft's sources. The two sources and their dates:

- **Open Tree of Life synthesis 16.1**, the release in `config/config.yaml`. Its `about` call reports it was built on 20 December 2025 from 1,931 studies (2,064 trees). The newest inputs are from 2025.
- **TimeTree**, as queried by the pipeline. The cache of the Iberian run records database version `20260820`. TimeTree's published list of studies has 5,072 entries, the newest from 2025.

The criterion is that a tree is not among timegraft's sources: it is absent from the inputs of synthesis 16.1 and from TimeTree's study list. Searching recent publications is only how candidates were found; "fresh" in this directory means meeting that criterion, whatever the publication date. Presence in OpenTree's phylesystem alone does not count against it: timegraft reads the synthesis, not the phylesystem, so a study uploaded after 16.1 was built cannot have fed it. The check still looks every candidate up among all 5,769 phylesystem studies and reports what it finds, because such a study will be in the next release. A study counts as a match on the same DOI, or when the titles share at least 70% of the candidate's content words and the first author or the year (within one) agrees as well. Weaker evidence is reported as `possible` for a look by hand: the title test without author or year, or the same first author and year with at least 40% title overlap, as after a retitling. The matcher finds known positives in both lists (Espeland et al. 2018, Portik et al. 2023, Skojec et al. 2024), flags a lookalike title with the wrong author and year as `possible`, and was run on 1 December 2026.

Freshness is decided by absence from the lists, not by publication date: a paper from before the synthesis build that the synthesis did not use is as independent of it as a later one. Candidates published before 20 December 2025 are marked in the column `before_synthesis`: four from the literature searches (cand04, cand06, cand07, cand21) and most of the repository scan. They get a closer look for one reason: the database version TimeTree serves (`20260820`) can be newer than its published study list, so a 2025 study could be behind TimeTree's ages without being on the list. For these, the TimeTree ages at their nodes are compared with the tree's before scoring.

Result: all 28 candidates of the literature searches are fresh. One, the fungal timetree of Szánthó et al. (2025), is in the phylesystem (`ot_3138`) but not among the inputs of 16.1. It is fresh for this release and will not be for the next one. Of the 26 candidates of the repository scan, one fails (cand51, through its preprint) and four others are in the phylesystem only (see Repository scan).

As #24 says, this makes the trees independent of the synthesis, not fully independent. They may still share fossil calibrations or GenBank sequences with TimeTree's sources, and that is recorded per tree.

## Tiers

| Tier | Meaning | Count |
| --- | --- | --- |
| A | Fresh; dated matrix without the test marker; fossil calibrations; dated tree deposited | 7 |
| B | Fresh and independent as far as checked, but something is unconfirmed (calibrations, deposit, dating itself), or the tree is a preprint or has few tips. cand04, cand11 and cand15 meet every other A criterion and move to A once a dated tree is in hand, and several trees from the repository scan once their calibrations are read | 35 |
| P | Fungi only: fresh, fossil-calibrated multi-locus tree with ITS as one of the loci in the dated matrix. Admitted for the ITS test, but scored and reported apart from tiers A and B (partial dependence) | 3 |
| C | Fails a criterion: COI in the dated matrix (mitogenomes or Sanger sets), most calibrations are secondary, the dated tree is not available, or an earlier version of the study is a synthesis input. Kept as a record, not used | 11 |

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
| cand10 | Vespidae | USCO amino acids (dated); UCEs for topology only | 6 fossils (uniform, narrow) on genus crowns; secondary root 155 to 169 Ma | Chronograms on Dryad; article published 30 September 2026 (doi:10.1111/syen.70071) |
| cand11 | Saturniidae (Lepidoptera) | UCEs | unverified | All genera; preprint since 2022, also absent from both lists |
| cand12 | Euophryini (Salticidae) | UCEs | salticid fossils | 300 tips |
| cand13 | Miturgidae, Systariidae (Araneae) | UCEs | unverified | |
| cand14 | Heteroconchia (Bivalvia) | nuclear BUSCO genes from genomes | 14 fossils | Deep nodes, few tips |
| cand15 | Articulata (Crinoidea) | transcriptomes and exon capture | unverified | Dating files on Dryad |
| cand16 | Gobiiformes | UCEs | 9 fossils; root prior from earlier studies | Check separately against McCraney et al. 2025 |
| cand17 | Alestidae (Characiformes) | UCEs (dated alone) | 3 fossils and a root constraint | 38 tips; 2025 SSRN preprint also absent from both lists |
| cand22 | Systellognatha (Plecoptera) | nuclear genomes and transcriptomes | unverified | Dating not confirmed |
| cand29 | Cicadidae (Hemiptera) | 490 AHE loci (50 dated); mitogenomes only for ML trees | fossil tips under FBD (16 on the backbone), origin and crown priors per subfamily run | Preprint; priors from the BEAST 2 inputs on Zenodo |
| cand30 | Paraneoptera (Hemiptera, Thysanoptera, Psocodea) | 2,395 nuclear genes from transcriptomes | 23 fossils | Tier A; deep nodes only; in the phylesystem (ot_2611), not in 16.1 |
| cand31 | Atyidae: Caridella group (Decapoda) | exon capture, 1,334 nuclear genes | one fossil (*Delclosia*) on the root | In the phylesystem (ot_3238), not in 16.1; ingroup ages rest on rates |
| cand32 | Cypridinidae (Ostracoda) | transcriptomes | unverified | |
| cand33 | Odonata | target enrichment, c. 940 loci | fossils, in the deposited MCMCTree input | All families, 67% of genera; in the phylesystem (ot_3289) |
| cand34 | *Orthetrum* (Libellulidae) | AHE | secondary only, from cand33 | Tier C: calibrated on a test tree's ages; dropped from the calibration set |
| cand35 | Crassiclitellata (Annelida) | transcriptomes | leech cocoon minimum, one secondary (Hormogastridae, 67 to 97 Ma), root 201 to 520 Ma | Earthworms |
| cand36 | Anthozoa (Cnidaria) | 25 UCE and exon loci dated in BEAST 2 | 6 fossils (Supplementary Table 5 of Quattrini et al. 2020) and a Cambrian root fossil, exponential priors | Tier A; 234 species; dated tree found on figshare with Quattrini et al. 2020 (#179) |
| cand37 | Ophiuroidea | exon capture, 273 kbp | fossils | 79 taxa dated in BEAST |
| cand38 | Echinoidea | transcriptomes, morphology and 5 Sanger loci including COI | 95 fossil tips (FBD), 10 node calibrations | Tier C from 4 December 2026: COI in the dated matrix; dropped from the test set |
| cand39 | Scorpiones | transcriptomes | 15 fossil nodes and a root maximum (Table S5) | 100 scorpions |
| cand40 | Orthoptera | phylogenomic data | unverified | |
| cand41 | Phasmatodea | transcriptomes, c. 2,274 genes | 5 fossils (exponential priors), uniform root | 38 Phasmatodea; deposited XML differs from the article at two nodes |
| cand42 | Mantodea | transcriptomes (1KITE) | 6 fossil minima, all on outgroup nodes | 51 Mantodea; no mantodean fossil, so mantis ages are not pinned |
| cand43 | Nerioidea (Diptera) | 3,216 single-copy orthologs | unverified | Article not yet identified |
| cand44 | Bibionomorpha (Diptera) | transcriptomes, genomes, AHE | 5 data-driven priors from fossil counts (rootBBB) | |
| cand45 | Sphingidae (Lepidoptera) | 537 AHE loci | secondary only | Tier C from 3 December 2026; dropped from the calibration set |
| cand46 | Heliozelidae (Lepidoptera) | up to 1,049 nuclear genes | fossil and secondary | |
| cand47 | Crematogastrini (Formicidae) | c. 1,800 UCEs | unverified | 153 species |
| cand48 | Lucanidae (Coleoptera) | phylogenomic | unverified | Article not yet identified |
| cand49 | Cucujiformia (Coleoptera) | 810 single-copy loci | unverified | Article not yet identified |
| cand50 | Agamidae (Squamata) | exons and UCEs | unverified | Online 13 December 2025 |
| cand05, 06, 23, 24 | Luciliinae, Chloropidae, Lygaeoidea, Triozidae | COI in the dated matrix | | Tier C |
| cand51 | Tinamidae (Aves) | whole genomes | | Tier C: its 2024 preprint is an input of synthesis 16.1 (ot_2384) |
| cand56 | Neogastropoda (Mollusca) | exon capture, 900 loci (amino acids), 140-taxon subsample | 18 fossil bounds on family crowns; root maximum 200 Ma secondary | Tier A (secondary root maximum accepted, 4 December 2026); found in the third-phylum search (#179) |

### ITS test (fungi)

| id | Group | Data independence | Calibrations | Remarks |
| --- | --- | --- | --- | --- |
| cand19 | Agaricaceae s.l. | genome-scale backbone; ITS in the multi-locus set | unverified | Online 23 December 2025, three days after 16.1 was built; usable only if the dated tree is the genome-scale one |
| cand21 | Fungi | genomes | 27 constraints on 23 nodes (fossil minima, soft maxima), 17 relative constraints from gene transfers; shares fossils with Floudas et al. 2012 | Class and order depths; in the phylesystem, not in 16.1 |
| cand52 | Fungi | multigene: nucSSU, nucLSU, rpb1, rpb2, ef1a and 126 bp of 5.8S; no ITS1 or ITS2 | 13 fossil minima and a root prior; shares fossils with Floudas et al. 2012 | Stays tier B (decision to confirm) |
| cand53 | Agaricomycetes | genome-scale tree, and a 5,284-species multigene tree | genome tree: 9 two-sided hard bounds, all narrow | Score the genome-scale tree; the multigene tree is tier P if it holds ITS |
| cand54 | Boletaceae | 1,764 single-copy genes, 418 genomes | unverified | Genome-scale and within genera: the first ITS-free tree below family level; dated tree file not yet seen |
| cand18 | Basidiomycota | 1,123 BUSCO genes, 353 genomes | 3 fixed ages in r8s, no maxima | Tier C: the dated tree is only a figure |
| cand28 | *Thelephora* | single-copy orthologs, 11 genomes | 3 fossil-based node ranges | Only one split within the genus |
| cand20 | Russulales | ITS one of 4 loci (ITS, LSU, *rpb2*, *tef1*) | fossils | Tier P; family and genus depths |
| cand25 | *Phaeolus* | ITS one of 2 loci (ITS, nLSU) | unverified | Tier P; genus level; strongest dependence |
| cand26 | *Amanita* sect. *Amanita* | ITS one of 4 loci (ITS, LSU, RPB2, TEF1); the 467-gene tree is undated | unverified | Tier P; section level |
| cand27 | *Trichoderma* | 436 orthogroups from genomes | root fixed at 394 Ma from TimeTree | Tier C: calibrated on TimeTree |

## Coverage and gaps

**COI.** With the repository scan, the A and B trees cover 25 orders, or classes where a tree spans several orders, in 6 phyla:

- Arthropoda: Coleoptera, Diptera, Hymenoptera, Lepidoptera, Plecoptera, Hemiptera, Thysanoptera, Psocodea, Odonata, Orthoptera, Phasmatodea, Mantodea, Araneae, Scorpiones, Decapoda, Myodocopida (Ostracoda);
- Annelida: Crassiclitellata;
- Cnidaria: Anthozoa;
- Mollusca: Bivalvia;
- Echinodermata: Crinoidea, Ophiuroidea, Echinoidea;
- Chordata: Gobiiformes, Characiformes, Squamata.

This is on paper: only seven of these trees are in hand, and a tree counts at Gate 0 only once its tree file, independence record and BIN mapping are complete.

Still without a usable candidate: Trichoptera, Ephemeroptera, Collembola, Acari, Myriapoda, peracarid crustaceans (amphipods and isopods), Gastropoda, Porifera, Bryozoa, Platyhelminthes and Nemertea. For Hemiptera, Odonata and Crustacea, the gaps of the first search, the scan found fresh trees.

**ITS.** The repository scan added three (see below). From the first two searches, three usable candidates (cand19, cand21, cand28). Two are dated at family depth or deeper; the third (*Thelephora*) adds a single split within a genus. A second, targeted search for genus-level fungal trees (ectomycorrhizal genera, *Aspergillus*, *Penicillium*, *Fusarium*, *Trichoderma*, lichens, early-diverging lineages) found the same pattern each time:

- trees dated within a genus or section put ITS in the dated matrix, usually with LSU, *rpb2* and *tef1* (*Phaeolus*, *Amanita*, Russulales, Hymenochaetales);
- trees dated on genomes, without ITS, have few tips per genus (*Thelephora*, a 17-genome *Butyriboletus* study), or borrow their calibrations from TimeTree (*Trichoderma*).

Under the original rule, the ITS test could only be scored at family depth and above. Two ways forward were considered:

1. **Keep the rule** and release ITS without an accuracy claim below family level, as the Gate 0 proposal allows.
2. **Admit multi-locus trees that include ITS** for fungi, as a separate tier that is reported apart from the independent ones. That would bring in cand20, cand25 and cand26 and give genus-level tests. The price is partial dependence: ITS is one of two to five loci in those matrices, so agreement with timegraft is weaker evidence than for an ITS-free tree.

**Decision (1 December 2026): option 2.** cand20, cand25 and cand26 form tier P. The ITS test is now scored at two levels: family depth and above on the independent trees (cand19, cand21, cand28), and down to genus and section level on tier P, reported separately. Tier P trees still need their calibrations checked: a tree calibrated on TimeTree or on ITS-based secondary ages would drop to C.

## Next steps

State after #176 (3 December 2026); the tasks of that issue, in order of their effect on Gate 0.

1. **Calibrations: done** for every A and B tree in hand on 4 December 2026, from the papers, their supplements and deposited input files (cand02, cand10, cand21, cand29, cand31, cand35, cand39, cand41, cand42, cand44, cand47, cand52, the cand53 genome tree). cand38 turned out to have COI in its dated matrix and is dropped (tier C).
2. **cand45: done.** Dropped, see the Gate 0 file and `trees/cand45/SOURCE.md`.
3. **Remaining dated trees**: authors are not asked (decision of 3 December 2026), so candidates whose deposit has no dated tree (cand07, cand11, cand32, cand54) stay unavailable unless a tree turns up in a publisher supplement. A rerun of the crinoid dating (cand15) from its deposited inputs remains possible.
4. **Fill the unverified fields** from the papers' full texts. No row of a tree that counts at Gate 0 has one left; 16 rows of trees that do not count still do.
5. **Check the calibrations of the tier P trees** (cand20, cand25, cand26) against the same rule as the others, and search for more of them. None of the three has a dated tree in hand.
6. **Search again** (#179) for a third phylum at Gate 0. Done 4 December 2026, see [Third-phylum search](#third-phylum-search-179): cand36 (Cnidaria) and cand56 (Mollusca) count, and metric 1a passes.

## Tree files

`trees/manifest.tsv` lists every deposited file found so far, `trees/<id>/` holds the files committed. Only openly licensed deposits (CC0, CC BY) are committed; publisher supplements under other terms are not. State on 1 December 2026:

| Status | Trees |
| --- | --- |
| Committed | cand02 (Manticorini), cand03 (*Lathrobium*), cand08 (*Triepeolus*), cand10 (Vespidae), cand16 (Gobiiformes), cand17 (Alestidae), cand21 (Fungi); from the repository scan: cand29 to cand31, cand33, cand35 to cand50, cand52, cand53 (cand36 from figshare, found in the third-phylum search); cand56 (Neogastropoda, Zenodo) |
| Deposit without the dated tree | cand11 (Saturniidae: alignments only), cand15 (Crinoidea: MCMCTree inputs only, committed for their calibrations), cand32 (Cypridinidae: scripts and figures only), cand54 (Boletaceae: genome assemblies only) |
| No deposit found yet | cand01, cand04, cand09, cand12, cand13, cand14, cand19, cand20, cand22, cand25, cand26 |
| No usable deposit | cand07 (Zenodo record restricted), cand28 (figshare record has no tree) |

Time units differ: most MCMCTree outputs (cand03, cand10, cand30, cand33, cand39, cand40, cand42, cand43, cand46, cand48, the cand49 FigTree files and the cand53 genome tree) are in units of 100 million years, the others in Ma. Each `SOURCE.md` states the unit, the root age and what must be pruned.

Deposits were found by searching DataCite for datasets that cite each article's DOI, and Zenodo and figshare by title. What blocks the rest:

- **Dryad** serves files only to authenticated API clients, and refuses its web download route to scripts. `fetch_trees.py` uses an API account if `DRYAD_CLIENT_ID` and `DRYAD_CLIENT_SECRET` are set (never commit them); otherwise the files must be downloaded by hand from the DOI pages into the cache. Downloads are handed over to `dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com`, which must be reachable.
- **figshare** hands downloads over to Cloudflare R2 storage (`*.r2.cloudflarestorage.com`), which must be reachable from where the script runs.
- **Publisher supplements** (Wiley, Oxford, Elsevier, Royal Society, MDPI, bioRxiv) refuse scripted access. For trees with no deposit, the supplement has to be checked by hand, or the authors asked.

```bash
python3 -I data/validation/scripts/fetch_trees.py data/validation/trees/manifest.tsv /tmp/treecache
```

## Repository scan

The first two searches went through the literature and favoured recent papers. Once the criterion became absence from timegraft's sources rather than a publication date (#24, 1 December 2026), older trees qualified too. These are found most easily from the other side, through the data repositories, which also tells at once whether a dated tree was deposited. Scripts and results are in `scan/`:

1. **Harvest** (`harvest.py`): 2,820 queries to Dryad, Zenodo and figshare, each a group name crossed with a dating term ("divergence time", "chronogram", "MCMCTree", "fossil calibration" and six more). The 94 groups are the gaps of the first search, the other animal orders and classes in BOLD, and fungal groups. Result: 1,554 deposits.
2. **Screen** (`screen.py`): kept the deposits whose title, keywords or description mention dating, and dropped duplicates, population-level studies and the candidates already listed. Result: 407 studies.
3. **Article metadata** (`crossref.py`): title, first author and date of the linked article from Crossref, so that the freshness check matches articles, not deposit titles.
4. **Freshness**: `scripts/check_fresh.py` against the same source lists as before. 285 studies are absent from synthesis 16.1 and from TimeTree's list.
5. **Triage by hand**, of 65 of the 285 chosen for groups that add orders or phyla, and for fungi: data in the dated matrix, calibrations, number of tips, and whether a dated tree is in the deposit. 26 were added as cand29 to cand54. Every decision is in `scan/results.tsv`.

What the scan showed:

- **TimeTree's curation has gaps.** Several well-known phylogenomic studies are not on its list: Johnson et al. 2018 on hemipteroid insects, Song et al. 2020 on Orthoptera, Lutzoni et al. 2018 and Varga et al. 2019 on fungi. A search of the list by topic confirmed each absence.
- **Preprints count.** The tinamou study (cand51) is absent under its published title, but its 2024 preprint, under another title, is an input of synthesis 16.1; the check flagged it as possible by author and year. It fails the criterion and is tier C. A preprint under the same title as its article is caught by the title match; one under another title is caught only if the first author and year match, so the remaining risk is a preprint retitled and from an earlier year.
- **Older trees get the extra check.** 15 of the new candidates in tiers A, B and P were published before synthesis 16.1 was built, and their ages are compared with TimeTree's before scoring, as for the earlier ones.
- **Most new candidates are tier B.** Their dated matrices are known from the deposits, but calibrations and tip counts still have to be read from the papers. Three are tier A (cand30 hemipteroids, cand33 Odonata, cand37 Ophiuroidea). One, cand34, turned out to be calibrated only on cand33's ages and is tier C.

## Scoring

`scripts/score_trees.py` computes the metrics that `data/gates/gate-1/GATE.md` fixes for Gate 2, from the folder of a finished run, which it only reads. **The test trees have not been scored.** The script takes the calibration set unless it is given `--set test`, which is for a release.

```bash
export PYTHONPATH=src
SCORE="python data/validation/scripts/score_trees.py"
# once, when a build has ended: what its files are, to be committed
python data/validation/scripts/run_files.py RUN RUN_MANIFEST > RUN_FILES
# G2.1 and G2.3, over all units of the run
$SCORE RUN --manifest RUN_MANIFEST --run-files RUN_FILES --set test --out SCORES
# the report with placed BINs
$SCORE RUN --manifest RUN_MANIFEST --run-files RUN_FILES --set test --placed --out SCORES_PLACED
# G2.2: both runs over the units that both have, the legacy run first
$SCORE LEGACY --manifest LEGACY_MANIFEST --run-files LEGACY_FILES --set test --shared-with RUN --replicates none --out SCORES_LEGACY
$SCORE RUN --manifest RUN_MANIFEST --run-files RUN_FILES --set test --shared-with LEGACY --legacy SCORES_LEGACY --out SCORES_G2.2
```

`RUN` and `LEGACY` are output folders of a run and of the same records built with [`legacy.yaml`](../iberia/consistency/benchmark/legacy.yaml). A manifest names the seeds of a tree set, so the legacy run needs at least one replicate (`replicates.n: 1`) for its scores to count. A run without a manifest takes `--configfile` with the files it was built with, and its scores are diagnostic.

Whether a verdict is one of Gate 2 is in the column `standing` of `verdict.tsv`. It is `official` only if all of this holds, and otherwise `diagnostic`, with the reasons:

- the whole declared test set of this repository, with `scoring.tsv`, `split.tsv`, `inventory.tsv` and `bin_names.tsv` as they are in the commit that is checked out, not only in the working tree; a set somewhere else is diagnostic, however consistent;
- one BOLD package behind everything: by the committed `mappings/summary.tsv` every COI mapping, as it is now (`mapping_sha256`), was made with the package of `bin_names.json` (`unit_source_sha256`), and by its manifest so was the run (`inputs.bold_package`);
- scripts without uncommitted changes;
- a run known by its manifest, whose files have the checksums of a committed `run_files.json`. The manifest alone names the settings, records and seeds, and two builds can share those;
- all replicates;
- for G2.2, a comparison made as above, with a legacy run whose manifest also names its BOLD package and the same records as this one.

Nothing in the script stops a second scoring of the test set; that it is scored once per release is a rule.

| File | Content |
| --- | --- |
| `nodes.tsv` | Per node of a dated tree: its age, that of the same species' common ancestor in the run, the source of that age, whether the node matches, and the interval over the replicates |
| `genera.tsv` | Per genus with at least five shared species: the quartet distance of timegraft, of the star (B1) and of 100 random trees (B2), with patristic correlations. A genus divided into graft units (#151) is one genus, by the [mapping of Gate 1b](../gates/gate-1b/GATE.md#the-independent-test-trees) |
| `trees.tsv` | Per dated tree: the species shared and why others were left out, and the clade distance (normalised Robinson-Foulds), whole and with one species per genus |
| `summary.tsv` | Error factor, ratio and coverage by source, phylum, age class, tree and `pinned` (calibrated where TimeTree agrees), over the matching nodes and over all |
| `species.tsv` | The BIN that stands for each species |
| `pairs.tsv` | For G2.2, per source of an age: the nodes compared with the legacy run, and how many were not and why (no such node there, other species or BINs, no match there) |
| `scoring.json` | What was scored: checksums of the dated trees, mappings, run and scripts, the settings, the replicates, and the declared trees that are not among them |
| `verdict.tsv` | G2.1 to G2.3 against their criteria, and their standing |

G2.2 compares a node only if it has the same species, represented by the same BINs, in both runs and matches in both. Scores that were made from other dated trees, mappings or units of time, or by another version of the scripts, are refused.

`bin_names.tsv` has the species names in every BIN of the mappings with their numbers of records, counted by `scripts/bin_names.py` from the BOLD package the mappings were made with. Both sides of "more than half" come from it, by one rule for what a name is (at the top of that script): short epithets count, placeholders such as `Aus sp. 1` do not. The script refuses another package than the one in `mappings/summary.tsv` (`unit_source_sha256`), a mapping without exactly one row there, and a mapping that has changed since its row was written (`mapping_sha256`), as after an interrupted `map_tips.py`. Both it and the scorer refuse counts that do not give those of the mappings exactly. A synonym that BOLD uses and the mapping does not know counts as another species, so the rule errs towards leaving a BIN out. **The table is not made yet:** the package is on srv-0002, where the BOLD build is running. Until it is committed every score is `diagnostic`. The steps, in this order, once the build has ended:

1. `map_tips.py data/validation CACHE --bcdm PACKAGE`. The mappings of 3 December do not record the package's checksum. They also miss records under the accepted name for a few tips: where COL gives a subgenus (`Bembidion (Plataphus) ...`) or has the tree's name as a synonym. Both are fixed in the script.
2. `bin_names.py PACKAGE`. It refuses until step 1 has ended for every tree.
3. `scoring_inventory.py`, and commit the mappings, the table and the inventory together.


`inventory.tsv` is the list of what is scored, committed before any test tree is: per tree of `scoring.tsv` the checksums of the tree, its mapping, its calibrations and `bin_names.tsv`. It also names the COI candidates of `split.tsv` that are **not** scored because no dated tree is in hand: for the test set cand01, cand04, cand11, cand12, cand14, cand15 and cand32. `python data/validation/scripts/scoring_inventory.py` writes it again after a change that is meant, for example when one of those trees arrives. cand29 comes as six trees that overlap, so a split that two of them hold counts twice in G2.1 and G2.2; a genus counts once in G2.3.

**Decision (25 December 2026, Rutger Vos), before any dated tree was scored:** "the matching node" of G2.1 and G2.2 is a node with the same shared species in both trees. Only these nodes decide; the figures over all nodes are reported next to them. How species, nodes and sources are matched is at the top of the script.

**Decisions (26 December 2026, Rutger Vos), before any dated tree was scored:**

1. **Which BIN stands for a species.** Only a BIN in which more than half of the records with a species name have that species' name; of those, the one with most of its records, by the same count (so with subspecies). A species without such a BIN is left out (`mixed_unit` in `trees.tsv`). A BIN that two species of one dated tree share still stands for neither.
2. **Placed BINs.** The verdicts are on `grafted.tre`. BINs that did not fit their genus are placed afterwards and are not in it, and its genera are clades by construction, so this can flatter the run. Two reports go next to the verdicts: the scores of `timegraft.tre` (`--placed`), and per dated tree the number of genera that are not clades in it and in the run.
3. **Unresolved quartets** (G2.3). A quartet that the run leaves unresolved does not contradict the dated tree. It costs 2/3, what a guess among the three splits costs on average, so that resolving nothing earns nothing. Quartets that the dated tree leaves unresolved do not count.

## Tip mappings

`scripts/map_tips.py` maps every tip of the trees in hand, in three steps:

1. **Label to name**, by each tree's own rule: voucher and specimen codes dropped, abbreviated genera expanded (`l_` is *Lathrobium*), code tables applied (cand10, cand21, and keys from the papers' supplements for cand39, cand40 and cand53), family or tribe tokens skipped (cand29, cand33, cand44), and for cand49 the genus recovered by pairing its two trees (one labels `Byturusochraceus`, the other `Cle_Byt_ochraceus`). Tips named only to genus, undescribed taxa (`genus13_MelaleucaAusSA`, `Pseliastis_PhebaliumAusWA`) and abbreviations the deposit does not explain (`l_mbe_sibiricum`) are not mapped further.
2. **Name to COL XR**, with `timegraft.col.resolve_name` against the release the pipeline uses (316691, COL26.10 XR), with the tree's family, order or class as context.
3. **COL name to units.** For COI, the BINs of BOLD records identified as the tip name or COL's accepted name. For ITS, the UNITE species hypotheses under the species in UNITE's checklist.

| Tree | Ingroup tips | Mapped to a BIN or SH | Rate | Exactly one unit (all tips) |
| --- | --- | --- | --- | --- |
| cand02 Manticorini (Cicindelinae) | 36 | 11 | 0.31 | 17 |
| cand03 *Lathrobium* | 68 | 33 | 0.49 | 26 |
| cand08 Epeolini | 84 | 57 | 0.68 | 53 |
| cand10 Vespidae | 81 | 54 | 0.67 | 27 |
| cand16 Gobiiformes | 268 | 213 | 0.79 | 104 |
| cand17 Alestidae | 37 | 28 | 0.76 | 18 |
| cand21 Fungi, genome timetree (ITS) | 114 | 80 | 0.70 | 30 |
| cand29 Cicadidae | 159 | 58 | 0.36 | 39 |
| cand30 Paraneoptera | 171 | 105 | 0.61 | 56 |
| cand31 Atyidae: Caridella group | 167 | 50 | 0.30 | 19 |
| cand33 Odonata | 586 | 271 | 0.46 | 203 |
| cand35 Crassiclitellata | 34 | 10 | 0.29 | 2 |
| cand37 Ophiuroidea | 79 | 39 | 0.49 | 24 |
| cand39 Scorpiones | 100 | 46 | 0.46 | 27 |
| cand40 Orthoptera | 50 | 28 | 0.56 | 14 |
| cand41 Phasmatodea | 37 | 12 | 0.32 | 11 |
| cand42 Mantodea | 49 | 21 | 0.43 | 16 |
| cand43 Nerioidea | 30 | 4 | 0.13 | 11 |
| cand44 Bibionomorpha | 32 | 25 | 0.78 | 12 |
| cand45 Sphingidae | 310 | 294 | 0.95 | 174 |
| cand46 Heliozelidae | 40 | 7 | 0.17 | 8 |
| cand47 Crematogastrini | 155 | 64 | 0.41 | 17 |
| cand48 Lucanidae | 41 | 15 | 0.37 | 9 |
| cand49 Cucujiformia | 134 | 81 | 0.60 | 37 |
| cand50 Agamidae | 55 | 24 | 0.44 | 10 |
| cand52 Fungi, Lutzoni et al. (ITS) | 197 | 139 | 0.71 | 45 |
| cand53 Agaricomycetes, genome tree (ITS) | 100 | 79 | 0.79 | 27 |

Ingroups are defined in the script, per tree: by a test on each tip (the tiger beetles without the 13 ground beetle genera, `l_` tips for *Lathrobium*, the genera of Epeolini, Vespidae without the bee outgroups, Gobiiformes without their two outgroup orders, Alestidae without *Hepsetus*, cicadas by family), or as the smallest clade holding every tip COL places in the group (the fungi, and every other tree of the repository scan). For cand46 the clade rule would fail (*Plesiozela* is sister to the other Heliozelidae, so their smallest clade takes in the outgroups), and its seven outgroup tips are listed instead. cand47 has no ingroup rule yet, so all its tips count.

Trees with coded tips, mapped through keys from the papers (3 December 2026):

- **cand39** (scorpions) abbreviates every genus to its initial (`Sboyerae`, `Cagilis`), and **cand40** (Orthoptera) labels 51 of its 60 tips with 1KITE library identifiers (`INSjdsTAQRAAPEI_46`). Both now have a key from the article's supplement: `trees/cand39/tip_key.tsv` from Table S1 (Dryad version 2) and `trees/cand40/tip_key.tsv` from Supplementary Data 1 on the journal's site, which pairs each identifier with its species. Tips identified only to genus (*sp.*, *cf.*, *aff.*) are mapped at genus rank. The rates in the table above use the keys.
- **cand53**: the genome-scale chronogram, the tree to score, labels tips with JGI genome codes (`Copmar1`). `trees/cand53/tip_key.tsv` names them from Supplementary Table 1 of the article's Supplementary Information and its Methods (three genomes added for the calibrations), and the rate above is now for the genome tree. Before the key it was 0.56 (292 of 525), on one of the ten FastDate samples of the multigene tree.

Trees that cannot be mapped yet:

- **cand38** (sea urchins): dropped on 4 December 2026, as COI is in its dated matrix (tier C). Its tips were genera and families, including fossils.

Low rates have different causes. cand43 (Nerioidea, 0.13, most of its BINs belong to the outgroups) and cand46 (Heliozelidae, 0.17, mostly undescribed species) are groups with few public barcodes; cand35 (earthworms) has many tips named only to genus.

**COI rates are from a BOLD data package.** BINs come from `BOLD_Public.30-Oct-2026.parquet`, matched on its `species` field for `COI-5P` records with a BIN (run on 3 December 2026 with `map_tips.py --bcdm`). An earlier run used GBIF's copy of the BOLD public records, a subset; against the package the rates rose by up to a quarter of the ingroup (cand31, atyid shrimps: 0.05 to 0.30) and fell for none. Tips whose name differs from BOLD's identification and from COL's accepted name still go unmapped, so the rates stay conservative. Without `--bcdm` the script falls back to the GBIF route.

Several units per species are kept and counted (`units`, `n_units`): split BINs are common, and UNITE species carry SHs at several distance thresholds. Which BIN or SH stands for a tip is a decision for the scoring (#132).

## Calibration overlap

`scripts/calibration_overlap.py` takes each calibrated node of a tree, finds the split at that node in the dated tree, and asks TimeTree for the age of the same split. The two sides go to TimeTree as NCBI ids of their genera, or of their species when both sides fall in one genus, found through COL XR. A COL match whose lineage contradicts the tree (a spider genus *Meta* for a crinoid code `META`) is rejected. Calibrations are read from MCMCTree input trees (`B()`, `L()`, `U()` and the shorthand `'>0.28<3.2'`) or from BEAST XML priors (central 95%). Where an input tree shortens labels (`GEODE7708_Lib_...` for `GEODE7708_Libellulidae_...`), taxa are matched by their voucher. Where it labels the same specimens differently, an explicit key translates them: `trees/cand46/input_to_dated_tips.tsv`, built from the labels and checked by topology (the relabelled input tree and the dated tree are identical).

Twenty-seven trees have their calibrations recorded (cand45 aside): fifteen in deposited input files read directly (cand47 since #176), cand44 and cand53 from their MCMCTree inputs since #176, and ten more through `trees/<id>/calibrations.tsv`, a table transcribed from the paper or from a deposited input file the script cannot read (BEAST 1, FBD runs), with the node given by tips or by a COL clade from the tree's tip mapping. Skew-t and skew-normal priors (`ST()`, `SN()`) are summarised by simulation.

| Tree | Calibrated nodes | Two-sided windows | TimeTree dates the split | of which in a narrow window | TimeTree inside a narrow window |
| --- | --- | --- | --- | --- | --- |
| cand03 *Lathrobium* | 6 | 6 | 0 | 0 | 0 |
| cand08 Epeolini | 1 | 1 | 1 | 1 | 0 |
| cand15 Crinoidea | 13 | 13 | 1 | 0 | 0 |
| cand16 Gobiiformes | 10 | 10 | 6 | 6 | 2 |
| cand17 Alestidae | 4 | 4 | 3 | 3 | 1 |
| cand30 Paraneoptera | 24 | 0 | 17 | 0 | 0 |
| cand33 Odonata | 22 | 21 | 12 | 1 | 1 |
| cand37 Ophiuroidea | 12 | 9 | 3 | 0 | 0 |
| cand40 Orthoptera | 10 | 10 | 9 | 3 | 1 |
| cand43 Nerioidea | 7 | 0 | 2 | 0 | 0 |
| cand45 Sphingidae (dropped) | 9 | 9 | 9 | 9 | 1 |
| cand46 Heliozelidae | 2 | 1 | 1 | 0 | 0 |
| cand48 Lucanidae | 6 | 6 | 2 | 2 | 0 |
| cand49 Cucujiformia | 11 | 10 | 5 | 5 | 3 |
| cand50 Agamidae | 11 | 6 | 9 | 6 | 4 |
| cand21 Fungi (genome timetree) | 23 | 4 | 18 | 2 | 1 |
| cand29 Cicadidae (FBD priors) | 6 | 5 | 0 | 0 | 0 |
| cand35 Crassiclitellata | 3 | 2 | 0 | 0 | 0 |
| cand39 Scorpiones | 16 | 6 | 11 | 1 | 1 |
| cand41 Phasmatodea | 6 | 6 | 4 | 3 | 0 |
| cand42 Mantodea | 6 | 0 | 6 | 0 | 0 |
| cand44 Bibionomorpha | 5 | 5 | 5 | 4 | 2 |
| cand52 Fungi, Lutzoni et al. | 14 | 0 | 9 | 0 | 0 |
| cand53 Agaricomycetes, genome tree | 9 | 9 | 6 | 5 | 4 |
| cand10 Vespidae | 7 | 7 | 1 | 1 | 0 |
| cand31 Atyidae | 1 | 1 | 0 | 0 | 0 |
| cand02 Manticorini | 6 | 6 | 2 | 0 | 0 |
| cand47 Crematogastrini | 7 | 7 | 6 | 4 | 3 |

A window counts as narrow when it is two-sided and its upper bound is at most twice its lower bound. Only there can a calibration impose an age close to TimeTree's; a minimum age, or a range up to the root maximum, only keeps a node older than its fossil.

What it shows:

- **Little overlap.** Leaving out cand45 (below), TimeTree has an age for 139 of 248 calibrated nodes. 47 of those have a narrow window, and TimeTree falls inside 23 of them. Before #176 the counts were 71 of 139, 27 and 12. At the other nodes, the calibrations put the reference ages where TimeTree does not, or only bound them from below.
- **The nodes where they agree** are weak evidence, and #132 reports them apart, as Gate 0 requires: the goby root and *Paralates* node (cand16), the Alestidae root (cand17), three nodes of Cucujiformia (cand49), four in the Agamidae tree (cand50, one of them between its iguanian outgroups) one of Odonata (cand33) and the crown of Orthoptera (cand40). They are the rows with `tt_in_window` = yes in a narrow window in `calibrations/`.
- **Most of the new trees calibrate with fossil minimum ages.** cand30 (23 fossils), cand33 and cand43 have no narrow windows, or only one, so their ages are not pulled towards TimeTree's at the calibrated nodes.
- **cand45 (hawkmoths) is dropped.** At 6 of its 9 calibrated nodes the deposited dated tree lies outside the windows of the deposited input tree (an internal node at 41 Ma against a prior of 76 to 102.5 Ma), and the input repeats five windows, so it cannot be the tree that was run. The deposit's README calls them secondary calibrations, which makes the tree tier C on that ground alone. Its numbers are left out of the totals above.
- **What it cannot show** is a shared fossil: TimeTree does not report which fossils its studies used. That part of the independence criterion stays with the papers.

Not checked: cand38, tier C since 4 December 2026 (COI in the dated matrix). In cand29 the fossils are tips too; only its origin and crown priors are compared, and TimeTree dates none of those splits.

**New trees (#176), what stands out.** cand42 (Mantodea) calibrates only outgroup nodes, so its mantis ages rest on rates, not on any calibration; the same holds within the Caridella group for cand31 (one fossil, on the root) and for the tiger beetles of cand02, whose only ingroup fossil calibrates crown Cicindelidae; the dated tree puts that node at 161 Ma, far above its prior window of 41 to 91 Ma. cand10 is the opposite: six narrow uniform windows fix its genus crowns, and the dated tree puts each inside its window, which confirms where they sit. cand41's deposited BEAST file places two fossils on other nodes than the article's Table 1; the file is what was run and is recorded. cand52 and cand21 cannot place every node from the text: Lutzoni et al. moved three fossils to "the next deeper well-supported node" without naming it, and their chytrid calibration falls on a node that also holds the Dikarya. cand53's genome tree has hard bounds, most with an upper limit twice the lower: five of the six nodes TimeTree dates have a narrow window, and TimeTree falls inside four of them, which is weak evidence at those nodes.

**Shared fossils, checked by hand.** TimeTree reports no fossils, so the check is against the studies on its list. Floudas et al. 2012 (on the list) calibrated with *Archaeomarasmius leggetti*, *Quatsinoporites cranhamii* and *Paleopyrenomycites devonicus*; cand21 (calibrations 9, 13, 14) and cand52 (nodes B, H, J) use the same three, and so probably does the cand53 genome tree (fossils named in the article, not checked). All three are minimum ages, so they keep a node older than the fossil without pulling it to TimeTree's age. Ward et al. 2015 (on the list) is the source of cand47's seven calibrations (TimeTree falls inside three of its four narrow windows), cand10's root is a secondary age after Perrard et al. 2017 (not on the list; TimeTree's age falls outside the window), and Kawahara et al. 2019 (on the list) is a likely source of cand45's secondary ages; cand45 is dropped. For the other new trees no shared fossil was found among the studies on the list, which is not proof that there is none.

## Third-phylum search (#179)

Searched on 4 December 2026 for fresh, fossil-calibrated, COI-free dated trees in Mollusca, Annelida, Cnidaria and Echinodermata with at least 20 barcoded species in one order, and for the arthropod gaps. Sources: web search, the Dryad, Zenodo and figshare APIs, and the freshness check (`check_fresh.py`) against the lists of 1 December 2026.

| Tree | Group | Outcome |
| --- | --- | --- |
| McFadden et al. 2021 with Quattrini et al. 2020 (cand36) | Anthozoa | **In hand.** The article's Dryad Table S1 points to the figshare record of Quattrini et al. 2020, which holds the BEAST MCC tree (238 tips) and the BEAST XML (CC BY 4.0). Tier A: Quattrini et al. (2020) confirm six fossil calibrations and a fossil root. Calibration check run. Mapped through GBIF only: 77 of 234 ingroup tips; Scleractinia 17 of 42, Scleralcyonacea 17 of 25, Malacalcyonacea 16 of 55 |
| Vaga et al. 2025 | Scleractinia | Not fresh: input of synthesis 16.1 (ot_3066) |
| O'Hara et al. 2025 (cand55) | Ophiuroidea, 2,699 samples | Tier C: COI is a partition of the dated matrix |
| Mongiardino Koch et al. 2022 | Echinoidea | Not fresh: input of synthesis 16.1 (ot_3050) |
| Mongiardino Koch et al. 2023 | Holothuroidea | Not dated; 39 terminals |
| DeLeo et al. 2024 | Octocorallia | Fresh; dated tree builds on cand36 and adds mtMutS taxa; deposit is 4.4 GB; not taken further |
| Phuong et al. 2019 | *Conus* (Neogastropoda), 314 species | Fresh, 12 fossil calibrations, exon capture; dated tree only as a PDF figure in the deposit |
| Abdelkrim et al. 2018 | Conoidea (Neogastropoda) | Fresh; MrBayes, 5 fossil calibrations, about 36 tips dated. Only the alignment (data set 2) is deposited, on a figshare private link; no dated tree. Its lineages are inside cand56 |
| Fedosov et al. 2026 (cand56) | Neogastropoda, 677 taxa; MCMCTree on a 140-taxon subsample | **In hand.** Zenodo deposit (CC BY 4.0) holds both chronograms and the MCMCTree input. 18 fossil bounds and a root bound with a secondary maximum: tier A (the root maximum accepted). Calibration check run. Mapped through GBIF only: 28 of 125 ingroup tips, already above 20 |
| Fedosov et al. 2024 | Neogastropoda, 112 taxa | Not dated |
| Li et al. 2025 | Bivalvia (UCEs) | Not dated at species level |
| Pfeiffer et al. 2019 (Unioverse) | Unionida | Not dated |
| Anderson et al. 2017 (cand35) | Crassiclitellata | Already in hand; 10 mapped ingroup tips |
| Frandsen et al. 2024 | Trichoptera, 207 species | Not fresh: input of synthesis 16.1 (ot_2701) |
| García-Girón et al. 2024 | aquatic insect orders, genera | Sanger supermatrix at genus level; not taken further |

Outcome (4 December 2026, BOLD data package): cand56 gives Neogastropoda 43 mapped ingroup tips and cand36 gives three anthozoan orders (43, 39 and 21), so metric 1a reaches 17 orders in 4 phyla. Ephemeroptera and peracarid crustaceans gave no fresh, dated, COI-free tree in this pass.

The BOLD data package is not in the cloud session. The mapping is run where it is, with `python3 -I data/validation/scripts/map_tips.py data/validation CACHE.json --only cand36,cand56 --bcdm BOLD_Public.30-Oct-2026.parquet`, and the resulting `mappings/` files are pushed to the branch of #179.

## Calibration and test sets

**Approved on 1 December 2026** (Rutger Vos) and fixed in the Gate 0 file, `data/gates/gate-0/GATE.md` (#141, PR #173). The approval covered the 22 tier A, B and P candidates of the literature searches, including the 15 not yet in hand, so that no tree is assigned after its ages are known. Rules:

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

Trees found later are assigned by the same rules and added to the Gate 0 file in a commit of their own before any score of them is computed. A tree may be dropped from a set, with the reason recorded there, but not moved to the other.

**The trees of the repository scan** (cand29 to cand54, except cand51 in tier C) are assigned by the same rules and fixed in the Gate 0 file in a commit of their own (amendment of 2 December 2026):

| Set | Trees |
| --- | --- |
| Test | cand29, cand30, cand31, cand32, cand33, cand35, cand36, cand37, cand39, cand40, cand41, cand42, cand44, cand47, cand48, cand50, cand53, cand56 (cand38 was assigned here and dropped on 4 December 2026: COI in the dated matrix; cand56 added on 4 December 2026, #179) |
| Calibration | cand43, cand46, cand49, cand52, cand54 (cand34 was assigned here and dropped on 2 December 2026: calibrated only on cand33's ages; cand45 dropped on 3 December 2026: secondary calibrations only) |

Within Insecta, which already has trees in both sets, the rules say nothing about individual trees. There the rules are applied per order: an order with a single tree puts it in the test set (rules 2 and 5), and an order with several trees gets at least one in each set (rule 3), the largest or tier A tree going to the test set. Kingdom-level and class-level fungal trees are treated alike: cand52 joins the calibration set because cand21 is already a test tree at the same depth, and cand54 because Agaricomycetes already has cand19 and cand53 as test trees. This reading of the rules within a class was approved on 2 December 2026.

## Gate 0 count

Recounted on 4 December 2026 (#179; first count 3 December 2026, #176) with `scripts/gate0_metric1.py`, which applies the conditions of the Gate 0 file to the records here: tier A or B, tree in hand, independence record complete (a calibration check run, or its absence explained), not dropped, and at least 20 ingroup tips per order mapped to BINs from a BOLD data package (COI), or at least 20 ingroup tips mapped to UNITE species hypotheses (ITS).

```
Metric 1a (calibration and test sets): 17 orders in 4 phyla
  Arthropoda	Coleoptera	cand03 (33 tips, test), cand49 (78 tips, calibration)
  Arthropoda	Decapoda	cand31 (50 tips, test)
  Arthropoda	Diptera	cand44 (24 tips, test)
  Arthropoda	Hemiptera	cand29 (57 tips, test), cand30 (76 tips, test)
  Arthropoda	Hymenoptera	cand08 (57 tips, test), cand10 (54 tips, calibration), cand47 (64 tips, test)
  Arthropoda	Mantodea	cand42 (21 tips, test)
  Arthropoda	Odonata	cand33 (271 tips, test)
  Arthropoda	Orthoptera	cand40 (28 tips, test)
  Arthropoda	Scorpiones	cand39 (46 tips, test)
  Chordata	Apogoniformes	cand16 (29 tips, test)
  Chordata	Characiformes	cand17 (28 tips, calibration)
  Chordata	Gobiiformes	cand16 (181 tips, test)
  Chordata	Squamata	cand50 (24 tips, test)
  Cnidaria	Malacalcyonacea	cand36 (43 tips, test)
  Cnidaria	Scleractinia	cand36 (39 tips, test)
  Cnidaria	Scleralcyonacea	cand36 (21 tips, test)
  Mollusca	Neogastropoda	cand56 (43 tips, test)
Metric 1b (test set alone): 16 orders in 4 phyla
Waiting on an incomplete record (orders not yet counted): 0
Metric 2a: 3 qualifying of 3 in hand: cand21, cand52, cand53
Metric 2b: 0 qualifying of 0 in hand: 
```

- **Metric 1a passes**: 17 orders in 4 phyla, against at least 10 in at least 3. Cnidaria counts through cand36 (Malacalcyonacea, Scleractinia, Scleralcyonacea) and Mollusca through cand56 (Neogastropoda), both mapped against the BOLD data package on 4 December 2026 (#179). Before #179 the count was 13 orders in 2 phyla.
- **Metric 1b**: 16 orders in 4 phyla.
- **Metric 2a**: three ITS trees qualify (cand21, cand52 and the cand53 genome tree). cand52 stays tier B on the reading that 126 bp of 5.8S without ITS1 or ITS2 is not ITS in the dated matrix.
- **Metric 2b**: no tier P tree is in hand.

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
python3 -I data/validation/scripts/calibration_overlap.py data/validation CACHE.json BEAST_XML_DIR [--only cand21,cand52]
python3 -I data/validation/scripts/gate0_metric1.py data/validation
```

`BEAST_XML_DIR` holds the BEAST 2 input files of cand08, cand16 and cand17 as `<id>.xml`, taken from their Dryad deposits (see `trees/manifest.tsv`); they are 14 MB together and not committed. With `--only`, just the trees named are rerun and the other rows of `calibrations/summary.tsv` are kept, so trees with a `calibrations.tsv` can be rerun without the BEAST files.
