# Reference trees for validation (#24)

This directory holds the candidate trees that timegraft will be scored against (#132), and the record of why each one is independent of timegraft's own sources. It is the first deliverable of #24 (E0.1, epic #128) and feeds Gate 0 (#141).

**State on 1 December 2026: first pass.** 28 candidates found (24 in the first search, 4 more fungal ones in a second), freshness checked by script, tiers assigned. Not yet done: tip mapping, the calibration-overlap check, and the split into a calibration set and a test set. Fields marked `unverified` could not be read from the publisher's page and still need checking against the paper.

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

## What "fresh" means here

#24 asks for trees that cannot have fed timegraft's sources. The two sources and their dates:

- **Open Tree of Life synthesis 16.1**, the release in `config/config.yaml`. Its `about` call reports it was built on 20 December 2025 from 1,931 studies (2,064 trees). The newest inputs are from 2025.
- **TimeTree**, as queried by the pipeline. The cache of the Iberian run records database version `20260820`. TimeTree's published list of studies has 5,072 entries, the newest from 2025.

The check is stricter than the synthesis alone: a candidate is looked up among all 5,769 studies in OpenTree's phylesystem, so a study uploaded since 16.1 is flagged as well. A study counts as a match on the same DOI, or when the titles share at least 70% of the candidate's content words and the first author or the year (within one) agrees as well. Weaker evidence is reported as `possible` for a look by hand: the title test without author or year, or the same first author and year with at least 40% title overlap, as after a retitling. The matcher finds known positives in both lists (Espeland et al. 2018, Portik et al. 2023, Skojec et al. 2024), flags a lookalike title with the wrong author and year as `possible`, and was run on 1 December 2026.

Result: 27 of 28 candidates are in neither list. The exception is the fungal timetree of Szánthó et al. (2025), which is in the phylesystem (`ot_3138`) but not among the inputs of 16.1. It is fresh for this release and will not be for the next one.

As #24 says, this makes the trees independent of the synthesis, not fully independent. They may still share fossil calibrations or GenBank sequences with TimeTree's sources, and that is recorded per tree.

## Tiers

| Tier | Meaning | Count |
| --- | --- | --- |
| A | Fresh; dated matrix without the test marker; fossil calibrations; dated tree deposited | 5 |
| B | Fresh and independent as far as checked, but something is unconfirmed (calibrations, deposit, dating itself), or the tree is a preprint or has few tips | 14 |
| P | Fungi only: fresh, fossil-calibrated multi-locus tree with ITS as one of the loci in the dated matrix. Admitted for the ITS test, but scored and reported apart from tiers A and B (partial dependence) | 3 |
| C | Fails a criterion: COI in the dated matrix (mitogenomes or Sanger sets), most calibrations are secondary, or the dated tree is not available. Kept as a record, not used | 6 |

Tier is a working label for this pass. The final call per tree is made when the independence record below is complete.

Tier P was added on 1 December 2026 (decision by Rutger Vos, option 2 below) because fungal trees dated within genera nearly always include ITS. It applies to fungi only: animal trees with COI in the dated matrix stay in tier C, since fresh COI-free trees exist for most animal groups. Agreement between timegraft and a tier P tree is weaker evidence than agreement with an A or B tree, because both share ITS signal, and #132 must report the two separately.

## Independence record

Freshness is "absent" from both lists for every tree below unless stated. "Calibration overlap" is the check that the tree's calibrations differ from those behind TimeTree's ages for the same nodes; it has not been done for any tree yet.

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

1. **Fill the unverified fields** from the papers' full texts (calibrations, deposit, tip counts), and add the vespid article's DOI once it is out.
2. **Download the remaining dated trees** (see Tree files) and map tips to BINs (COI) or UNITE species hypotheses (ITS) through the Catalogue of Life (COL XR), recording the mapping rate.
3. **Calibration overlap**: for each tree, compare its calibrated nodes with TimeTree's answers for the same node and list shared fossils.
4. **Split** into a calibration set (#83, #145) and a test set (#132). Proposed rule, to be agreed: the test set takes the tier A trees and the largest tier B tree per phylum; the calibration set takes the rest. Tier P trees go to the test set only, since calibrating on them would feed ITS-based ages back into timegraft. The split is then fixed in the Gate 0 file (#141) before any score is computed.
5. **Search again** for the gaps above, above all Hemiptera and Crustacea.
6. **Check the calibrations of the tier P trees** (cand20, cand25, cand26) against the same rule as the others, and search for more of them, since genus-level fungal trees with ITS among other loci are common.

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

The output gives, per candidate, the phylesystem study id (or `possible: <id>`, or `absent`), whether it is in synthesis 16.1, and the matching TimeTree study (likewise). A candidate is fresh only if both say `absent`. Both scripts stop with an error if a download fails or a list comes back empty, so a failed fetch cannot pass as "absent everywhere".
