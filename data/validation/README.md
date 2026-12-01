# Reference trees for validation (#24)

This directory holds the candidate trees that timegraft will be scored against (#132), and the record of why each one is independent of timegraft's own sources. It is the first deliverable of #24 (E0.1, epic #128) and feeds Gate 0 (#141).

**State on 1 December 2026: first pass.** 24 candidates found, freshness checked by script, tiers assigned. Not yet done: tip mapping, the calibration-overlap check, and the split into a calibration set and a test set. Fields marked `unverified` could not be read from the publisher's page and still need checking against the paper.

## Files

| File | Content |
| --- | --- |
| `candidates.tsv` | One row per candidate tree, with the fields #24 asks for (reference, group, markers, calibrations, date, tip mapping rate, independence checks); column `bibkey` links to the library |
| `references.bib` | BibTeX library: every candidate, the data deposits of the trees where known, and TimeTree 5 |
| `scripts/fetch_source_lists.sh` | Downloads OpenTree's study list, the synthesis source list and TimeTree's study list (not committed: TimeTree's terms do not allow redistribution) |
| `scripts/check_fresh.py` | Looks up every candidate in those lists, by DOI and by title |
| `scripts/refresh_bib.py` | Replaces incomplete library entries with the publishers' records, fetched by DOI from doi.org |

## What "fresh" means here

#24 asks for trees that cannot have fed timegraft's sources. The two sources and their dates:

- **Open Tree of Life synthesis 16.1**, the release in `config/config.yaml`. Its `about` call reports it was built on 20 December 2025 from 1,931 studies (2,064 trees). The newest inputs are from 2025.
- **TimeTree**, as queried by the pipeline. The cache of the Iberian run records database version `20260820`. TimeTree's published list of studies has 5,072 entries, the newest from 2025.

The check is stricter than the synthesis alone: a candidate is looked up among all 5,769 studies in OpenTree's phylesystem, so a study uploaded since 16.1 is flagged as well. A study counts as a match on the same DOI, or when the titles share at least 70% of the candidate's content words and the first author or the year (within one) agrees as well. Weaker evidence is reported as `possible` for a look by hand: the title test without author or year, or the same first author and year with at least 40% title overlap, as after a retitling. The matcher finds known positives in both lists (Espeland et al. 2018, Portik et al. 2023, Skojec et al. 2024), flags a lookalike title with the wrong author and year as `possible`, and was run on 1 December 2026.

Result: 23 of 24 candidates are in neither list. The exception is the fungal timetree of Szánthó et al. (2025), which is in the phylesystem (`ot_3138`) but not among the inputs of 16.1. It is fresh for this release and will not be for the next one.

As #24 says, this makes the trees independent of the synthesis, not fully independent. They may still share fossil calibrations or GenBank sequences with TimeTree's sources, and that is recorded per tree.

## Tiers

| Tier | Meaning | Count |
| --- | --- | --- |
| A | Fresh; dated matrix without the test marker; fossil calibrations; dated tree deposited | 5 |
| B | Fresh and independent as far as checked, but something is unconfirmed (calibrations, deposit, dating itself), or the tree is a preprint or has few tips | 13 |
| C | Fails a criterion: the test marker is in the dated matrix (COI in mitogenomes or Sanger sets, ITS in fungal multi-locus sets), most calibrations are secondary, or the dated tree is not available. Kept as a record, not used | 6 |

Tier is a working label for this pass. The final call per tree is made when the independence record below is complete.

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
| cand20 | Russulales | ITS in the dated matrix | fossils | Tier C |

## Coverage and gaps

**COI.** The A and B trees cover 10 orders across 4 phyla: Coleoptera, Diptera, Hymenoptera, Lepidoptera, Plecoptera and Araneae (Arthropoda); Bivalvia (Mollusca); Crinoidea (Echinodermata); Gobiiformes and Characiformes (Chordata). On paper that meets the threshold proposed for Gate 0 (#141: at least 10 orders or families across phyla). It will not hold if tip mapping or the unverified fields remove trees, so the count must be redone after both.

Groups searched without a fresh, usable candidate: Hemiptera (only mitogenome trees), Trichoptera, Ephemeroptera, Odonata, Orthoptera, Collembola, Acari, Myriapoda, Crustacea (a peracarid and a copepod phylogenomic study were found, but dating is not confirmed), Annelida, Cnidaria, Platyhelminthes, Nematoda, amphibians. Hemiptera and Crustacea matter most for BOLD and marine invertebrates.

**ITS.** Two usable candidates (cand19, cand21), dated at family depth or deeper, none within genera. This is the outcome #24 expected for fungi. Unless a genus-level fungal tree turns up, ITS should be released without an accuracy claim below family level, as the Gate 0 proposal allows.

## Next steps

1. **Fill the unverified fields** from the papers' full texts (calibrations, deposit, tip counts), and add the vespid article's DOI once it is out.
2. **Download the dated trees** and map tips to BINs (COI) or UNITE species hypotheses (ITS) through the Catalogue of Life (COL XR), recording the mapping rate. The repositories (Dryad, figshare, Zenodo, bioRxiv) were not reachable from the environment used for this pass.
3. **Calibration overlap**: for each tree, compare its calibrated nodes with TimeTree's answers for the same node and list shared fossils.
4. **Split** into a calibration set (#83, #145) and a test set (#132). Proposed rule, to be agreed: the test set takes the tier A trees and the largest tier B tree per phylum; the calibration set takes the rest. The split is then fixed in the Gate 0 file (#141) before any score is computed.
5. **Search again** for the gaps above, above all Hemiptera, Crustacea and genus-level fungi.

## Citing the trees

`references.bib` has one entry per candidate, keyed as in the `bibkey` column, separate `@misc` entries for the Dryad deposits of cand10, cand11 and cand15 (keys ending in `_data`), the preprints of cand11 and cand17, and TimeTree 5. Bibliographic data come from Crossref (1 December 2026), except the Dryad records and the vespid article.

Each entry has `x-check`: `complete` (23 entries) or `incomplete` (7), with what is missing in `x-todo`. Four of the incomplete ones are articles published online and not yet in an issue (cand11, cand12, cand14, cand16), which only lack volume and issue. The others are the vespid article, which is not yet in Crossref, and the two Dryad deposits, whose author lists are cut short ("and others"). The extra fields are ignored by BibTeX and biblatex.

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
