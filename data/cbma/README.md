# CBMA case study: data

Coastal and aquatic meiofauna along a stream, COI (UMinho; Jorge Moutinho, Filipe Costa). The plan is in [`docs/science/case-studies.md`](../../docs/science/case-studies.md), the data intake is [#185](https://github.com/naturalis/timegraft/issues/185) and the analysis [#169](https://github.com/naturalis/timegraft/issues/169). **No data of the case are here yet**, and none are added before their terms are agreed.

## What is needed

| File | Content |
| --- | --- |
| `asvs.fasta` | One sequence per ASV, on the strand of the COI gene, primers removed |
| `asv_table.tsv` | `sample`, `asv_id`, `reads`: whole counts, not rarefied; controls and contaminants removed |
| `samples.tsv` | `sample`, `site`, `position`, `replicate`, `date` (2027-01-31), `marker`, `primers`, `batch`. `position` is the distance from the farm along the stream in one unit throughout: 0 at the farm, negative upstream |
| a list of genera | One genus per line, curated. The first list, `data/iberia/allgenus_nocf_13nov26.txt`, still holds a few entries that are no genus (such as *Cheirocratus* sp.), which `check --genera` lists |

## From the data to the first results

```bash
export PYTHONPATH=src
# 1. from another program's table to asvs.fasta and asv_table.tsv; --format dada2 or dwc for those
python -m timegraft.case_study convert feature_table.tsv --fasta rep_seqs.fasta --drop taxonomy --out CASE
# 2. add samples.tsv to CASE, then check the files and the design
python -m timegraft.case_study check CASE --design cbma --genera genera.txt
# 3. run the workflow with asvs: CASE/asvs.fasta and asv_table: CASE/asv_table.tsv in a configuration file
# 4. can the tree make a difference? (criterion 2 of the plan)
python -m timegraft.case_study share CASE results/RUN --out CASE
```

A QIIME 2 table is exported first with `qiime tools export` and `biom convert --to-tsv`. Darwin Core data have to be one table, the occurrences joined with their DNA-derived data: `eventID` is the sample, `DNA_sequence` the ASV and `organismQuantity` the reads. An error of `check` has to be solved before the data are used; a warning needs a look from someone who knows them.

## Dry run

```bash
bash data/cbma/dry_run.sh /tmp/cbma_dry_run
```

goes through all four steps on made-up samples and the toy tree, with intervals over three replicates. It shows that the path works and says nothing about the case.

To map samples onto a finished tree set without writing in its folder, use `timegraft.sample_pd` with `--asvs` and `--asv-table` ([#65](https://github.com/naturalis/timegraft/issues/65)).
