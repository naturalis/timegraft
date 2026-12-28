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
# 3. map the ASVs onto a finished tree set, which is only read, and measure diversity with intervals
python -m timegraft.sample_pd results/RUN --manifest manifest.json --asvs CASE/asvs.fasta \
    --asv-table CASE/asv_table.tsv --modes --out DIVERSITY
# 4. can the tree make a difference? (criterion 2 of the plan)
python -m timegraft.case_study share CASE DIVERSITY
# 5. do the positions differ in what their samples consist of, and not only in what lives there?
python -m timegraft.case_study positions CASE DIVERSITY
```

Whether a pattern survives without the genera that the backbone may have wrong is the next step: see [Do patterns survive without the affected genera?](../../docs/technical/running.md#do-patterns-survive-without-the-affected-genera), which needs `--trees` in step 3 as well.

A tree that is built for the case can take the ASVs itself: `asvs` and `asv_table` in the configuration of the workflow. `share` then takes its output folder.

**Raw reads.** `convert` refuses fractions, empty cells (unless `--blank-is-zero`) and, for Darwin Core, any `organismQuantityType` but reads. Whole numbers can still be rarefied or rescaled counts, which cannot always be seen: whoever made the table confirms that they are raw.

**Replicates.** `check --design` counts what was sampled, not rows. Libraries of one site, position, date and replicate count once, and a replicate that is sampled again on another date counts once for its position. Biological replicates therefore need their own number in `replicate`, and PCR replicates share one.

**Criterion 2.** The plan counts ASVs that share a genus with another unit or ASV in the sample, or that "match no genus and are placed". `share` takes every ASV below the matching identity (97%) as one that matches no genus, also where its nearest unit leaves little doubt about the genus. ASVs matched to units of several genera, or to units without a genus, are listed and count for neither. Rutger Vos decided on this reading on 26 December 2026, before any case-study data were seen: the tree adds something wherever a sequence gets its place from the tree and not from a name.

**What the samples consist of.** An ASV can match a BIN that was itself only placed by similarity, because no genus is known for it. `where.tsv` of `sample_pd` counts these apart, and `positions` compares the positions by it. It refuses results that were not made from this `asvs.fasta` and `asv_table.tsv`. Its shares are of libraries and only describe them: `sampled` counts technical replicates once, and `with_reads` shows where libraries came out empty, which can also differ between positions. A PD that differs between positions whose samples also differ in these shares needs a second look, since placed sequences are dated less surely.

A QIIME 2 table is exported first with `qiime tools export` and `biom convert --to-tsv`. Darwin Core data have to be one table, the occurrences joined with their DNA-derived data: `eventID` is the sample, `DNA_sequence` the ASV and `organismQuantity` the reads. An error of `check` has to be solved before the data are used; a warning needs a look from someone who knows them.

## Dry run

```bash
bash data/cbma/dry_run.sh /tmp/cbma_dry_run
```

goes through all five steps on made-up samples and a build of the toy tree, with intervals over three replicates. It shows that the path works and says nothing about the case.
