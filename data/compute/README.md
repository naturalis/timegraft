# What a release costs (#150)

Scripts for metric 5 of [Gate 1](../gates/gate-1/GATE.md): one BOLD release, the point tree plus a tree set of 100 replicates, must be predicted to take at most 14 days on one bare-metal node (96 cores, 1,154 GiB memory, 20 TB storage). If it does not fit, the gate's fallbacks apply in order: a lower size limit for ML trees, then 50 replicates.

## Running it

On the node, from the repository root, in the conda environment of `environment.yml`, with a BOLD public data package (parquet):

```bash
bash data/compute/run_node.sh 96 /path/to/BOLD_Public.<date>.parquet
```

It does three things, all in one job:

1. **The Iberian reference data at the defaults Gate 1 freezes** (`tree: auto`, `align: codon`, `trim: 0.5`, ML topologies with K2P lengths, size limit 100), with 100 replicates and every source of uncertainty on, and all 100 replicate trees assembled. Configuration: `config/config.yaml`, `config/iberia.yaml` and `node.yaml`, which sets 96 shards and one IQ-TREE thread per genus. The run is timed as a whole by `monitor.py` (wall time, peak memory) and per job by Snakemake. Outputs go to `results/compute/`.
2. **The genera of BOLD**: `genus_sizes.py` counts the BINs per genus of the package (COI-5P), and `large_genera.py` aligns and builds the genera closest to 500, 1,000, 2,000 and 5,000 BINs, and the largest, side by side, timed apart, with at most 24 hours each. The Iberian genera stop at about 1,000 sequences, so these are the measurements the extrapolation to all of BOLD rests on.
3. **The analysis** (`analyse.py`): time per rule, power-law fits of alignment and tree time against genus size per route, storage per unit, and a prediction for the release against the budget, with the fallbacks.

Without a package only steps 1 and 3 run, and the analysis gives the cost per 10,000 units only. The first run on a machine also downloads the OToL synthesis files once; that shows as its own rule and is not part of the cost of a release.

Commit `data/compute/results/` afterwards; `results/compute/` stays on the node.

## What comes out

In `data/compute/results/`:

| File | Content |
| --- | --- |
| `machine.txt` | host, cores, memory, commit and tool versions |
| `run.json` | wall time and peak memory of the reference run |
| `rules.tsv` | per rule: jobs, CPU seconds summed over jobs, longest job |
| `genera.tsv` | per genus: units, sequences (with outgroup), route, alignment and tree seconds; `source` is `run` or `large` |
| `fits.tsv` | `seconds = a * n ** b` per part (alignment, tree) and route, with the range of *n* it was fitted on |
| `storage.tsv` | bytes per output folder, and per unit |
| `bold_genus_sizes.tsv` | BINs and records per genus of the package |
| `large_genera.tsv` | the largest genera, timed: alignment, tree, route, peak memory, status |
| `estimate.md` | the summary: cost per 10,000 units, the large genera, and the release against the budget for each ML size limit (100, 50, 25, none) with 100 and 50 replicates, with the verdict for metric 5 |

## How the prediction is made

- The genus subtrees are predicted genus by genus: for each genus of BOLD, its route by the size limit (*n* = BINs plus ten outgroup sequences), and its alignment and tree time from the fits. The part of the genus step that is neither (outgroups, rooting, dating, rebuilds) is added per unit, as measured in the run.
- Every other rule (screening, representatives, backbone, graft, placement, the replicate rules) is scaled linearly with the number of units. That is optimistic for the searches whose cost grows faster than the number of units, screening and placement, which is why the report lists them per rule: if they dominate, the linear scaling needs a closer look before the gate relies on it.
- Days on the node are the CPU time over the cores, or the longest single genus where that is longer, since one genus runs on one core.

## What to expect before the run

From the Iberian runs we already have (23,000 units in 1,039 genera; `data/iberia/method-rule/results/rule.tsv.gz`), a rough expectation for the point tree, to be replaced by the run's own figures:

- ML trees: 4.6 hours of IQ-TREE on one thread for the 987 ML genera without bootstrap, about 0.059·*n*^1.62 seconds per genus; with UFBoot roughly three times that, so about 6 CPU hours per 10,000 units.
- K2P and BioNJ for the 34 genera above the limit (102 to 1,037 sequences): seconds in all; extrapolated, about 15 minutes for a genus of 10,000 sequences.
- Alignment and the rest of the genus step (54 minutes of job time in the reference run), placement (14 minutes) and screening (3 minutes): under one CPU hour per 10,000 units.

So the point tree of a release of about a million BINs would be several hundred CPU hours, under a day on 96 cores, if it scaled linearly. What this cannot say, and the node run is for: MAFFT on genera of thousands of BINs, how screening and placement grow with the size of BOLD, and what 100 replicates add.
