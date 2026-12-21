# What a release costs (#150)

Scripts for metric 5 of [Gate 1](../gates/gate-1/GATE.md): one BOLD release, the point tree plus a tree set of 100 replicates, must be predicted to take at most 14 days on one bare-metal node (96 cores, 1,154 GiB memory, 20 TB storage). If it does not fit, the gate's fallbacks apply in order: a lower size limit for ML trees, then 50 replicates.

## Running it

On the node, from the repository root, in the conda environment of `environment.yml`, with a BOLD public data package (parquet):

```bash
bash data/compute/run_node.sh 96 /path/to/BOLD_Public.<date>.parquet
```

It does three things, all in one job:

1. **The Iberian reference data at the defaults Gate 1 freezes** (`tree: auto`, `align: codon`, `trim: 0.5`, ML topologies with K2P lengths, size limit 100), with 100 replicates and every source of uncertainty on, all 100 replicate trees assembled, and the diversity of the samples of Gate 1 (metric 6a's three PD designs, 100 samples each, from `samples.py`) on every replicate, which replays the placements and draws `placement_stems`. Configuration: `config/config.yaml`, `config/iberia.yaml` and `node.yaml`, which sets 96 shards and one IQ-TREE thread per genus. The run is timed as a whole by `monitor.py` (wall time, peak memory) and per job by Snakemake. Outputs go to `results/compute/`.
2. **The genera of BOLD**: `genus_sizes.py` counts the BINs per genus of the package (COI-5P), and `large_genera.py` aligns and builds the genera closest to 500, 1,000, 2,000 and 5,000 BINs, and the largest, side by side, timed apart, with at most 24 hours each; a build past that is stopped with everything it started (MAFFT, IQ-TREE) and recorded as stopped. Both read BOLD's `None`, `NA` and `null` as missing, as timegraft does. The Iberian genera stop at about 1,000 sequences, so these are the measurements the extrapolation to all of BOLD rests on.
3. **The analysis** (`analyse.py`): time per rule, power-law fits of alignment and tree time against genus size per route, storage per unit, and a prediction for the release against the budget, with the fallbacks.

Without a package only steps 1 and 3 run, and the analysis gives the cost per 10,000 units only. The first run on a machine also downloads the OToL synthesis files once; that shows as its own rule and is not part of the cost of a release.

Commit `data/compute/results/` afterwards; `results/compute/` stays on the node.

## The scaling slice

The node run scales every rule but the genus step linearly from the Iberian reference data (23,143 units) to a release (about 600,000). For the two rules that take most of the predicted time, each run as one job, that is unlikely to hold: `place_units` searches the unplaced units against every reference sequence in the tree and attaches them to a tree that grows too, and `treeset_diversity` loops over the replicates in one job, assembling the whole tree and replaying every placement for each. The slice measures them at a size close to a release (#150, comment of 17 December 2026):

```bash
bash data/compute/run_slice.sh 96 /path/to/BOLD_Public.<date>.parquet [200000]
```

It runs on the node, after `run_node.sh`, from the same checkout (it needs `results/compute` and the job records in `.snakemake/metadata`), and:

1. draws whole genera of BOLD at random until their BINs reach the target (`slice_genera.py`, seeded; default 200,000), cuts their records from the package as the Iberian ones were (at most ten per BIN, `timegraft.bcdm`), and draws the samples of Gate 1's PD designs from them (`samples.py`);
2. runs the point tree, placement and a tree set of 20 replicates with its diversity at the node run's settings (`slice.yaml` on top of `node.yaml`), timed as a whole (`monitor.py`) and per job, with the peak memory per kind of job (`script_memory.py`, which names a Snakemake script job after its script);
3. takes the exponent of `place_units`, `screen_units` and `treeset_diversity` (per replicate) through the node run and the slice (`slice_scaling.py`), and predicts the release again with them, as the workflow stands (`as-is/`) and with `treeset_diversity` sharded by replicate (`sharded/`), as many replicates at a time as the cores and 90% of the node's memory allow (`analyse.py --scaling --sharded`).

Twenty replicates keep the slice to hours rather than days if the diversity step grows fast; the tree set's rules are compared per replicate. The backbone of the slice queries TimeTree and ChecklistBank for the genera the reference run did not have, a few at a time and cached in `resources/api_cache.json`, where the release build will find them; the backbone rules are therefore left out of the scaling. Memory per job is measured on the slice only and scaled to a release linearly with the number of units, which is an assumption (one size gives no exponent).

In `data/compute/results/slice/`: `genera.txt`, `machine.txt`, `run.json`, `memory.tsv` (peak MB per kind of job), `rules.tsv` (the slice's jobs), `scaling.tsv` (per rule: times at both sizes, the exponent, the predicted time and memory per job at the size of the release), and `as-is/` and `sharded/` with an `estimate.md` each. The verdict for metric 5 is recorded from `as-is/estimate.md`, the workflow as it stands: the release fits without sharding (0.4 days on 18 December 2026, with `place_units` re-timed after #211; `data/gates/gate-1/REPORT.md`). `sharded/` shows what sharding `treeset_diversity` by replicate would save (0.4 days to 0.2), which leaves it optional in #152.

## What comes out

In `data/compute/results/`:

| File | Content |
| --- | --- |
| `machine.txt` | host, cores, memory, commit and tool versions |
| `run.json` | wall time and peak memory of the reference run |
| `rules.tsv` | per rule: jobs, their wall times summed (`job_seconds`), longest job |
| `genera.tsv` | per genus: units, sequences (with outgroup), route, alignment and tree seconds; `source` is `run` or `large` |
| `fits.tsv` | `seconds = a * n ** b` per part (alignment, tree) and route, with the range of *n* it was fitted on |
| `storage.tsv` | bytes per output folder, and per unit |
| `bold_genus_sizes.tsv` | BINs and records per genus of the package |
| `large_genera.tsv` | the largest genera, timed: alignment, tree, route, peak memory, status |
| `estimate.md` | the summary: job hours per 10,000 units, the large genera, the release against the budget for each ML size limit (100, 50, 25, none) with 100 and then 50 replicates, its longest steps, and the verdict for metric 5 |

## How the prediction is made

- The genus subtrees are predicted genus by genus: for each genus of BOLD, its route by the size limit (*n* = BINs plus ten outgroup sequences), and its alignment and tree time from the fits. The part of the genus step that is neither (outgroups, rooting, dating, rebuilds) is added per unit, as measured in the run. If a fit the prediction needs is missing (no genus of that route measured), that row is marked as not predicted and the verdict is "not judged"; nothing is taken as free.
- Every other rule is scaled linearly with the number of units, and the replicate rules also with the number of replicates. Linear scaling is optimistic for the searches whose cost grows faster than the number of units, screening and placement, which is why the report names the longest steps: if they dominate, the scaling needs a closer look before the gate relies on it.
- Days on the node add up the steps of the workflow. A rule run as one job (screening, placement, the backbone, the graft, the replicate backbones, the tree set's diversity) is a step of its own: its scaled wall time, with nothing beside it. A rule run as many jobs (the genus shards, the replicate genus shards, the replicate trees) spreads over the cores, one core per job as `node.yaml` sets: its summed job time over the cores, or its longest job (for the genus step, its largest genus), whichever is longer. The steps are added as if none overlapped, which overstates the time where the workflow lets them run side by side.
- The fallbacks are tried in the gate's order: every lower ML size limit with 100 replicates first, then 50 replicates. The first that fits is the one to record.

## What to expect before the run

From the Iberian runs we already have (23,000 units in 1,039 genera; `data/iberia/method-rule/results/rule.tsv.gz`), a rough expectation for the point tree, to be replaced by the run's own figures:

- ML trees: 4.6 hours of IQ-TREE on one thread for the 987 ML genera without bootstrap, about 0.059·*n*^1.62 seconds per genus; with UFBoot roughly three times that, so about 6 CPU hours per 10,000 units.
- K2P and BioNJ for the 34 genera above the limit (102 to 1,037 sequences): seconds in all; extrapolated, about 15 minutes for a genus of 10,000 sequences.
- Alignment and the rest of the genus step (54 minutes of job time in the reference run), placement (14 minutes) and screening (3 minutes): under one CPU hour per 10,000 units.

So the point tree of a release of about a million BINs would be several hundred CPU hours, under a day on 96 cores, if it scaled linearly. What this cannot say, and the node run is for: MAFFT on genera of thousands of BINs, how screening and placement grow with the size of BOLD, and what 100 replicates add.
