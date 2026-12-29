# Acceptance and quality checks of build 1

Checks of the first full BOLD COI build (#152, #153, #265) on srv-0002. They only read the build.

- **Build:** `~/data/bold1/repo7/results/bold_coi_1`, manifest sha256 `1d5486173a20e39a69981bc19994049da88f4e80b110a15b43900f088fbe5b39`.
- **Iberian baseline:** Gate 1 tree set a, `~/data/gate1/run4/results/gate1_treeset_a`, records sha256 `3f959b6825346dd360ead0e4679dee4b0b24580cfe1414481d6fe3d67f1b6674`.

## What these checks do not show

- **They are no test of accuracy.** They say that the trees are what their parts say, and what the build itself flagged. No independent phylogeny has been compared: that is Gate 2 (#161), which is still to come.
- **About 61% of the tips were placed after the grafting:** 771,394 of the 1,265,106 in the tree, 767,388 by similarity and 4,006 on the stem of their genus. The other 493,712 are in genus subtrees. The checks make sure that each placed BIN is in the tree once, not that it is in the right place.

## Runs

| Folder | Code | What |
| --- | --- | --- |
| `2026-12-28/` | the merged tools (`main` at `ade58a6`, with #273, #274 and #277), from this branch at `d60a0b7`; causes at `7b015d4` | **The evidence for the handover.** Acceptance, quality with the Iberian baseline, and the causes of the flags |
| `2026-12-27/` | `fc8807d`, before #274 and #277 were merged | The first run, kept as it was: acceptance, quality without a baseline, the Iberian baseline and `run_files.json` |
| `genera_check/` | `1fa1320`, run on 28 December | Step 1 of the [preview criteria](../../../../docs/science/preview-criteria.md#outcome-of-step-1-conditional-go): the counts for the first list of genera, and the checksums of what was read |
| `crown_centre/` | `d78dbca`, run on 27 December | The replicate crowns and stems against the point tree |

On 28 December `quality_iberia/` came out the same as on 27 December and is not repeated. All runs ended with exit code 0. Acceptance took 15 minutes and 4.6 GB, quality 6 minutes and 1.2 GB. The commands, in the environment `timegraft`, from the root of the worktree:

```bash
export PYTHONPATH=src
B=~/data/bold1/repo7/results/bold_coi_1
RECORDS=~/data/bold1/repo7/resources/bold/records.tsv
G=~/data/gate1/run4
O=~/data/accept265/2026-12-28
nice python -m timegraft.quality $G/resources/iberia/records.tsv $G/results/gate1_treeset_a --replicates 100 --out $O/quality_iberia
nice python -m timegraft.quality $RECORDS $B --manifest $B/manifest.json --genera-report $B/genera.tsv \
    --baseline $O/quality_iberia/quality_classes.tsv --out $O/quality
nice python -m timegraft.acceptance $B --manifest $B/manifest.json --replicates 1,50,100 --out $O/checks.tsv
nice python data/builds/bold-coi-1/flag_causes.py $B $O/quality $O/causes_bold
nice python data/builds/bold-coi-1/flag_causes.py $G/results/gate1_treeset_a $O/quality_iberia $O/causes_iberia
# 27 December
python data/validation/scripts/run_files.py $B $B/manifest.json > ~/data/accept265/run_files.json
python data/builds/bold-coi-1/crown_centre.py $B crown_centre/bold.tsv
python data/builds/bold-coi-1/crown_centre.py $G/results/gate1_treeset_a crown_centre/iberia.tsv
```

The lists of single units, nodes and genera (`quality_units.tsv.gz`, `flagged.tsv`) stay on the node, since the second names nodes that TimeTree was asked about.

## Result

All 29 acceptance checks and all 15 quality checks passed. Both know the build by its own manifest (`run_identity`, and "the manifest is that of the run").

**Crowns in the replicates.** The median genus crown in the replicates is 0.636 of the one in the point tree (`crown_centre/bold.tsv`). It goes with unresolved backbone nodes ([#199](https://github.com/naturalis/timegraft/issues/199)):

| Stem of the genus starts at | Median stem, replicates over point tree | Median crown, replicates over point tree |
| --- | --- | --- |
| an unresolved node | 0.29 | 0.51 |
| a resolved node | 1.05 | 1.01 |

The Iberian run shows the same contrast (0.36 and 0.56, against 1.02 and 0.98). This is an association. An explanation that fits is that the replicates resolve these nodes at random, which puts new nodes on the stems, and that most crowns are computed from the stem. It was not tested by itself, for instance with a tree set in which only that source is off.

The replicates are not thereby closer to the truth than the point tree. They are recommended for PD and ages because they carry the uncertainty of the unresolved nodes, which the point tree hides. A random resolution is not the true one, and neither set of ages has been validated.

## Trial of the guide

On 28 and 29 December 2026 every command of the [guide](../../../../docs/technical/preview-guide.md) ran on this build, with [`guide_trial.py`](../guide_trial.py) at `ffa9fb3` (`main` at `5fa5cd8` plus that script). The samples were made up: 1,114 ASVs from random BINs of the build, in 16 libraries of 15 samples. No data of the case study were used, and the outcomes mean nothing, so they are not given here.

Every step ended as it should, and all 16 checks of that day passed ([`checks.tsv`](guide_trial/checks.tsv)). Some of them would also have passed on incomplete results. Stricter ones were run on the same saved results on 29 December, with the script at `376a552`, and all 14 passed ([`checks_again.tsv`](guide_trial/checks_again.tsv)):

- Each of the three runs has one row for each of the 1,114 sequences, and the rows are the same in all three.
- `timegraft.robustness` has one contrast for each of the four measures on each of the 100 replicates. They are those of the two runs with and without the affected genera, computed again from their values (largest relative difference 0.0006), and the runs have the samples that the tests have.
- The subtree has the 300 BINs asked for, and no others, in the main tree and in all 100 replicates. The 5 genera and 20 species asked for were found.
- The call that should not overwrite the subtree was refused, and no file of it is newer than the step before that call. That is by time: checksums were not taken before it.

The 1,001 files of the build kept their names, sizes and times, which is no checksum of their content.

| Step | Time | Largest process |
| --- | --- | --- |
| `sample_pd` on 5 replicates, with `--trees --modes` | 8 min | 10.4 GB |
| The same on 100 replicates, with the two checks of the case | 2 h 1 min | 10.4 GB |
| The R example, on the samples and the four modes | 54 s | 0.3 GB |
| `subtree` for 300 BINs, 100 replicates ([#163](https://github.com/naturalis/timegraft/issues/163)) | 8 min 32 s | 3.4 GB |
| The genera, the genus check and the tests of the criteria | 2 min 10 s | |
| `sample_pd` twice more, with and without the affected genera | 4 h | 10.4 GB |

`sample_pd` ran with `--threads 4` and used about one core. The times are in [`times.tsv`](guide_trial/times.tsv). These three tables were copied from the output on the node, where all results and logs are, in `~/data/accept265/guide_trial`. What this does not show is how the path behaves with real samples.

## Flagged classes (G2.4)

17 of the 22 classes with at least 1,000 units are flagged against the Iberian tree set (`2026-12-28/quality/quality_classes.tsv`, column `flagged`). Two questions are apart: why the rule flags a class, and what the flags in it are.

**Why the rule flags.** Often because there is little to compare with. 8 of the 9 classes flagged for `genera_flagged` have 1 to 3 genera, and 7 are compared with an Iberian rate of zero. `crowns_demoted` rests on 1 to 6 crowns in each class. This explains the verdicts, not the flags.

**What the flags are**, as the build recorded them (`2026-12-28/causes_bold/causes.tsv`). The counts agree with the quality report for every flag in every class, zeros included. In the Iberian run two of the 1,587 units set aside are of a genus of one class and have records of another, and are counted under different classes.

| Flag | Classes | Recorded cause |
| --- | --- | --- |
| `genera_flagged` | Aves (3), Bivalvia (2), Branchiopoda (1), Clitellata (1), Copepoda (1), Eurotatoria (2), Malacostraca (3), Polychaeta (2), Teleostei (9) | The place of the genus in the Open Tree disagrees with the reference classification, at class or phylum level. For 21 of the 24 that was the only check that failed; in 2 Malacostraca and 1 of the Teleostei a second failed too. The build moved all 24 to another place |
| `crowns_demoted` | Amphibia (5), Branchiopoda (1), Chilopoda (1), Chromadorea (3), Gymnolaemata (1), Ophiuroidea (3), Polychaeta (1), Reptilia (6) | TimeTree's crown age is older than the barcodes allow, also with a slow rate and saturation. It was used as an upper bound only |
| `timetree_flagged` | Amphibia (132), Aves (497), Mammalia (182), Reptilia (165) | The node check labels TimeTree's answer as that of another node than the one asked about. Most often as a wider one, with groups outside the node: 109, 362, 155 and 118 |
| `timetree_flagged` | Branchiopoda (2), Chromadorea (13), Gymnolaemata (12), Hydrozoa (6), Ophiuroidea (1), Polychaeta (7) | The same, mostly wider; in Gymnolaemata 8 of 12 in an unknown direction |
| `units_set_aside` | Hydrozoa (101), Ophiuroidea (102) | The barcode is closest to another genus (56 and 67), is an outlier in rate (25 and 27), or stands alone (20 and 8) |

**What was not looked into.** Why TimeTree's group is wider in a given case, and whether a barcode close to another genus is a wrong name, contamination or a genus that is no clade. No flagged genus, crown or node was checked by hand against the literature. So these are the causes in the terms of the build, and **G2.4 stays open**: whether they are enough for "a cause recorded" is for the principal investigator to decide, under #153.

## How many TimeTree answers are flagged as dating another node

G2.4 counts flags per unit of a class, so it does not show this. Counted per answer (`answers.tsv` in both `causes_` folders), for backbone nodes. An answer here is one that the build recorded, at most one per node: 11,372 of the 20,851 nodes have one, and 437 of the 784 in Iberia. The other nodes were not asked about or gave no usable answer, which the table of nodes does not tell apart. Repeated questions are not counted either. So these are shares of recorded answers, not of all queries.

| | BOLD | Iberia |
| --- | --- | --- |
| Recorded answers of TimeTree | 11,372 | 437 |
| No sign of another node (`match` 1,831 and 222, `probed_outside` 4,614 and 90) | 6,445 (56.7%) | 312 (71.4%) |
| Not decided (`unchecked`) | 135 (1.2%) | 5 (1.1%) |
| Labelled wider | 3,469 (30.5%) | 97 (22.2%) |
| Labelled narrower | 202 (1.8%) | 12 (2.7%) |
| Labelled overlapping | 273 (2.4%) | 2 (0.5%) |
| Labelled another node, direction unknown (`mismatch`) | 848 (7.5%) | 9 (2.1%) |
| **Flagged** (labelled another node, or an outlier of the fit) | **4,797 (42.2%)** | **120 (27.5%)** |
| Answers that give their node its age | 9,012 | 335 |
| **Flagged among these** | **2,559 (28.4%)** | **48 (14.3%)** |

Flagged answers are more common in BOLD than in Iberia, and in Insecta, which G2.4 does not flag, more common still: 48.5% of the answers and 34.6% of those that give an age.

A flag on one of these answers means that the node check found signs that TimeTree dated another group than the one asked about, or that the answer is an outlier of the fit (37 answers, 32 of them both). The outcomes are labels of a heuristic check, which compares lists of genera and tries a few, and not established relations between nodes. A flag does not mean that the age is wrong. Whether a crown fits the barcodes is another check, below. The absence of a flag is no proof either: `probed_outside` means that the genera tried gave no sign of another group, not that the group is the same. How far off the age is for the node was not measured. The frozen settings report this and use the age all the same (`node_check.mode: report`), which does not follow the [calibration principle](../../../../docs/science/calibration-principle.md).

Of the 6,025 crown ages that TimeTree gave for genera, 237 (3.9%) were too old for the barcodes and 104 (1.7%) too young; in Iberia 22 and 6 of 323. Whether a crown answer is of the right group is not checked.

An earlier version of this page gave 36 flags per 100 TimeTree ages, against 20 in Iberia. That divided the flags of all answers by the ages in use, which are not the same answers. The table above replaces it.
