# The node check again, after the queries of #210 (#204)

Status: **step 1 done (21 December 2026); no mode passes, so none goes on to step 2.** `report` stays the
default, with `ml.lengths: k2p`, and the conclusion of results_123 (whole clades with bounds) is withdrawn. The
other modes stay available as experimental, non-default settings. The design and the criterion below were fixed
before the run (review 6448567347); the results review (6451737286) concurred.

## Results of step 1

Run on srv-0002 at `a6b8db9`, default settings (10 seeds, 5 noise builds, 10 modes, 4 tolerance arms), fresh WORK,
exit 0 in 63 min with one acquisition round; frozen cache 39,900 entries (sha256 in `manifest.txt`);
`check_arms`: 204 builds, 0 differ; `synth_node` unique in the clean build (784 of 784).

| Mode | 5a | 5b | 5c | 5d | Bounds settled | 5c / 5d lower than `report` in seeds |
| --- | --- | --- | --- | --- | --- | --- |
| report | 1.509 | 0.105 | 1.267 | 1.407 | yes | control |
| reject | 1.464 | 0.083 | 1.344 | 1.512 | yes | 1 / 2 |
| downweight | 1.513 | 0.106 | 1.263 | 1.407 | yes | 3 / 4 |
| bound | 1.460 | 0.080 | 1.268 | 1.403 | no | 3 / 6 |
| bound_corr | 1.460 | 0.080 | 1.268 | 1.403 | no | 3 / 6 |
| attach_bound | 1.474 | 0.091 | 1.268 | 1.438 | no | 4 / ≥7 |
| clade_reject | 1.496 | 0.100 | 1.320 | 1.415 | yes | 2 / 4 |
| clade_reject_corr | 1.496 | 0.100 | 1.320 | 1.415 | yes | 2 / 4 |
| clade_bound | 1.494 | 0.099 | 1.266 | 1.391 | yes | 4 / 7 |
| clade_bound_corr | 1.494 | 0.099 | 1.265 | 1.391 | yes | 4 / ≥7 |

- **Closest candidates:** `clade_bound` and `clade_bound_corr` fail only on the seed count for 5c (4 of 10, one of
  them by less than 0.0005). Pooled 5c is level with `report`; 5d is about 1% lower. On the common subset the 90%
  quantile of the absolute log residual is worse (0.167 against 0.128), the median 0 in every mode.
- **What whole clades do:** flag switches for the same question fall from 30 (run basis) to 0 of 2,406 shared
  answered clades, and for another question from 207 to 46 (49 with the correspondence check). But the clade basis
  leaves 270 of 437 answers unchecked and intervenes less (21-22 upper bounds against 73 under `bound`), so part of
  its stability may come from challenging fewer calibrations. That is mechanistic evidence, not better dates.
- **Bounds:** the run-basis bound modes are the most robust to noise (5a 1.460, 5b 0.080) but do not settle in
  every build. The clade-basis bounds settle, yet a bound in use is broken by up to a factor of 3.367 in a noise
  build (1.529 in the clean and subsample builds): settled is not the same as feasible.
- **Correspondence check:** changes little (3 more answers used as wider). Run-basis `bound_corr` is identical to
  `bound` in every metric, the expected negative control.
- **Tolerance** (0.05, 0.2): sensitivity only (no noise builds; the table compares with `clade_bound`). Against
  `report`, none is lower on 5c in 7 seeds.
- 2a and 2b are not comparable between modes that fit different calibrations.

These are stability metrics, not accuracy. A later study (whole-clade evidence for unnamed answers, more principled
soft constraints, independent age validation) needs a new preregistered protocol, not a search over settings here.

**Close-out** (`close_204.sh`, after the results review): the tables made again from the retained builds with the
verdict on unrounded values and six digits in `seeds.tsv`; an audit of the retained outputs (`audit/`); four
scored builds replayed with the cache copy compared as JSON; and a `report` regression against the merged base. The
scored builds of step 1 checked only the keys of their cache copies, and those copies were removed, so equality of
their values is not claimed for every build: the replays check it on four.

## Why the comparison of results_123 has to be repeated

[results_123](../results_123/README.md) found that only `basis: clade` with `mode: bound` was more robust to
subsampling than `report` (5c 1.220 against 1.255, 5d 1.436 against 1.495). Every build there was offline, from a
cache of answers to the queries as they were before #210. PR #217 (#210) changed how the evidence is obtained:

- **Other questions.** Each id is now resolved on its own first, a side is stood for by up to `per_side` taxa
  TimeTree holds itself (species before the genus), and each node is asked once. Almost every node is asked
  with other ids than in results_123, so the answers, the node check's outcomes and the ages all differ.
- **Enclosing taxa.** Where a genus is not held, a side can be stood for by a taxon TimeTree gives in its place
  or by a higher taxon. Such a taxon holds every genus of its side it encloses and may hold more, so TimeTree
  dates the node or an ancestor of it. The picker judges this on the genera of the run
  (`timetree_correspondence`: `safe` or `indeterminate`), which depends on the sample in the same way as the
  node check of #108: a taxon that holds a genus of another side is refused in one run and used in a run
  without that genus. #123's mechanism can therefore now also act through the queries themselves.
- **#208.** A bare genus id beside species ids is what TimeTree replaces by an ancestor and drops other ids
  for. The probes of the node check still sent genus ids; they now send a taxon TimeTree holds (this PR).

So the ranking of the modes may have changed, in either direction, and none of the figures of results_123 is
carried over.

## What is new in the code (this PR)

After the ChatGPT review of 21 December (review 6447062721, NO GO at 7c8a0e3):

- **Directions only where membership shows nesting.** `wider` (an upper bound) needs the answer to hold the
  whole node and more; `narrower` (a lower bound) needs it to lie within the node. A taxon that lacks genera of
  the node and holds others is `overlap` (named) or `mismatch` (unnamed, or probes that saw only part). These
  have no direction: `reject` rejects them, `bound` downweights them (sigma times `sigma_factor`), `report`
  records them. `timetree_check_evidence` says what an outcome rests on. On whole clades the outcomes are
  approximate, by `tolerance`.
- **Probes** send a taxon TimeTree holds (not the bare genus id), and a probe answer that loses or replaces an
  id the first answer found is `lost`, not counted.
- **Correspondence against the node, not the side.** For each enclosing taxon TimeTree found in the answer:
  `outside_parent` (reaches outside the node's synthesis clade; with `basis: clade` only), `side_leak` (into
  another child of the node only, which keeps the answer at the node), `unknown` (with `basis: run`, an
  `indeterminate` taxon), `within`, `dropped` (not found in the answer). With `correspondence: check` only
  `outside_parent` makes an answer wider, and only where the node check is `unchecked`; a `match` is not
  overridden but marked `contradicts_match`.
- **Bounds** report whether they settled, how many are in use, calibrating or merged into an ancestor
  (`:used_merged`), and how far the final ages break them (`metadata.json`, `ages.node_check`).

## Design

Fixed before the run, so that the result cannot steer it:

- **Units:** filtered, representative and screened units of the Iberian records, all three made by the code
  under test in the run's own folder. This is a new benchmark on the current pipeline, not a rerun of #77's units
  (whose filtered records the current code would regenerate under the #210 filters, mixing vintages). The
  three files are checked against each other and their checksums kept.
- **Subsamples:** half the genera, seeds 1 to 10.
- **Evidence first, then scoring.** Per sample one build online (`report`, re-queries off: the #53 re-query is a
  diagnostic and the only question that depends on the fit) acquires the evidence; the per-sample caches are
  merged (stopping where two disagree) and frozen read-only. Each sample is replayed from the frozen cache alone
  (`TIMEGRAFT_CACHE_ONLY`: any request raises, past every handler of failed requests) and must reproduce its
  acquisition build; where it does not (a passing error during acquisition), the sample is acquired again, at
  most 3 rounds. Every scored arm, control included, is then built from a copy of the frozen cache alone, and
  must leave it unchanged. `check_arms.py` checks that the arms of a sample have the same topology and, node by
  node, the same questions, picks, found ids, named taxon and age.
- **Noise:** five builds per mode with every TimeTree age of the frozen cache perturbed (sigma 0.3).
- **Modes (10):** `report` (control), `reject`, `downweight`, `bound`, `bound_corr`, `attach_bound`,
  `clade_reject`, `clade_reject_corr`, `clade_bound`, `clade_bound_corr` (`_corr`: `correspondence: check`);
  tolerance 0.05 and 0.2 for `clade_bound` and `clade_bound_corr`, on the subsamples only.
- **Metrics** (`compare_204.py`): the use of each answer and coverage; 2a, 2b (not comparable between modes that
  fit different calibrations); the bounds (settled in every build, largest factor broken); 5a to 5d; root and
  median node age; the absolute log ratio of their age in the subsampled builds to the clean build's TimeTree answer on a common subset (nodes
  matching on both checks with own taxa in every mode); shared clades matched by their synthesis node whose
  flag differs, split into the same question classified differently and another question; 5c and 5d per seed
  with the difference from the control (`seeds.tsv`).

These measure stability under subsampling and noise, not accuracy: no external truth for backbone ages is
used, and a smoother tree can look more stable. A better score is no evidence of more accurate ages.

**What would justify going on to step 2** (`verdict` in `modes.tsv`; no default changes from it): a candidate
with 5c and 5d at or below those of `report` in this run, lower in at least 7 of 10 seeds for each, 5a and 5b no
more than 0.01 above `report`, and its bounds settled in every build. A change of default would further need 6f
(step 2), the release gate, and the tree-set and uncertainty checks. If no mode meets this, `report` stays and results_123's
conclusion is withdrawn. If `clade_bound` meets it but `clade_bound_corr` does not improve on it, the
correspondence check stays `report`.

## Compute

Preflight first (`PREFLIGHT=1`: the clean build and seed 1, `report`, `clade_bound`, `clade_bound_corr`, one
noise build each), on srv-0002, posted for review. Then step 1: 11 acquisition builds online, 11 replays, and
10 x 11 + 4 x 11 + 10 x 5 = 204 scored builds offline (an offline Iberian backbone took 35 s on two cores in
results_123), plus making the units. Expected a few hours with `JOBS=4`, mostly the online acquisition; about
4 GB of scratch.

Step 2, only after step 1 is reviewed: 6f and 5f for `report` and at most two candidates.

## Files

| File | Contents |
| --- | --- |
| `run204.sh` | The run: units, acquisition, freezing and replay, scoring, the arm check and the tables. Refuses uncommitted code, a non-empty WORK that is no run of it, or one made with another revision or settings (`settings.txt`, with checksums of every input); resumes otherwise, making again only builds without a valid `DONE` |
| `check_arms.py` | The arms of a sample share topology and evidence |
| `compare_204.py` | `modes.tsv` (with the verdict), `seeds.tsv`, `switches.tsv`, and the same under `tolerance/` |
| `audit_204.py` | Integrity of a finished run's retained outputs (builds and checksums, caches and noise caches made again, units and subsamples made again, the same raw evidence in every arm of every sample, unique `synth_node`) and descriptive tables: outcomes by basis, named or unnamed answer and treatment, conflicts against missing information; correspondence; bounds per build |
| `close_204.sh` | The close-out: `audit_204.py`, the tables again, four replays, the regression against the base |
| `modes.tsv`, `seeds.tsv`, `switches.tsv`, `tolerance/`, `manifest.txt` | Step 1 results; `audit/`, `replay.txt`, `regression.txt`, `close.txt` once `close_204.sh` has run |
| `toy_backbone.py`, `toy_check.sh` | The toy check: the guards, a passing error in acquisition caught by the cache-only replay and acquired again, a scored build interrupted after `backbone.tre` and resumed without touching finished builds, the arm check, the tables, the close-out (with a changed value the audit must catch) and the preflight. Not covered: making the units with Snakemake (the preflight is the first run of that step) |
