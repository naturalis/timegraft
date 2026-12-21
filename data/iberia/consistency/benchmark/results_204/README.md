# The node check again, after the queries of #210 (#204)

Status: **plan, not yet run.** Nothing in this folder is a result until `run204.sh` has been run on the node and
reviewed. The defaults stay `ml.lengths: k2p` and `ages.node_check.mode: report`.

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

`ages.node_check.correspondence` (default `report`) records `timetree_correspondence_check` for every answer:
`own` (no enclosing taxon), `within`, `wider` or `unchecked`, with per enclosing taxon the share of its genera
outside its side. With `basis: run` an `indeterminate` taxon counts as `wider`. With `basis: clade` each
enclosing taxon is compared with the whole synthesis clade of its side, with the same `tolerance`, so the
outcome does not depend on the sample. With `correspondence: check` a `wider` answer is used as the mode uses a
wider one (with `bound`, an upper bound), unless the node check already found it to date another node.

## Design

Fixed before the run, so that the result cannot steer it:

- **Units:** the reference units of #77, as in results_123, so that only the queries and the code differ. (The
  units of #210's Iberian rerun would also change the records; that is a separate question.)
- **Subsamples:** half the genera, seeds 1 to 10 (5 in results_123, which could not resolve the differences
  among the `basis: run` modes).
- **Noise:** five builds per mode with every TimeTree age perturbed (sigma 0.3), offline from the merged cache,
  re-queries off, as in the gate.
- **Modes (10):** `report`, `reject`, `downweight`, `bound`, `bound_corr`, `attach_bound`, `clade_reject`,
  `clade_reject_corr`, `clade_bound`, `clade_bound_corr` (`_corr`: `correspondence: check`). `attach` is left
  out (5 of 45 answers attached in results_123; `attach_bound` covers it). Tolerance 0.05 and 0.2 for
  `clade_bound` and `clade_bound_corr`, on the subsamples only.
- **Online, once:** per sample all modes run in turn on one cache, which starts from the Iberian and benchmark
  caches of results_123 (answers to questions already asked are reused, new questions are asked). The sample
  caches are merged (`merge_caches.py` stops if two disagree) and kept as `cache204.json.gz`, so that every
  table can be rebuilt offline.
- **Metrics:** those of results_123 (`compare_modes.py`: 2a, 2b, 5a to 5d, the use of each answer, the shared
  clades the mode's check flags in one build only), plus 5c and 5d per seed (`seeds.tsv`), the correspondence
  outcomes on the clean build, and the shared clades whose correspondence changes with the sample. A `_corr`
  mode counts a `wider` correspondence as flagged.

**What would justify a change of default** (to be proposed then, not made by this run): a candidate with 5c and
5d at or below those of `report` in this run, lower in at least 7 of 10 seeds for each, 5a and 5b no more than
0.01 above `report`, and then 6f passing (step 2). If no mode meets this, `report` stays and results_123's
conclusion is withdrawn. If `clade_bound` meets it but `clade_bound_corr` does not improve on it, the
correspondence check stays `report`.

## Compute

Step 1, this script: 10 modes x (1 clean + 10 subsamples + 5 noise) + 4 x 11 tolerance builds = 204 builds. An
offline Iberian backbone took 35 s on two cores in results_123. The online part asks TimeTree the new questions
of 11 samples; most `taxon:` resolutions are shared between samples, the node questions are not. Expected a few
hours on srv-0002 with `JOBS=4` (TimeTree is the limit, not the cores), about 4 GB of scratch.

Step 2, only after step 1 is reviewed: 6f and 5f (`../results_123/pd_modes.py`, the genus stage on the clean
build and two subsamples) for `report` and at most two candidates, about half an hour per run on two cores.

## Files

| File | Contents |
| --- | --- |
| `run204.sh` | Step 1: all builds and the tables. Refuses to run on uncommitted code or into a used WORK folder; writes `manifest.txt` with the revision |
| `compare_204.py` | `modes.tsv`, `seeds.tsv`, `switches.tsv` (and the same under `tolerance/`) from the builds |
| `toy_backbone.py`, `toy_check.sh` | The toy check: `run204.sh` end to end with the real `date_topology` on a toy tree and a fake TimeTree, the guards, a failing build and a resumed run. Passed on 21 December 2026 (106 builds) |
