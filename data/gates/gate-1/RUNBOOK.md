# Gate 1: how the runs are made (draft)

This file sets out the runs that judge the metrics of [`GATE.md`](GATE.md). It is written before any of them is run. Every run uses one detached worktree at the frozen commit, called `FROZEN` below. That is the head of `epic-130-sequence-handling` once every PR of step 3, #237, #238 and #239 is merged. The runs themselves use `RUN`, which is `FROZEN` plus only the files under `data/gates/gate-1/`, and `REPORT.md` names both. Results go to `REPORT.md`, which says for each metric which run it rests on.

Rutger gave the go on 23 December 2026. The review of #236 then asked for fail-closed checks, so the Iberian runs wait for that and for #237.

## What each metric needs

| # | Run | Where | Time (estimate) |
| --- | --- | --- | --- |
| 1 | Consistency gate, version 3: the two full runs, then `run_experiments.sh`, `run_downstream.sh` and `evaluate.py --version 3` | node, `~/data/gate1/bench` | about 3 h on 2 cores, as the benchmark README gives it. The runs must not overlap anything else (metric 7a) |
| 2a | Tree set A: Iberian run, R = 100, every source on (`runs/treeset_a.yaml`) | node, `results/gate1_treeset_a` | about 1 h (#150 node run: 0.97 h) |
| 2b | Tree set B, the same with the same seed (`runs/treeset_b.yaml`), then a byte comparison of `replicates/` | node | about 1 h, plus minutes |
| 2c (i) | Tree set with every source off (`runs/treeset_off.yaml`): every replicate tree byte-identical to `grafted.tre`, and every diversity interval collapses to the point value | node | about 1 h |
| 2c (ii) | `crown_centre.py` on run A's provenance, 4,000 draws | node | minutes |
| 2c (iii) | Over the backbone's internal nodes, the median of (median replicate age / point age), from run A | node | minutes |
| 2d, 2e | deferred to the UNITE build (amendment of 22 December 2026) | | |
| 3 | done: calibration groups 91.3% pooled, Iberia 95.4% (`data/calibration/README.md`, PR 233) | | |
| 4 | check only: the method rule and ML trees are merged, and their thresholds are in `configuration.md` and the register | here | |
| 5 | done: 0.4 days, no fallback (`REPORT.md`) | | |
| 6 | audit: no test tree of Gate 0 in the inputs, scripts or evidence of #83, #118 and #123 | here | |
| 7 | `tests/test_constants.py` at `FROZEN`, plus the `next` check (none names an open issue of #129 or #130) | here and node | seconds |
| 8 | the full test suite at `FROZEN` | node (the same environment as the runs) | minutes |
| 9 | durations of the remaining phases (report) | here | |

Runs 2a, 2b and 2c (i) do not overlap metric 1's full runs. They can follow one another in a single tmux session.

## On srv-0002

Everything except metric 1 runs through `runs/run_gate1.sh`, which fails closed:
- It runs under `set -euo pipefail` and refuses to start if its work folder or any run's output folder already exists, or if tracked files are modified.
- It writes `provenance.txt`: the commit, the dirty state, input and cache checksums, and tool versions. It also writes `conda_env.txt` and the effective configuration of each run (`config_*.yaml`).
- It keeps the full output of every step and records each step's exit status in `status.tsv`.
- A failed run stops the script. A failed check is a result: it is recorded, and the script exits 1 at the end.

The Iberian runs start from a copy of the node's cache `~/timegraft/resources/api_cache.json`. It holds every TimeTree and ChecklistBank question the frozen code asked in the #226 parity run. The data package's `data/iberia/timetree_cache.json` does not hold them since #217.

```bash
ssh rutger.vos@srv-0002.hosts.naturalis.io
tmux new -s gate1                      # or, if it already exists: tmux attach -t gate1
conda activate timegraft
cd ~/timegraft
git fetch origin
RUN=<the commit to run>                # the frozen epic head plus only data/gates/gate-1/ files; REPORT.md names both
git worktree add --detach ~/data/gate1/run "$RUN"
cd ~/data/gate1/run
mkdir -p resources && ln -s ~/timegraft/resources/otol resources/otol
cp ~/timegraft/resources/api_cache.json ~/data/gate1/start_cache.json
sha256sum ~/data/gate1/start_cache.json

# step 0: the toy tree sets and every check on them (minutes)
bash data/gates/gate-1/runs/run_gate1.sh toy ~/data/gate1/toy_work 8
# then the Iberian runs: metrics 8 and 7, three tree sets of 100 replicates, the checks of 2a to 2c (about 3 h)
bash data/gates/gate-1/runs/run_gate1.sh iberia ~/data/gate1/work 96 ~/data/gate1/start_cache.json
```

The checks the launcher runs are these, with R = 100 and N = 96:
- `compare_treesets.py produced` (2a): every part is present and non-empty, exactly replicates 1 to R, finite intervals.
- `compare_treesets.py same` (2b): byte-identical `replicates/`. This needs #237, which makes the gzip headers deterministic.
- `compare_treesets.py off` (2c (i)).
- `crown_centre_gate.py` (2c (ii)): the verdict of `crown_centre.py` for the frozen distribution.
- `centre_backbone.py` (2c (iii)): every replicate has the point tips and clades, and the median ratio is between 0.95 and 1.05.

Their positive and negative cases: `python -m pytest -q data/gates/gate-1/runs/test_checks.py`.

### Metric 1: the release gate of the consistency layer

This follows `data/iberia/consistency/benchmark/README.md` ("Rerunning it"), with two departures:
- The code under test is `FROZEN`, not `main`.
- The default arm's TimeTree and ChecklistBank answers come from a cache **rebuilt online**. Rutger chose this on 23 December 2026, because the shipped benchmark cache does not cover the queries the frozen code makes since #217, and merging the node's cache into it stops on one conflicting answer.

**Amended on 23 December 2026: the Catalogue of Life answers are reused.** Pass A's first attempt (10:32 UTC) stopped on HTTP 503 from ChecklistBank's name matching ("The NameIndexChronicleStore is currently not available"), and the service was still down more than three hours later. Rutger chose to start pass A from the Catalogue of Life answers of the node's cache, as the sixth argument `COL_SEED`. These are its `col:` entries, every one from ChecklistBank. Everything else, TimeTree included, is still asked afresh.
- **Why this is defensible:** the settings fix one Catalogue of Life release (316691, COL26.10 XR), so a fresh answer should be the same. The conflicting answer that led to the online rebuild came from TimeTree.
- **What it leaves:** answers from ChecklistBank datasets other than the release, such as the related-usage and classification lookups of the crosswalk, are reused rather than asked again.
- **The seed:** `~/data/gate1/start_cache4.json`, the copy of `~/timegraft/resources/api_cache.json` from which today's tree sets started (sha256 `a5a045c2…b556`). The tree sets added no answers to it.
- **If an experiment build needs a ChecklistBank answer that the seed lacks:** it asks for it online, and the pass stops if the service is still down.
- **What is recorded:** `A_done.txt` and `col_seed.txt` give the number of entries taken, by kind, and the checksums of both the source and the seed.
- **What pass A therefore is:** a fresh rebuild conditional on this frozen ChecklistBank cache, not a fully cold online rebuild. TimeTree and NCBI are asked afresh. The pinned release does not by itself make the answers of other datasets immutable, such as the related-usage and classification lookups of the crosswalk, so these are frozen inputs of this run.
- **Before anything runs:** the launcher checks the seed against its full expected SHA-256, given as the seventh argument.
- **The seed's answers are not transient errors.** `ChecklistBank._get` raises on a server error (5xx), and request_json retries 429s, so neither is ever cached. Client errors are cached as empty answers. On srv-0002 the seed held no recorded error. Its empty answers (2,969 related, 134 classification, 52 NCBI lineage) are client errors or empty results.
- **Live ChecklistBank questions:** every question the seed does not answer is asked live and listed in `col_live.tsv`, with whether its answer was empty. `A_done.txt` gives their number. A 503 is not cached: it propagates through the resolvers, which catch nothing, and fails the run, so no name is silently left unresolved.
- **The first attempt is kept:** its evidence stays in `~/data/gate1/metric1/`, and the amended pass A runs in `~/data/gate1/metric1_2/`.

It needs #238 (`BENCH_CACHE`). It runs after the tree sets, with nothing else on the node. The legacy arm (`e20fdf6`) keeps its own cache, as the README says, and its checkout was checked to run: a dry run gives 16 jobs and exit 0, and 121 tests pass.

**Pass A, online, untimed: build the fresh cache.** A worktree of the frozen commit makes the default full run, and every build of `run_experiments.sh` starts from an empty cache, so TimeTree and ChecklistBank are asked everything afresh. The answers of the full run and of every build are merged into `ROOT/fresh_cache.json.gz`, leaving out the perturbed copies in `exp/noise/`. `merge_caches.py` stops on any conflicting answer. This takes hours: online, the backbone step alone took over 2 h in November.

**Pass B, offline, timed: the gate.** Fresh worktrees of the legacy commit (`e20fdf6`, its own cache) and of the frozen commit (the fresh cache) make the two full runs one after the other. Then come the test suite, `run_experiments.sh` with `offline` from the fresh cache, `run_downstream.sh` and `evaluate.py --version 3`. Nothing in pass B may ask TimeTree or ChecklistBank anything, so no answer can differ from pass A, and the time comparison (7a) is valid.
- **The two full runs:** every proxy variable points at `runs/no_network_guard.py`, and `NO_PROXY` is unset. The guard refuses each request and records it. Both commits reach the services only through `urllib` in `timegraft.webapi`.
- **The frozen run** also has `TIMEGRAFT_CACHE_ONLY=1`, so a request fails the run at once with `CacheMiss`. Without it, the frozen code logs some failed lookups as warnings and carries on.
- **Either run is void** if the guard recorded a request (the launcher then stops it at once) or if its starting cache's content changed.
- **The builds and downstream runs:** `run_experiments.sh` runs with `offline` (closed proxies) and, like `run_downstream.sh`, with `TIMEGRAFT_CACHE_ONLY=1`.

Network namespaces (`unshare -rn`) are not permitted on srv-0002. `systemd-run --user` with `PrivateNetwork` or `IPAddressDeny` let a request through without an error, so the guard is the isolation used.

Both passes run through `runs/run_metric1.sh`, which fails closed:
- It refuses to start if ROOT (pass A) or ROOT/B (pass B) exists, if tracked files are modified, if the run commit differs from the frozen one outside `data/gates/gate-1/`, if an OpenTree or OTT file is missing, or if another Snakemake runs on the machine.
- Pass B also refuses unless pass A finished, with the same frozen commit, and the fresh cache still has the checksum pass A recorded. It stops if the records or the OpenTree and OTT files differ from pass A's by checksum.
- It records both commits, the checksum of every cache and input, which caches were merged (`merged_caches.txt`, `.sha256`) and the exit status of every step (`status_A.tsv`, `status_B.tsv`). Any failed step stops the pass.
- `runs/compare_gate.py` then applies the pass rule to the new `metrics.tsv`.

Its stub tests (`python -m pytest -q data/gates/gate-1/runs/test_metric1.py`, 20 tests) cover:
- both passes, and every refusal;
- a failed step in each pass, and a conflicting cache;
- an offline full run that makes a request (stopped within seconds, the request recorded), changes or breaks its cache, or loses its guard (the guard is checked at every poll and before success);
- pass B on another frozen commit or other inputs than pass A's;
- pass A from the `col:` entries of a seed cache, with its live ChecklistBank answers listed, and a seed that is missing, holds none, or has another checksum (refused before anything runs);
- a reference without exactly the 41 metrics, and the four ways the rule can fail.

The full pytest log of pass B stays in `logs_B/tests.txt`.

```bash
ssh rutger.vos@srv-0002.hosts.naturalis.io
tmux new -s metric1                    # or, if it already exists: tmux attach -t metric1
conda activate timegraft
cd ~/data/gate1/run                    # the worktree at the run commit, as above
FROZEN=<the frozen commit>
bash data/gates/gate-1/runs/run_metric1.sh A ~/data/gate1/metric1_2 "$FROZEN" ~/timegraft/resources/otol 8 \
    ~/data/gate1/start_cache4.json a5a045c2b061fc58ec26464706c56fa3a3acd3726ca5dd8d7f0132c43c35b556
bash data/gates/gate-1/runs/run_metric1.sh B ~/data/gate1/metric1_2 "$FROZEN" ~/timegraft/resources/otol 2
```

Pass rule: the 41 *must* metrics that passed in `results_108/gate/metrics.tsv` are reported again and pass. `compare_gate.py` lists them, and it refuses a reference that holds any other set of passed or must metrics. `compare_gate.py` writes this to `ROOT/metric_1.txt` and fails if any of them is missing, not run, reported only, or failed.

The version-3 evaluator was checked for this:
- `evaluate.py` has not changed since `c84d398`, the commit that introduced version 3.
- `results_108` (`d684245`) was produced by that same evaluator. Its 41 must metrics all passed, and the 5 report metrics do not decide.
- The parts of the benchmark that changed since `results_108` are three harness commits of #226 (the workflow scripts run again, the genetic codes in the memo key, one math thread per shard) and `BENCH_CACHE` (#238). None of them changes what is measured.

Detach with Ctrl-b then d. Reattach with `tmux attach -t gate1`.
