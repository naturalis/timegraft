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

It needs #238 (`BENCH_CACHE`). It runs after the tree sets, with nothing else on the node. The legacy arm (`e20fdf6`) keeps its own cache, as the README says, and its checkout was checked to run: a dry run gives 16 jobs and exit 0, and 121 tests pass.

**Pass A, online, untimed: build the fresh cache.** The default full run and every build of `run_experiments.sh` start from an empty cache and ask TimeTree and ChecklistBank afresh. Their answers are merged into `~/data/gate1/fresh_cache.json.gz`. This takes hours: online, the backbone step alone took over 2 h in November.

**Pass B, offline, timed: the gate.** A fresh `BENCH`. Both full runs and every build start from the fresh cache, with `offline`, so no answer can differ from pass A and the time comparison (7a) is valid.

```bash
FROZEN=<the frozen commit>
echo '{}' > ~/data/gate1/empty_cache.json
# pass A
A=~/data/gate1/bench_online; mkdir -p $A
cd ~/timegraft
git worktree add --detach $A/branch "$FROZEN"
( cd $A/branch && mkdir -p resources/iberia && ln -s ~/timegraft/resources/otol resources/otol \
  && gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv && echo '{}' > resources/api_cache.json \
  && snakemake --cores 2 --configfile config/config.yaml config/iberia.yaml )
cd $A/branch/data/iberia/consistency/benchmark
BENCH_CACHE=~/data/gate1/empty_cache.json ./run_experiments.sh $A $A/branch $A/branch/resources/otol 2
python merge_caches.py ~/data/gate1/fresh_cache.json.gz $A/branch/resources/api_cache.json \
    $(ls -d $A/exp/*/cache.json $A/exp/*/*/cache.json $A/exp/*/*/*/cache.json 2>/dev/null | grep -v /noise/)
sha256sum ~/data/gate1/fresh_cache.json.gz

# pass B
BENCH=~/data/gate1/bench; mkdir -p $BENCH
cd ~/timegraft
git worktree add --detach $BENCH/main e20fdf6
git worktree add --detach $BENCH/branch "$FROZEN"
for w in main branch; do (
  cd $BENCH/$w
  mkdir -p resources/iberia && ln -s ~/timegraft/resources/otol resources/otol
  gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv
  if [ $w = main ]; then cp data/iberia/timetree_cache.json resources/api_cache.json
  else gunzip -c ~/data/gate1/fresh_cache.json.gz > resources/api_cache.json; fi
  python $BENCH/branch/data/iberia/consistency/benchmark/monitor.py $BENCH/${w}_run.json \
      snakemake --cores 2 --configfile config/config.yaml config/iberia.yaml
); done
cd $BENCH/branch/data/iberia/consistency/benchmark
BENCH_CACHE=~/data/gate1/fresh_cache.json.gz ./run_experiments.sh $BENCH $BENCH/branch $BENCH/branch/resources/otol 2 offline
./run_downstream.sh $BENCH $BENCH/branch 2
PYTHONPATH=$BENCH/branch/src python evaluate.py $BENCH ~/data/gate1/metric1 --version 3
```

Pass rule: every *must* metric that passed in `results_108/gate/decision.txt` passes again. Before the go for metric 1:
- **The version-3 evaluator is checked.** Every *must* metric that passed in `results_108` must be computed and reported, with none silently left out.
- **These commands are wrapped in a fail-closed script, like `run_gate1.sh`, and tested on the toy data.** That script records the frozen commit, both caches' checksums and every exit status.

Detach with Ctrl-b then d. Reattach with `tmux attach -t gate1`.
