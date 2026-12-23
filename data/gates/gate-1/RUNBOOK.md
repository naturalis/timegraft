# Gate 1: how the runs are made (draft)

This file sets out the runs that judge the metrics of [`GATE.md`](GATE.md). It is written before any of them is run. Every run uses one detached worktree at the frozen commit, called `FROZEN` below. That is the head of `epic-130-sequence-handling` once every PR of step 3 is merged, and the commands write it out in full. Results go to `REPORT.md`, which says for each metric which run it rests on.

**Status: draft.** The scripts for 2b, 2c (i) and 2c (iii) (`runs/compare_treesets.py` and `runs/centre_backbone.py`) are still to be written. Each is to be tested end to end on the toy data before the node runs it. Nothing here is run until Rutger gives the go.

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

All of it runs in one tmux session, `gate1`, from a worktree at the frozen commit.

```bash
ssh rutger.vos@srv-0002.hosts.naturalis.io
tmux new -s gate1                      # or, if it already exists: tmux attach -t gate1
conda activate timegraft
cd ~/timegraft
git fetch origin
FROZEN=$(git rev-parse origin/epic-130-sequence-handling)   # write the SHA down: REPORT.md names it
git worktree add --detach ~/data/gate1/repo "$FROZEN"
cd ~/data/gate1/repo
ln -s ~/timegraft/resources/otol resources/otol
mkdir -p resources/iberia resources/compute
gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv
python data/compute/samples.py resources/iberia/records.tsv resources/compute/samples.tsv
cp data/iberia/timetree_cache.json resources/api_cache.json
```

### Metrics 7 and 8

```bash
cd ~/data/gate1/repo
python -m pytest -q tests | tail -1 | tee ~/data/gate1/tests.txt
PYTHONPATH=src python -m timegraft.constants --check && echo "constants: ok" | tee -a ~/data/gate1/tests.txt
```

### Metrics 2a, 2b and 2c (i): three tree sets, one after another

```bash
cd ~/data/gate1/repo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for v in a b off; do
  TREES=$(for r in $(seq 1 100); do printf 'results/gate1_treeset_%s/replicates/trees/%03d.tre ' "$v" "$r"; done)
  python data/iberia/consistency/benchmark/monitor.py ~/data/gate1/treeset_$v.json \
      snakemake --cores 96 --configfile config/config.yaml config/iberia.yaml data/gates/gate-1/runs/treeset_$v.yaml \
      -- all $TREES 2>&1 | tee ~/data/gate1/treeset_$v.log
done
```

Then the checks. These are the scripts still to be written and toy-tested:

```bash
PYTHONPATH=src python data/gates/gate-1/runs/compare_treesets.py results/gate1_treeset_a results/gate1_treeset_b \
    | tee ~/data/gate1/metric_2b.txt                                     # 2b: replicates/ byte-identical
PYTHONPATH=src python data/gates/gate-1/runs/compare_treesets.py --off results/gate1_treeset_off \
    | tee ~/data/gate1/metric_2c_i.txt                                   # 2c (i)
python data/iberia/consistency/tree-sets/crown_centre.py results/gate1_treeset_a/provenance.tsv 4000 \
    | tee ~/data/gate1/metric_2c_ii.txt                                  # 2c (ii)
PYTHONPATH=src python data/gates/gate-1/runs/centre_backbone.py results/gate1_treeset_a \
    | tee ~/data/gate1/metric_2c_iii.txt                                 # 2c (iii)
```

### Metric 1: the release gate of the consistency layer

This follows `data/iberia/consistency/benchmark/README.md` ("Rerunning it"), with `BENCH=~/data/gate1/bench`. The code under test is `FROZEN`, not `main`. It runs after the tree sets, with nothing else on the node.

```bash
BENCH=~/data/gate1/bench; mkdir -p $BENCH
cd ~/timegraft
git worktree add --detach $BENCH/main e20fdf6
git worktree add --detach $BENCH/branch "$FROZEN"
for w in main branch; do (
  cd $BENCH/$w
  mkdir -p resources/iberia
  ln -s ~/timegraft/resources/otol resources/otol
  gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv
  if [ $w = main ]; then
    cp data/iberia/timetree_cache.json resources/api_cache.json
  else
    python data/iberia/consistency/benchmark/merge_caches.py resources/api_cache.json \
        data/iberia/timetree_cache.json data/iberia/consistency/benchmark/timetree_cache.json.gz
  fi
  python $BENCH/branch/data/iberia/consistency/benchmark/monitor.py $BENCH/${w}_run.json \
      snakemake --cores 2 --configfile config/config.yaml config/iberia.yaml
); done
cd $BENCH/branch/data/iberia/consistency/benchmark
./run_experiments.sh $BENCH $BENCH/branch $BENCH/branch/resources/otol 2 offline
./run_downstream.sh $BENCH $BENCH/branch 2
PYTHONPATH=$BENCH/branch/src python evaluate.py $BENCH ~/data/gate1/metric1 --version 3
```

Pass rule: every *must* metric that passed in `results_108/gate/decision.txt` passes again.

Open points, to settle before the go:
- Is the run `offline`? It runs offline only if the cache holds every answer the frozen code asks. Since #217 the queries have changed, so a first online pass may be needed. Its new answers are then merged into the benchmark cache, as the README describes.
- The legacy worktree `e20fdf6` needs its old environment to be able to run. Check that first.

Detach with Ctrl-b then d. Reattach with `tmux attach -t gate1`.
