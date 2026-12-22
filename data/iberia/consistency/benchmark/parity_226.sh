#!/usr/bin/env bash
# Clean-arm parity of the Gate 1 harness with the production workflow (#226), before Gate 1 metric 1 is judged.
# From the root of a checkout of the code to be gated, in the conda environment of environment.yml:
#
#   bash data/iberia/consistency/benchmark/parity_226.sh WORK [CORES]
#
# 1. the workflow on the Iberian data, as far as place_units, into WORK/workflow (config/config.yaml and
#    config/iberia.yaml, as the gate runs it; the backbone stage uses the caches in resources/);
# 2. the harness (downstream.py, current default settings, the same base overlay) on that run's units and
#    backbone, with a new memo, into WORK/harness;
# 3. parity.py on the two: WORK/parity.tsv, and the exit status.
# WORK must not exist: the harness skips nothing then, and no memo or output of an earlier run is reused (review
# of PR 227). CONFIGS, BASE and BACKBONE (environment) are for the sandbox test on the toy data only.
set -euo pipefail
WORK="$1"; CORES="${2:-96}"
CONFIGS="${CONFIGS:-config/config.yaml config/iberia.yaml}"
BASE="${BASE:-config/iberia.yaml}"
H=data/iberia/consistency/benchmark
[ -e "$WORK" ] && { echo "$WORK exists: give a new folder"; exit 1; }
for tool in mafft vsearch snakemake; do command -v "$tool" > /dev/null || { echo "missing: $tool"; exit 1; }; done
command -v iqtree3 > /dev/null || command -v iqtree2 > /dev/null || command -v iqtree > /dev/null \
    || { echo "missing: IQ-TREE"; exit 1; }
if [ "$CONFIGS" = "config/config.yaml config/iberia.yaml" ] && [ ! -s resources/iberia/records.tsv ]; then
    echo "missing: resources/iberia/records.tsv (in a worktree, link the main checkout's resources/ first)"; exit 1
fi
mkdir -p "$WORK"
{ echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "commit: $(git rev-parse HEAD)";
  echo "dirty: $(git status --porcelain --untracked-files=no | wc -l)"; echo "configs: $CONFIGS"; echo "base: $BASE"; } \
    > "$WORK/run.txt"
echo "$(date '+%H:%M') workflow to place_units (log: $WORK/workflow.log)"
# shellcheck disable=SC2086
snakemake --cores "$CORES" --configfile $CONFIGS --config "outdir=$WORK/workflow" -- place_units \
    < /dev/null > "$WORK/workflow.log" 2>&1 || { echo "the workflow failed; see $WORK/workflow.log"; exit 1; }
BACKBONE="${BACKBONE:-$WORK/workflow/backbone}"
# as Snakemake does for each job, the math libraries get the threads of the rule (build_shard: ml.threads, 1 by
# default); unset, numpy's OpenBLAS starts one thread per core in each shard process, and 8 shards on 96 cores ran
# about 15 times slower than the workflow on the node (#226)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
echo "$(date '+%H:%M') harness, default arm (log: $WORK/harness.log)"
PYTHONPATH=$H python "$H/downstream.py" --repo . --backbone "$BACKBONE" --units "$WORK/workflow/units" \
    --out "$WORK/harness" --base "$BASE" --memo "$WORK/memo" --jobs "$CORES" --threads "$CORES" \
    < /dev/null > "$WORK/harness.log" 2>&1 || { echo "the harness failed; see $WORK/harness.log"; exit 1; }
echo "$(date '+%H:%M') comparison"
# the run's n_shards, as the workflow reads it: the last of the configuration files that sets it
# shellcheck disable=SC2086
SHARDS=$(python -c 'import sys, yaml; n = None
for f in sys.argv[1:]: n = (yaml.safe_load(open(f)) or {}).get("n_shards", n)
print(n)' $CONFIGS)
python "$H/parity.py" "$WORK/workflow" "$WORK/harness" "$WORK/parity.tsv" --shards "$SHARDS"
