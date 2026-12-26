#!/usr/bin/env bash
# The downstream experiments of gate version 2 (#81): the genus stage, grafting and placement run with
# downstream.py on the clean backbones and on replicates 1 and 2 of the injection, the age perturbation and the
# subsampling, for both settings. Run after run_experiments.sh, on the same BENCH. Writes exp/downstream/ as
# GATE.md lays it out; evaluate.py reads it. Runs one at a time, each with JOBS shard processes. A finished run
# is not repeated unless what it was made from changed (inputs.json, by provenance.py), so rerunning the script
# resumes; exits non-zero if any run failed (exp/downstream/failed.txt).
#
#   run_downstream.sh BENCH REPO [JOBS]
#
# Needs MAFFT and VSEARCH on the PATH. The clean runs go first: they fill the cache of build_genus() results
# (exp/downstream/memo) that the experiments draw on wherever a genus's inputs are unchanged.
set -euo pipefail
BENCH=$1; REPO=$2; JOBS=${3:-2}
H=$(cd "$(dirname "$0")" && pwd)
E=$BENCH/exp; D=$E/downstream; U=$BENCH/branch/results/iberia/units
mkdir -p "$D"; rm -f "$D/failed.txt"
export PYTHONPATH=$H:$REPO/src
if [ -e "$E/judged.json" ]; then export TIMEGRAFT_CACHE_ONLY=1; fi  # a judged run (run_experiments.sh)
ARM=()  # the configuration of the default arm on top of the defaults, as in run_experiments.sh
if [ -n "${ARM_OVERLAY:-}" ]; then ARM=(--overlay "$(realpath "$ARM_OVERLAY")"); fi
# one math-library thread per shard process, as Snakemake gives the rule's job (ml.threads, 1 by default): unset,
# numpy's OpenBLAS starts one thread per core in each shard, about 15 times slower on srv-0002 (#226)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

ds() {  # ds NAME BACKBONE ARM [downstream.py options]: one downstream run
  local name=$1 backbone=$2 arm=$3; shift 3
  local units=$U overlay=(${ARM[@]+"${ARM[@]}"})
  # genera divided again with the injected taxonomy, where the full run divided genera (#151)
  if [ -d "$backbone/../units" ] && [ "${name%%/*}" = inject ]; then units=$(cd "$backbone/../units" && pwd); fi
  if [ "$arm" = legacy ]; then units=$E/legacy_units; overlay=(--overlay "$H/legacy.yaml"); fi
  local inputs=(${overlay[@]+--input "overlay=${overlay[1]}"})
  [ "${1:-}" = --genera ] && inputs+=(--input "genera=$2")
  mkdir -p "$(dirname "$D/$name")"
  echo "$(date '+%H:%M') $name"
  if ! python "$H/provenance.py" make "$D/$name/inputs.json" --repo "$REPO" --units "$units" --backbone "$backbone" \
      ${inputs[@]+"${inputs[@]}"} --output provenance.tsv --output grafted.tre --output timegraft.tre \
      --output units/representatives.tsv --output seconds.txt --fresh \
      -- python "$H/downstream.py" --repo "$REPO" --backbone "$backbone" --units "$units" --out "$D/$name" \
      --memo "$D/memo" --jobs "$JOBS" --threads "$JOBS" ${overlay[@]+"${overlay[@]}"} "$@" > "$D/${name//\//_}.log" 2>&1; then
    echo "FAILED $name (log: $D/${name//\//_}.log)" >> "$D/failed.txt"
  fi
}

for arm in default legacy; do ds clean/$arm "$E/${arm}_clean" $arm; done
for s in 1 2; do
  for arm in default legacy; do
    ds inject/s$s/$arm "$E/inject/s$s/$arm" $arm
    ds sub/s$s/$arm "$E/sub/s$s/$arm" $arm --genera "$E/sub/s$s/units/genera.txt"
    ds noise/s$s/$arm "$E/noise/s$s/$arm" $arm
  done
done
if [ -e "$D/failed.txt" ]; then cat "$D/failed.txt" >&2; exit 1; fi
