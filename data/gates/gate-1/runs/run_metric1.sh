#!/usr/bin/env bash
# Gate 1, metric 1: the release gate of the consistency layer, version 3, on the frozen code (#147), fail closed.
# From the root of a clean worktree at the run commit, in the conda environment timegraft (see RUNBOOK.md):
#
#   bash data/gates/gate-1/runs/run_metric1.sh A ROOT FROZEN OTOL JOBS   # online, untimed: build the fresh cache
#   bash data/gates/gate-1/runs/run_metric1.sh B ROOT FROZEN OTOL JOBS   # offline, timed: the gate itself
#
# Pass A: ROOT must not exist. A worktree of FROZEN in ROOT/A/branch makes the default full run and every build of
#   run_experiments.sh from an empty cache, so that every TimeTree and ChecklistBank answer is asked afresh. The
#   answers of the full run and of every build except the perturbed copies (exp/noise/) are merged, by
#   merge_caches.py, which stops on any conflicting answer, into ROOT/fresh_cache.json.gz. Ends with ROOT/A_done.txt.
# Pass B: needs ROOT/A_done.txt, and ROOT/B must not exist. Worktrees of the legacy commit (e20fdf6, its own cache)
#   and of FROZEN (the fresh cache) in ROOT/B make the two full runs, one after the other and timed (metric 7a); then
#   the test suite, run_experiments.sh with "offline" from the fresh cache, run_downstream.sh and evaluate.py
#   --version 3 into ROOT/B/metric1. compare_gate.py then checks that every must metric that passed in
#   results_108/gate/metrics.tsv is reported and passes again: the pass rule of metric 1.
# Both passes refuse to start if another Snakemake runs on the machine. They record the commits, the checksum of
# every cache and input, and the exit status of every step (ROOT/status_A.tsv, ROOT/status_B.tsv). Any failed step
# stops the pass: nothing is resumed or judged from a partial run. Pass B exits 1 if the gate fails.
#
# For the tests only: TG_REPO (the repository the worktrees are made from; default ~/timegraft) and TG_LEGACY (the
# legacy commit; default e20fdf6).
set -euo pipefail
PASS=${1:?A or B}; ROOT=${2:?ROOT}; FROZEN=${3:?FROZEN}; OTOL=${4:?OTOL}; JOBS=${5:?JOBS}
REPO=${TG_REPO:-$HOME/timegraft}; LEGACY=${TG_LEGACY:-e20fdf6}
RUNS=data/gates/gate-1/runs
BM=data/iberia/consistency/benchmark
case "$PASS" in A|B) ;; *) echo "the first argument is A or B, not '$PASS'"; exit 2 ;; esac
if [ ! -f "$RUNS/run_metric1.sh" ]; then echo "run from the repository root"; exit 2; fi
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then echo "refusing: tracked files modified"; git status --short; exit 2; fi
FROZEN=$(git -C "$REPO" rev-parse --verify "$FROZEN^{commit}")
LEGACY=$(git -C "$REPO" rev-parse --verify "$LEGACY^{commit}")
OUTSIDE=$(git diff --name-only "$FROZEN" HEAD | grep -v '^data/gates/gate-1/' || true)
if [ -n "$OUTSIDE" ]; then echo "refusing: the run commit differs from FROZEN outside data/gates/gate-1/:"; echo "$OUTSIDE"; exit 2; fi
for f in labelled_supertree.tre annotations.json taxonomy.tsv; do
  if [ -z "$(find -L "$OTOL" -name "$f" -print -quit)" ]; then echo "refusing: $f not found under OTOL $OTOL"; exit 2; fi
done
for tool in snakemake mafft vsearch; do if ! command -v "$tool" > /dev/null; then echo "missing: $tool"; exit 2; fi; done
if pgrep -u "$(id -u)" -f '(^|/)snakemake( |$)' > /dev/null; then echo "refusing: another Snakemake runs on this machine"; pgrep -a -f snakemake; exit 2; fi
ROOT=$(mkdir -p "$(dirname "$ROOT")" && cd "$(dirname "$ROOT")" && pwd)/$(basename "$ROOT")
OTOL=$(cd "$OTOL" && pwd)
HERE=$(pwd)
if [ "$PASS" = A ]; then
  if [ -e "$ROOT" ]; then echo "refusing: $ROOT exists (use a fresh folder)"; exit 2; fi
  mkdir -p "$ROOT"
else
  if [ ! -s "$ROOT/A_done.txt" ] || [ ! -s "$ROOT/fresh_cache.json.gz" ]; then echo "refusing: pass A has not finished in $ROOT"; exit 2; fi
  if [ -e "$ROOT/B" ]; then echo "refusing: $ROOT/B exists (pass B is not resumed)"; exit 2; fi
  if [ "$(sha256sum "$ROOT/fresh_cache.json.gz" | cut -d' ' -f1)" != "$(sed -n 's/^fresh_cache sha256: //p' "$ROOT/A_done.txt")" ]; then
    echo "refusing: fresh_cache.json.gz is not the one pass A wrote"; exit 2
  fi
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
STATUS=$ROOT/status_$PASS.tsv; LOG=$ROOT/logs_$PASS; mkdir -p "$LOG"
printf 'step\texit\tstarted\tended\n' > "$STATUS"
step() {  # step NAME CMD...: run CMD with output to LOG/NAME.txt; record its exit status; stop on failure
  local name=$1; shift; local start rc
  start=$(date -Iseconds); echo "$(date '+%H:%M') $name"
  set +e; "$@" > "$LOG/$name.txt" 2>&1; rc=$?; set -e
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$start" "$(date -Iseconds)" >> "$STATUS"
  tail -3 "$LOG/$name.txt"
  if [ "$rc" -ne 0 ]; then echo "STOP: $name failed (exit $rc), see $LOG/$name.txt"; cat "$STATUS"; exit 1; fi
}
sha() { sha256sum "$1" | cut -d' ' -f1; }
setup() {  # setup WORKTREE COMMIT CACHE_KIND: worktree with inputs and its starting cache (empty|legacy|FILE.gz)
  local wt=$1 commit=$2 kind=$3
  git -C "$REPO" worktree add --detach "$wt" "$commit"
  mkdir -p "$wt/resources/iberia"; ln -s "$OTOL" "$wt/resources/otol"
  gunzip -c "$wt/data/iberia/records.tsv.gz" > "$wt/resources/iberia/records.tsv"
  case "$kind" in
    empty)  echo '{}' > "$wt/resources/api_cache.json" ;;
    legacy) cp "$wt/data/iberia/timetree_cache.json" "$wt/resources/api_cache.json" ;;
    *)      gunzip -c "$kind" > "$wt/resources/api_cache.json" ;;
  esac
}
provenance() {  # provenance BENCH: commits, caches, inputs and tools at the start of a pass
  echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "pass: $PASS"; echo "jobs: $JOBS"
  echo "run commit: $(git rev-parse HEAD)"; echo "frozen: $FROZEN"; echo "legacy: $LEGACY"
  for w in "$1"/main "$1"/branch; do
    if [ -d "$w" ]; then
      echo "$(basename "$w"): $(git -C "$w" rev-parse HEAD), tracked files modified: $(git -C "$w" status --porcelain --untracked-files=no | wc -l)"
      for f in resources/api_cache.json resources/iberia/records.tsv; do echo "sha256 $(sha "$w/$f") $(basename "$w")/$f"; done
    fi
  done
  for f in "$OTOL"/*/*; do if [ -f "$f" ]; then echo "sha256 $(sha "$f") $f"; fi; done
  { mafft --version 2>&1 || true; } | head -1; { vsearch --version 2>&1 || true; } | head -1
  snakemake --version || echo "snakemake --version failed"
  (iqtree3 --version 2>/dev/null || iqtree2 --version 2>/dev/null || echo "no IQ-TREE") | head -1
}
fullrun() {  # fullrun BENCH ARM: the full Iberian run of ARM (main or branch), with wall time and peak memory
  (cd "$1/$2" && python "$1/branch/$BM/monitor.py" "$1/$2_run.json" \
      snakemake --cores "$JOBS" --configfile config/config.yaml config/iberia.yaml)
}

if [ "$PASS" = A ]; then
  BENCH=$ROOT/A; mkdir -p "$BENCH"
  echo '{}' > "$ROOT/empty_cache.json"
  step setup_branch setup "$BENCH/branch" "$FROZEN" empty
  provenance "$BENCH" > "$ROOT/provenance_A.txt"
  step full_run_branch fullrun "$BENCH" branch
  step experiments env BENCH_CACHE="$ROOT/empty_cache.json" \
      bash "$BENCH/branch/$BM/run_experiments.sh" "$BENCH" "$BENCH/branch" "$BENCH/branch/resources/otol" "$JOBS"
  # every build's cache except the perturbed copies of the noise runs, which merge_caches.py would refuse
  find "$BENCH/exp" -name cache.json -not -path '*/noise/*' | sort > "$ROOT/merged_caches.txt"
  echo "$BENCH/branch/resources/api_cache.json" >> "$ROOT/merged_caches.txt"
  mapfile -t CACHES < "$ROOT/merged_caches.txt"
  step merge_caches python "$BENCH/branch/$BM/merge_caches.py" "$ROOT/fresh_cache.json.gz" "${CACHES[@]}"
  for c in "${CACHES[@]}"; do echo "$(sha "$c") $c"; done > "$ROOT/merged_caches.sha256"
  { echo "frozen: $FROZEN"; echo "run commit: $(git rev-parse HEAD)"; echo "ended: $(date -Iseconds)"
    echo "caches merged: ${#CACHES[@]}"; echo "fresh_cache sha256: $(sha "$ROOT/fresh_cache.json.gz")"; } > "$ROOT/A_done.txt"
  cat "$ROOT/A_done.txt"; cat "$STATUS"
  exit 0
fi

BENCH=$ROOT/B; mkdir -p "$BENCH"
step setup_main setup "$BENCH/main" "$LEGACY" legacy
step setup_branch setup "$BENCH/branch" "$FROZEN" "$ROOT/fresh_cache.json.gz"
provenance "$BENCH" > "$ROOT/provenance_B.txt"
echo "fresh_cache sha256: $(sha "$ROOT/fresh_cache.json.gz")" >> "$ROOT/provenance_B.txt"
# the two full runs must not overlap with each other or with anything else (metric 7a)
step full_run_main fullrun "$BENCH" main
step full_run_branch fullrun "$BENCH" branch
step tests bash -c "cd '$BENCH/branch' && python -m pytest -q tests | tail -1 > '$BENCH/tests.txt'; exit \${PIPESTATUS[0]}"
step experiments env BENCH_CACHE="$ROOT/fresh_cache.json.gz" \
    bash "$BENCH/branch/$BM/run_experiments.sh" "$BENCH" "$BENCH/branch" "$BENCH/branch/resources/otol" "$JOBS" offline
step downstream bash "$BENCH/branch/$BM/run_downstream.sh" "$BENCH" "$BENCH/branch" "$JOBS"
step evaluate env PYTHONPATH="$BENCH/branch/src" python "$BENCH/branch/$BM/evaluate.py" "$BENCH" "$BENCH/metric1" --version 3
set +e
python "$HERE/$RUNS/compare_gate.py" "$BENCH/branch/$BM/results_108/gate/metrics.tsv" "$BENCH/metric1/metrics.tsv" \
    > "$ROOT/metric_1.txt" 2>&1
rc=$?
set -e
printf '%s\t%s\t%s\t%s\n' compare_gate "$rc" "$(date -Iseconds)" "$(date -Iseconds)" >> "$STATUS"
cat "$ROOT/metric_1.txt"; cat "$STATUS"
exit $rc
