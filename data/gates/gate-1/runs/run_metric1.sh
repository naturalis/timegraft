#!/usr/bin/env bash
# Gate 1, metric 1: the release gate of the consistency layer, version 3, on the frozen code (#147), fail closed.
# From the root of a clean worktree at the run commit, in the conda environment timegraft (see RUNBOOK.md):
#
#   bash data/gates/gate-1/runs/run_metric1.sh A ROOT FROZEN OTOL JOBS [COL_SEED SHA256]  # online, untimed
#   bash data/gates/gate-1/runs/run_metric1.sh B ROOT FROZEN OTOL JOBS   # offline, timed: the gate itself
#
# Pass A: ROOT must not exist. A worktree of FROZEN in ROOT/A/branch makes the default full run and every build of
#   run_experiments.sh from an empty cache, so that every TimeTree and ChecklistBank answer is asked afresh. The
#   answers of the full run and of every build except the perturbed copies (exp/noise/) are merged, by
#   merge_caches.py, which stops on any conflicting answer, into ROOT/fresh_cache.json.gz. Ends with ROOT/A_done.txt.
#   With COL_SEED (a cache file), pass A starts instead from the Catalogue of Life answers of COL_SEED alone (its
#   "col:" entries, all from ChecklistBank, for the fixed release of config.yaml), and asks TimeTree and everything
#   else afresh: Rutger's choice of 23 December 2026, while ChecklistBank's name matching was down (HTTP 503).
#   SHA256 is the full checksum COL_SEED must have; it is checked before anything runs. Pass A is then a fresh
#   rebuild conditional on that frozen ChecklistBank cache, not a fully cold one. Any ChecklistBank question the
#   seed does not answer is asked live and listed in ROOT/col_live.tsv with its answer's kind; a server error
#   (5xx) is never cached and fails the run, so no name is left unresolved in silence.
# Pass B: needs ROOT/A_done.txt, and ROOT/B must not exist. Worktrees of the legacy commit (e20fdf6, its own cache)
#   and of FROZEN (the fresh cache) in ROOT/B make the two full runs, one after the other and timed (metric 7a); then
#   the test suite, run_experiments.sh with "offline" from the fresh cache, run_downstream.sh and evaluate.py
#   --version 3 into ROOT/B/metric1. compare_gate.py then checks that the 41 must metrics that passed in
#   results_108/gate/metrics.tsv are reported and pass again: the pass rule of metric 1.
#   Both full runs of pass B are offline: every proxy variable points at no_network_guard.py, which refuses and
#   records each request, and the frozen run also has TIMEGRAFT_CACHE_ONLY, which turns any request into a
#   failure of the run. A request attempted (the guard's log not empty), or a starting cache whose content changed
#   during the run, fails the step: the cache must have answered everything. Pass B is bound to pass A: the same
#   frozen commit, and the same records and OpenTree and OTT files, by checksum.
# Both passes refuse to start if another Snakemake runs on the machine. They record the commits, the checksum of
# every cache and input, and the exit status of every step (ROOT/status_A.tsv, ROOT/status_B.tsv). Any failed step
# stops the pass: nothing is resumed or judged from a partial run. Pass B exits 1 if the gate fails.
#
# For the tests only: TG_REPO (the repository the worktrees are made from; default ~/timegraft), TG_LEGACY (the
# legacy commit; default e20fdf6) and TG_POLL (seconds between checks of the guard's log; default 5).
set -euo pipefail
PASS=${1:?A or B}; ROOT=${2:?ROOT}; FROZEN=${3:?FROZEN}; OTOL=${4:?OTOL}; JOBS=${5:?JOBS}; COL_SEED=${6:-}
COL_SEED_SHA=${7:-}
if [ -n "$COL_SEED" ]; then
  if [ "$PASS" != A ]; then echo "COL_SEED is for pass A only"; exit 2; fi
  if [ ! -s "$COL_SEED" ]; then echo "refusing: COL_SEED $COL_SEED is missing or empty"; exit 2; fi
  if ! [[ "$COL_SEED_SHA" =~ ^[0-9a-f]{64}$ ]]; then echo "refusing: COL_SEED needs its full expected SHA-256"; exit 2; fi
  if [ "$(sha256sum "$COL_SEED" | cut -d' ' -f1)" != "$COL_SEED_SHA" ]; then
    echo "refusing: COL_SEED $COL_SEED does not have SHA-256 $COL_SEED_SHA"; exit 2
  fi
  COL_SEED=$(cd "$(dirname "$COL_SEED")" && pwd)/$(basename "$COL_SEED")
fi
REPO=${TG_REPO:-$HOME/timegraft}; LEGACY=${TG_LEGACY:-e20fdf6}; POLL=${TG_POLL:-5}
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
  if [ "$FROZEN" != "$(sed -n 's/^frozen: //p' "$ROOT/A_done.txt")" ]; then
    echo "refusing: pass A ran frozen $(sed -n 's/^frozen: //p' "$ROOT/A_done.txt"), not $FROZEN"; exit 2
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
content() {  # content CACHE: checksum of a cache's content, whatever its layout on disk
  python -c "import json, hashlib, sys; print(hashlib.sha256(json.dumps(json.load(open(sys.argv[1])), sort_keys=True).encode()).hexdigest())" "$1"
}
inputs() {  # inputs WORKTREE: the checksums that bind pass B to pass A
  echo "input sha256: $(sha "$1/resources/iberia/records.tsv") records.tsv"
  for f in "$OTOL"/*/*; do if [ -f "$f" ]; then echo "input sha256: $(sha "$f") ${f#"$OTOL"/}"; fi; done
}
setup() {  # setup WORKTREE COMMIT CACHE_KIND: worktree with inputs and its starting cache (empty|legacy|FILE.gz)
  local wt=$1 commit=$2 kind=$3
  git -C "$REPO" worktree add --detach "$wt" "$commit"
  mkdir -p "$wt/resources/iberia"; ln -s "$OTOL" "$wt/resources/otol"
  gunzip -c "$wt/data/iberia/records.tsv.gz" > "$wt/resources/iberia/records.tsv"
  case "$kind" in
    empty)  cp "$ROOT/empty_cache.json" "$wt/resources/api_cache.json" ;;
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
fullrun() {  # fullrun BENCH ARM: the full Iberian run of ARM (main or branch), online, with wall time and peak memory
  (cd "$1/$2" && python "$1/branch/$BM/monitor.py" "$1/$2_run.json" \
      snakemake --cores "$JOBS" --configfile config/config.yaml config/iberia.yaml)
}
offline_fullrun() {  # offline_fullrun BENCH ARM: the same, offline; fails on any request or a changed cache
  local bench=$1 arm=$2 g=$ROOT/guard_$2 gpid rpid rc=0 before after only=""
  rm -f "$g.port"; : > "$g.log"
  python "$HERE/$RUNS/no_network_guard.py" "$g.port" "$g.log" & gpid=$!
  for _ in $(seq 100); do if [ -s "$g.port" ]; then break; fi; sleep 0.1; done
  if [ ! -s "$g.port" ]; then echo "the guard did not start"; kill "$gpid"; return 2; fi
  local proxy=http://127.0.0.1:$(cat "$g.port")
  # step() runs this with errexit off: every failure below is checked explicitly
  if ! before=$(content "$bench/$arm/resources/api_cache.json") || [ ${#before} -ne 64 ]; then
    echo "could not read the starting cache"; kill "$gpid"; return 2
  fi
  if [ "$arm" = branch ]; then only=1; fi
  echo "offline: proxies $proxy, TIMEGRAFT_CACHE_ONLY=${only:-unset}, cache content $before"
  setsid env -u NO_PROXY -u no_proxy HTTPS_PROXY="$proxy" HTTP_PROXY="$proxy" https_proxy="$proxy" \
      http_proxy="$proxy" ALL_PROXY="$proxy" all_proxy="$proxy" TIMEGRAFT_CACHE_ONLY="$only" \
      bash -c 'cd "$1" && exec python "$2" "$3" snakemake --cores "$4" --configfile config/config.yaml config/iberia.yaml' \
      _ "$bench/$arm" "$bench/branch/$BM/monitor.py" "$bench/${arm}_run.json" "$JOBS" & rpid=$!
  local dead=""
  while kill -0 "$rpid" 2> /dev/null; do  # a request, or a guard that died, voids the run: stop it at once
    if [ -s "$g.log" ]; then kill -TERM -- "-$rpid" 2> /dev/null || true; break; fi
    if ! kill -0 "$gpid" 2> /dev/null; then dead=1; kill -TERM -- "-$rpid" 2> /dev/null || true; break; fi
    sleep "$POLL"
  done
  wait "$rpid" || rc=$?
  if ! kill -0 "$gpid" 2> /dev/null; then dead=1; fi
  kill "$gpid" 2> /dev/null || true
  if [ -s "$g.log" ]; then echo "VOID: the run attempted $(wc -l < "$g.log") request(s), e.g.:"; head -5 "$g.log"; return 3; fi
  if [ -n "$dead" ]; then echo "VOID: the guard stopped during the run, so requests may have gone unrecorded"; return 5; fi
  if [ "$rc" -ne 0 ]; then return "$rc"; fi
  if ! after=$(content "$bench/$arm/resources/api_cache.json") || [ ${#after} -ne 64 ]; then
    echo "VOID: could not read the cache after the run"; return 4
  fi
  if [ "$after" != "$before" ]; then echo "VOID: the cache changed during the run ($before to $after)"; return 4; fi
  echo "no request attempted; cache content unchanged"
}

if [ "$PASS" = A ]; then
  BENCH=$ROOT/A; mkdir -p "$BENCH"
  if [ -n "$COL_SEED" ]; then  # the start cache: the Catalogue of Life answers of COL_SEED, nothing else
    if ! python - "$COL_SEED" "$ROOT/empty_cache.json" > "$ROOT/col_seed.txt" <<'EOF2'
import gzip, json, sys
src, out = sys.argv[1], sys.argv[2]
cache = json.load(gzip.open(src, "rt") if src.endswith(".gz") else open(src))
seed = {k: v for k, v in cache.items() if k.startswith("col:")}
if not seed:
    sys.exit("COL_SEED holds no col: entries")
json.dump(seed, open(out, "w"), sort_keys=True)
kinds = {}
for k in seed:
    kind = k.split(":")[2] if k.split(":")[1].isdigit() else k.split(":")[1]
    kinds[kind] = kinds.get(kind, 0) + 1
print(f"col seed: {len(seed)} of {len(cache)} entries taken ({', '.join(f'{n} {k}' for k, n in sorted(kinds.items()))})")
EOF2
    then cat "$ROOT/col_seed.txt"; echo "STOP: could not make the seed cache from $COL_SEED"; exit 1; fi
    echo "col seed source: $COL_SEED sha256 $(sha "$COL_SEED")" >> "$ROOT/col_seed.txt"
    echo "col seed sha256: $(sha "$ROOT/empty_cache.json")" >> "$ROOT/col_seed.txt"
    cat "$ROOT/col_seed.txt"
  else
    echo '{}' > "$ROOT/empty_cache.json"
  fi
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
  # every ChecklistBank answer not in the start cache was asked live: list them and what came back
  python - "$ROOT/empty_cache.json" "$ROOT/fresh_cache.json.gz" > "$ROOT/col_live.tsv" <<'EOF2'
import gzip, json, sys
start, fresh = json.load(open(sys.argv[1])), json.load(gzip.open(sys.argv[2], "rt"))
print("key\tanswer")
for k in sorted(k for k in fresh if k.startswith("col:") and k not in start):
    v = fresh[k]
    print(f"{k}\t{'empty (a client error or no result)' if v in (None, {}, []) else 'answered'}")
EOF2
  { echo "frozen: $FROZEN"; echo "run commit: $(git rev-parse HEAD)"; echo "ended: $(date -Iseconds)"
    echo "caches merged: ${#CACHES[@]}"; echo "fresh_cache sha256: $(sha "$ROOT/fresh_cache.json.gz")"
    if [ -n "$COL_SEED" ]; then sed 's/^/start: /' "$ROOT/col_seed.txt"; else echo "start: an empty cache"; fi
    echo "live ChecklistBank answers: $(($(wc -l < "$ROOT/col_live.tsv") - 1)), of which empty: $(grep -c $'\tempty' "$ROOT/col_live.tsv" || true) (col_live.tsv)"
    inputs "$BENCH/branch"; } > "$ROOT/A_done.txt"
  cat "$ROOT/A_done.txt"; cat "$STATUS"
  exit 0
fi

BENCH=$ROOT/B; mkdir -p "$BENCH"
step setup_main setup "$BENCH/main" "$LEGACY" legacy
step setup_branch setup "$BENCH/branch" "$FROZEN" "$ROOT/fresh_cache.json.gz"
if [ "$(inputs "$BENCH/branch")" != "$(grep '^input sha256: ' "$ROOT/A_done.txt")" ]; then
  echo "STOP: the records or the OpenTree and OTT files differ from pass A's:"
  diff <(inputs "$BENCH/branch") <(grep '^input sha256: ' "$ROOT/A_done.txt") || true; exit 1
fi
provenance "$BENCH" > "$ROOT/provenance_B.txt"
echo "fresh_cache sha256: $(sha "$ROOT/fresh_cache.json.gz")" >> "$ROOT/provenance_B.txt"
# the two full runs must not overlap with each other or with anything else (metric 7a)
step full_run_main offline_fullrun "$BENCH" main
step full_run_branch offline_fullrun "$BENCH" branch
step tests bash -c "cd '$BENCH/branch' && python -m pytest -q tests"
tail -1 "$LOG/tests.txt" > "$BENCH/tests.txt"   # the full log stays in LOG/tests.txt
# backbone.py --offline closes the proxies; TIMEGRAFT_CACHE_ONLY also stops the frozen code from carrying on
# past a failed lookup (it logs some as warnings), so that a missing answer fails the build
step experiments env BENCH_CACHE="$ROOT/fresh_cache.json.gz" TIMEGRAFT_CACHE_ONLY=1 \
    bash "$BENCH/branch/$BM/run_experiments.sh" "$BENCH" "$BENCH/branch" "$BENCH/branch/resources/otol" "$JOBS" offline
step downstream env TIMEGRAFT_CACHE_ONLY=1 bash "$BENCH/branch/$BM/run_downstream.sh" "$BENCH" "$BENCH/branch" "$JOBS"
step evaluate env PYTHONPATH="$BENCH/branch/src" python "$BENCH/branch/$BM/evaluate.py" "$BENCH" "$BENCH/metric1" --version 3
set +e
python "$HERE/$RUNS/compare_gate.py" "$BENCH/branch/$BM/results_108/gate/metrics.tsv" "$BENCH/metric1/metrics.tsv" \
    > "$ROOT/metric_1.txt" 2>&1
rc=$?
set -e
printf '%s\t%s\t%s\t%s\n' compare_gate "$rc" "$(date -Iseconds)" "$(date -Iseconds)" >> "$STATUS"
cat "$ROOT/metric_1.txt"; cat "$STATUS"
exit $rc
