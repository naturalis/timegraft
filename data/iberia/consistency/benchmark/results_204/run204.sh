#!/usr/bin/env bash
# The comparison of #204: the modes of ages.node_check on the Iberian backbone, with the TimeTree queries of
# #210 (PR #217). See README.md for the design and the criterion. Evidence is acquired first and frozen; every
# scored arm is then built from the frozen cache alone (TIMEGRAFT_CACHE_ONLY), so that the arms differ only in how
# they treat the same evidence (#204 review).
#
#     bash run204.sh WORK OTOL [JOBS]
#
# WORK: a scratch folder (about 4 GB) that is new or empty, or a WORK of an earlier run of this script with the
# same revision and settings, which is resumed. OTOL: the Open Tree files (opentree16.1/labelled_supertree.tre,
# opentree16.1/annotations.json, ott3.7.3/taxonomy.tsv). The code under test is the checkout this script is in,
# without uncommitted changes. Settings by environment: SEEDS (default 1 to 10), PREFLIGHT=1 (the clean build and
# seed 1, modes report clade_bound clade_bound_corr, one noise build), JOBS for parallel builds, OUT for the tables
# (default: this folder; with PREFLIGHT, WORK/tables).
#
#   1. units: filtered, representative and screened units of the Iberian records, all three made by this code
#      in WORK/units_run (not in the checkout's results/); identifiers checked against each other. Subsamples
#      with half the genera, one per seed.
#   2. acquire: per sample, one build online (mode report, re-queries off), on its own cache, which starts from
#      START_CACHES (default: the Iberian and benchmark caches of results_123). The caches are merged into
#      WORK/frozen/cache.json (merge_caches.py stops where two disagree) and made read-only. Each sample is then
#      replayed from the frozen cache alone; a sample whose replay needs anything the cache lacks (a request
#      that failed, a passing error) is acquired again, up to ACQUIRE_ROUNDS (3) rounds, else the run stops.
#   3. score: every mode on every sample, and five noise builds per mode, from copies of the frozen cache alone.
#      A build is done when all its outputs are there and parse (DONE, written last); an unfinished build is
#      removed and made again on resume. check_arms.py then checks that the arms of a sample share topology and
#      evidence node by node.
#   4. compare_204.py: the tables, and the verdict on the criterion of README.md.
#
# BACKBONE (default ../backbone.py) and UNITS_FROM (a folder with the three unit files, instead of step 1's
# Snakemake run) are for the toy check (toy_check.sh).
set -euo pipefail
die() { echo "run204: $*" >&2; exit 1; }
[ $# -ge 2 ] || die "usage: bash run204.sh WORK OTOL [JOBS]"
W=$(mkdir -p "$1" && cd "$1" && pwd); OTOL=$(cd "$2" 2>/dev/null && pwd) || die "missing $2"; JOBS=${3:-4}
R=$(cd "$(dirname "$0")" && pwd); H=$(cd "$R/.." && pwd)
REPO=${REPO:-$(git -C "$R" rev-parse --show-toplevel)}
BACKBONE=${BACKBONE:-$H/backbone.py}
ACQUIRE_ROUNDS=${ACQUIRE_ROUNDS:-3}
if [ "${PREFLIGHT:-0}" = 1 ]; then
  SEEDS=${SEEDS:-1}; NOISE=${NOISE:-1}; MODES=${MODES:-"report clade_bound clade_bound_corr"}; TOLERANCE=${TOLERANCE:-}
  OUT=${OUT:-$W/tables}
else
  SEEDS=${SEEDS:-"1 2 3 4 5 6 7 8 9 10"}; NOISE=${NOISE:-"1 2 3 4 5"}
  MODES=${MODES:-"report reject downweight bound bound_corr attach_bound clade_reject clade_reject_corr clade_bound clade_bound_corr"}
  TOLERANCE=${TOLERANCE-"clade_bound_t0.05 clade_bound_t0.2 clade_bound_corr_t0.05 clade_bound_corr_t0.2"}
  OUT=${OUT:-$R}
fi
SAMPLES="clean $(for s in $SEEDS; do printf 's%s ' "$s"; done)"
START_CACHES=${START_CACHES:-"$REPO/data/iberia/timetree_cache.json $H/timetree_cache.json.gz"}
sha() { sha256sum "$@" | awk '{print $1}'; }

# guards
[ -z "$(git -C "$REPO" status --porcelain --untracked-files=no)" ] || die "$REPO has uncommitted changes"
for f in opentree16.1/labelled_supertree.tre opentree16.1/annotations.json ott3.7.3/taxonomy.tsv; do
  [ -s "$OTOL/$f" ] || die "missing $OTOL/$f"
done
export PYTHONPATH=$H:$REPO/src  # the code of this checkout, not an installed timegraft of another one
python -c "import timegraft, dendropy, numpy, yaml" 2>/dev/null || die "the environment lacks timegraft, dendropy, numpy or yaml"
python -c "import timegraft.backbone_build as b, timegraft.webapi as w; assert 'check' in b.CORRESPONDENCE_MODES and w.CACHE_ONLY" \
  2>/dev/null || die "timegraft from $REPO/src lacks the code of PR #204 (correspondence, cache-only)"

# the manifest: what this run is. A WORK with another manifest is refused; with the same one, resumed
settings_text() {
  echo "revision $(git -C "$REPO" rev-parse HEAD)"
  echo "seeds $SEEDS"; echo "noise $NOISE"; echo "modes $MODES"; echo "tolerance $TOLERANCE"
  for f in opentree16.1/labelled_supertree.tre opentree16.1/annotations.json ott3.7.3/taxonomy.tsv; do
    echo "input $f $(sha "$OTOL/$f")"
  done
  echo "input records.tsv.gz $(sha "$REPO/data/iberia/records.tsv.gz")"
  for c in $START_CACHES; do echo "input start_cache $(basename "$c") $(sha "$c")"; done
  echo "config $(cat "$REPO/config/config.yaml" "$REPO/config/iberia.yaml" | sha256sum | awk '{print $1}')"
}
if [ -e "$W/settings.txt" ]; then
  settings_text > "$W/settings.now"
  cmp -s "$W/settings.txt" "$W/settings.now" || { diff "$W/settings.txt" "$W/settings.now" >&2 || true
    die "$W was made by another revision or with other settings; give a fresh WORK"; }
  rm -f "$W/settings.now"; echo "resuming $W"
else
  [ -z "$(ls -A "$W")" ] || die "$W is not empty and holds no run of this script"
  settings_text > "$W/settings.txt"
  {
    echo "host $(hostname)"; echo "started $(date -u +%FT%TZ)"
    python -c "import sys, numpy, dendropy, yaml; print('python', sys.version.split()[0]); print('numpy', numpy.__version__); print('dendropy', dendropy.__version__); print('yaml', yaml.__version__)"
    snakemake --version 2>/dev/null | sed 's/^/snakemake /' || true
  } > "$W/environment.txt"
fi
mkdir -p "$W/acquire" "$W/frozen" "$W/exp" "$W/logs" "$W/sub"

# 1. units, made by this code in WORK alone
if [ ! -s "$W/units/screened.tsv" ]; then
  rm -rf "$W/units" "$W/units_run"
  if [ -n "${UNITS_FROM:-}" ]; then mkdir -p "$W/units_run/units"; cp "$UNITS_FROM"/*.tsv "$W/units_run/units/"; else
    gunzip -c "$REPO/data/iberia/records.tsv.gz" > "$W/records.tsv"
    (cd "$REPO" && snakemake --cores "$JOBS" --configfile config/config.yaml config/iberia.yaml \
       --config outdir="$W/units_run" records="$W/records.tsv" -q -- \
       "$W/units_run/units/filtered.tsv" "$W/units_run/units/representatives.tsv" "$W/units_run/units/screened.tsv") \
       > "$W/logs/units.log" 2>&1 || die "making the units failed (see $W/logs/units.log)"
  fi
  python - "$W/units_run/units" <<'PY' || die "the units do not match each other"
import csv, sys
csv.field_size_limit(10**9)
d = sys.argv[1]
read = lambda n: list(csv.DictReader(open(f"{d}/{n}"), delimiter="\t"))
reps, kept, screened = read("representatives.tsv"), read("filtered.tsv"), read("screened.tsv")
key = next(k for k in ("unit", "bin", "unit_id") if k in reps[0])
units = {r[key] for r in reps}
assert units and units <= {r.get(key) for r in screened}, "units of representatives.tsv missing from screened.tsv"
assert {r["genus"] for r in reps} <= {r["genus"] for r in kept}, "genera of representatives.tsv missing from filtered.tsv"
print(f"units: {len(units)} units, {len({r['genus'] for r in reps})} genera")
PY
  mkdir -p "$W/units"
  for f in filtered.tsv representatives.tsv screened.tsv; do cp "$W/units_run/units/$f" "$W/units/$f"; done
  (cd "$W/units" && sha256sum filtered.tsv representatives.tsv screened.tsv) > "$W/units.sha256"
fi
(cd "$W/units" && sha256sum -c --quiet "$W/units.sha256") || die "$W/units changed since they were made"
for s in $SEEDS; do [ -s "$W/sub/s$s/representatives.tsv" ] || python "$H/subsample.py" "$W/units" "$s" "$W/sub/s$s"; done
units_of() { [ "$1" = clean ] && echo "$W/units" || echo "$W/sub/$1"; }

settings() {  # the backbone.py options of a mode
  local m=$1 o="" t=""
  case $m in *_t*) t=${m##*_t}; m=${m%_t*};; esac
  case $m in *_corr) o="--set backbone_build.ages.node_check.correspondence=check"; m=${m%_corr};; esac
  case $m in clade_*) o="$o --set backbone_build.ages.node_check.basis=clade"; m=${m#clade_};; esac
  [ -z "$t" ] || o="$o --set backbone_build.ages.node_check.tolerance=$t"
  echo "--set backbone_build.ages.node_check.mode=$m $o --set backbone_build.ages.requery.mode=off"
}

done_ok() {  # done_ok DIR: the build finished, and every output is there and parses
  [ -s "$1/DONE" ] || return 1
  (cd "$1" && sha256sum -c --quiet DONE) 2>/dev/null
}
finish() {  # finish DIR: check the outputs, then mark the build done (written last, atomically)
  local d=$1 f
  for f in backbone.tre node_ages.tsv metadata.json genera.tsv crown_ages.tsv; do
    [ -s "$d/$f" ] || { echo "missing $d/$f" >&2; return 1; }
  done
  python -c "import json,csv,sys; json.load(open(sys.argv[1]+'/metadata.json')); assert sum(1 for _ in csv.DictReader(open(sys.argv[1]+'/node_ages.tsv'), delimiter='\t'))" "$d" \
    || { echo "unreadable outputs in $d" >&2; return 1; }
  (cd "$d" && sha256sum backbone.tre node_ages.tsv metadata.json genera.tsv crown_ages.tsv) > "$d/DONE.tmp"
  mv "$d/DONE.tmp" "$d/DONE"
}
build() {  # build DIR UNITS CACHE ONLINE MODE: one backbone build; a build not DONE is made again from scratch
  local d=$1 units=$2 cache=$3 online=$4 mode=$5
  done_ok "$d" && return 0
  rm -rf "$d"; mkdir -p "$d"
  local env=(TIMEGRAFT_CACHE_ONLY=1)
  [ "$online" = online ] && env=(TIMEGRAFT_CACHE_ONLY=0)
  # shellcheck disable=SC2046
  env "${env[@]}" python "$BACKBONE" --repo "$REPO" --units "$units" --otol "$OTOL" --cache "$cache" --out "$d" \
      $(settings "$mode") > "$d/stdout.log" 2>&1 || { echo "FAILED $d (see $d/stdout.log)" >&2; return 1; }
  finish "$d"
}
# everything the functions below use, since xargs runs them in new shells (which also get -euo pipefail)
export -f build finish done_ok settings units_of sha; export W R H REPO OTOL BACKBONE START_CACHES

# 2. acquire, freeze, replay
acquire() {  # acquire SAMPLE ROUND
  local s=$1 c=$W/acquire/$1/cache.json
  mkdir -p "$W/acquire/$s"
  [ -s "$c" ] || python "$H/merge_caches.py" "$c" $START_CACHES > /dev/null || { echo "no start cache for $s" >&2; return 1; }
  rm -rf "$W/acquire/$s/build"
  build "$W/acquire/$s/build" "$(units_of "$s")" "$c" online report
}
replay() {  # replay SAMPLE: the same build from a copy of the frozen cache alone
  local s=$1 d=$W/acquire/$1/replay
  rm -rf "$d"; mkdir -p "$d"
  cp "$W/frozen/cache.json" "$d/cache.json"; chmod u+w "$d/cache.json"
  build "$d/build" "$(units_of "$s")" "$d/cache.json" offline report > "$d/log" 2>&1
}
export -f acquire replay
if [ ! -s "$W/frozen/DONE" ]; then
  todo=$SAMPLES
  for round in $(seq 1 "$ACQUIRE_ROUNDS"); do
    echo "step 2, round $round: acquiring $todo"
    printf '%s\n' $todo | xargs -n 1 -P "$JOBS" bash -euo pipefail -c 'acquire "$1"' _ || die "an acquisition build failed"
    rm -f "$W/frozen/cache.json"
    python "$H/merge_caches.py" "$W/frozen/cache.json" "$W"/acquire/*/cache.json > "$W/logs/merge.log" \
      || die "the acquired caches disagree (see $W/logs/merge.log)"
    chmod a-w "$W/frozen/cache.json"
    missing=""
    for s in $SAMPLES; do
      # the replay must work from the frozen cache alone, and give the acquisition build's outputs again: where
      # a passing error changed what the acquisition picked, the frozen cache can answer for other picks
      if ! replay "$s"; then missing="$missing $s"; continue; fi
      for f in backbone.tre node_ages.tsv; do
        cmp -s "$W/acquire/$s/build/$f" "$W/acquire/$s/replay/build/$f" || { missing="$missing $s"; break; }
      done
    done
    [ -z "$missing" ] && break
    echo "step 2: the frozen cache lacks evidence for:$missing (or its replay differs from the acquisition)"
    grep -h "CacheMiss" $(for s in $missing; do echo "$W/acquire/$s/replay/build/stdout.log"; done) | tail -3 || true
    todo=$missing
    [ "$round" -lt "$ACQUIRE_ROUNDS" ] || die "evidence still missing after $ACQUIRE_ROUNDS rounds:$missing"
  done
  (cd "$W/frozen" && sha256sum cache.json) > "$W/frozen/DONE"
  echo "step 2: evidence frozen, $(python -c "import json,sys; print(len(json.load(open(sys.argv[1]))))" "$W/frozen/cache.json") entries, sha256 $(sha "$W/frozen/cache.json")"
fi
(cd "$W/frozen" && sha256sum -c --quiet DONE) || die "the frozen cache changed"

# 3. score every arm from the frozen cache alone
for s in $NOISE; do
  [ -s "$W/frozen/noise_s$s.json" ] || { python "$H/perturb_cache.py" "$W/frozen/cache.json" "$s" "$W/frozen/noise_s$s.json.tmp" \
    && mv "$W/frozen/noise_s$s.json.tmp" "$W/frozen/noise_s$s.json"; }
done
score() {  # score MODE NAME: a copy of the frozen (or perturbed) cache, offline, cache-only
  local mode=$1 name=$2 d=$W/exp/$1/$2 units src
  done_ok "$d" && return 0
  case $name in n*) units=$W/units; src=$W/frozen/noise_s${name#n}.json;; *) units=$(units_of "$name"); src=$W/frozen/cache.json;; esac
  mkdir -p "$W/exp/$mode"; rm -rf "$d.cache"; cp "$src" "$d.cache"; chmod u+w "$d.cache"
  build "$d" "$units" "$d.cache" offline "$mode" || return 1
  # the build changed nothing in its copy, keys or values (compared as JSON, not as text): it was served by the
  # frozen evidence alone (#204 results review)
  python -c "import json,sys; sys.exit(json.load(open(sys.argv[1])) != json.load(open(sys.argv[2])))" "$src" "$d.cache" \
    || { echo "$d changed its cache copy" >&2; rm -f "$d/DONE"; return 1; }
  rm -f "$d.cache"
}
export -f score
echo "step 3: scoring $(echo $MODES $TOLERANCE | wc -w) modes on $(echo $SAMPLES | wc -w) samples, $(echo $NOISE | wc -w) noise builds per mode"
{
  for mode in $MODES $TOLERANCE; do for s in $SAMPLES; do echo "$mode $s"; done; done
  for mode in $MODES; do for s in $NOISE; do echo "$mode n$s"; done; done
} | xargs -n 2 -P "$JOBS" bash -euo pipefail -c 'score "$1" "$2"' _ || die "a scored build failed; run again with the same WORK to resume"
python "$R/check_arms.py" "$W/exp" $SAMPLES $(for s in $NOISE; do printf 'n%s ' "$s"; done) | tee "$W/logs/check_arms.log" \
  || die "the arms do not share their evidence (see $W/logs/check_arms.log)"

# 4. tables
SEEDS="$SEEDS" NOISE="$NOISE" python "$R/compare_204.py" "$W/exp" "$OUT" $MODES > "$W/logs/compare.log"
if [ -n "$TOLERANCE" ]; then
  SEEDS="$SEEDS" NOISE="$NOISE" python "$R/compare_204.py" "$W/exp" "$OUT/tolerance" clade_bound clade_bound_t0.05 clade_bound_t0.2 \
      clade_bound_corr clade_bound_corr_t0.05 clade_bound_corr_t0.2 > "$W/logs/compare_tolerance.log"
fi
{ cat "$W/settings.txt" "$W/environment.txt"; echo "frozen cache sha256 $(sha "$W/frozen/cache.json")"
  echo "units $(tr '\n' ' ' < "$W/units.sha256")"; echo "finished $(date -u +%FT%TZ)"; } > "$OUT/manifest.txt"
echo "done: tables in $OUT"
