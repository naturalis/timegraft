#!/usr/bin/env bash
# The builds of #123: the Iberian backbone for each mode of ages.node_check, offline from the benchmark cache.
#
#     ./run_modes.sh WORK REPO OTOL [JOBS]
#
# WORK is a scratch folder (about 3 GB), REPO a checkout of the code under test, OTOL the Open Tree files
# (opentree16.1/{labelled_supertree.tre,annotations.json}, ott3.7.3/taxonomy.tsv). Per mode, WORK/exp/MODE gets
# the clean build (clean), the builds with half the genera (s1 to s5; subsample.py) and with perturbed
# TimeTree ages (n1 to n5; perturb_cache.py, re-queries off as in the gate). Every build is offline
# (backbone.py --offline): the benchmark cache together with the Iberian cache holds every answer they need.
# With DOWN_MODES set (for 6f, not yet run; see README.md), also the downstream runs (downstream.py, #81) on the
# clean build and on s1 and s2 of those modes; DOWN_REPO can be a checkout of main, so that the memo of
# build_genus is not invalidated by changes to src/ while they run.
#
# compare_modes.py and pd_modes.py read the results.
set -euo pipefail
W=$1; REPO=$2; OTOL=$3; JOBS=${4:-2}
H=$(cd "$(dirname "$0")/.." && pwd)
DOWN_REPO=${DOWN_REPO:-$REPO}
DOWN_MODES=${DOWN_MODES:-}
export PYTHONPATH=$H:$REPO/src
mkdir -p "$W/units" "$W/ref"

# the units of the reference run of #77, with filtered.tsv rebuilt from the records
if [ ! -s "$W/ref/units/filtered.tsv" ]; then
  tar xzf "$REPO/data/iberia/iberia-reference.tar.gz" -C "$W/ref"
  (cd "$REPO" && mkdir -p resources/iberia && gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv \
     && snakemake --cores "$JOBS" --configfile config/config.yaml config/iberia.yaml -q -- results/iberia/units/filtered.tsv)
  cp "$REPO/results/iberia/units/filtered.tsv" "$W/ref/units/filtered.tsv"
fi
[ -s "$W/cache.json" ] || python "$H/merge_caches.py" "$W/cache.json" "$REPO/data/iberia/timetree_cache.json" \
    "$H/timetree_cache.json.gz"
for s in 1 2 3 4 5; do [ -s "$W/sub/s$s/genera.txt" ] || python "$H/subsample.py" "$W/ref/units" "$s" "$W/sub/s$s"; done
for s in 1 2 3 4 5; do [ -s "$W/noise_s$s.json" ] || python "$H/perturb_cache.py" "$W/cache.json" "$s" "$W/noise_s$s.json"; done

bb() {  # bb MODE NAME UNITS CACHE [backbone.py options]
  local mode=$1 name=$2 units=$3 cache=$4; shift 4
  local d=$W/exp/$mode/$name
  [ -s "$d/backbone.tre" ] && return 0
  mkdir -p "$d"; cp "$cache" "$d/cache.json"
  python "$H/backbone.py" --repo "$REPO" --units "$units" --otol "$OTOL" --cache "$d/cache.json" --out "$d" \
      --offline "$@" > "$d/stdout.log" 2>&1 || { echo "FAILED $mode/$name" >&2; return 1; }
  rm -f "$d/cache.json"
}
export -f bb; export W REPO OTOL H

settings() {  # the backbone.py options of a mode
  case $1 in
    clade_bound_t*) echo "--set backbone_build.ages.node_check.mode=bound --set backbone_build.ages.node_check.basis=clade --set backbone_build.ages.node_check.tolerance=${1#clade_bound_t}";;
    clade_*) echo "--set backbone_build.ages.node_check.mode=${1#clade_} --set backbone_build.ages.node_check.basis=clade";;
    *) echo "--set backbone_build.ages.node_check.mode=$1";;
  esac
}
{
  for mode in report reject downweight bound attach attach_bound clade_reject clade_bound; do
    o=$(settings $mode)
    echo "bb $mode clean $W/ref/units $W/cache.json $o"
    for s in 1 2 3 4 5; do
      echo "bb $mode s$s $W/sub/s$s $W/cache.json $o"
      echo "bb $mode n$s $W/ref/units $W/noise_s$s.json $o --set backbone_build.ages.requery.mode=off"
    done
  done
  for mode in clade_bound_t0.05 clade_bound_t0.2; do  # the tolerance
    for s in clean 1 2 3 4 5; do
      if [ $s = clean ]; then echo "bb $mode clean $W/ref/units $W/cache.json $(settings $mode)"
      else echo "bb $mode s$s $W/sub/s$s $W/cache.json $(settings $mode)"; fi
    done
  done
} | tr '\n' '\0' | xargs -0 -n 1 -P "$JOBS" bash -c 'eval "$1"' _

for mode in $DOWN_MODES; do
  mkdir -p "$W/down"  # the logs below are written there before downstream.py creates anything
  for name in clean s1 s2; do
    out=$W/down/$mode/$name
    [ -s "$out/seconds.txt" ] && continue
    genera=(); [ $name = clean ] || genera=(--genera "$W/sub/$name/genera.txt")
    PYTHONPATH=$H python "$H/downstream.py" --repo "$DOWN_REPO" --backbone "$W/exp/$mode/$name" --units "$W/ref/units" \
        --out "$out" --memo "$W/down/memo" --jobs "$JOBS" --threads "$JOBS" "${genera[@]}" > "$W/down/$mode.$name.log" 2>&1
  done
done

python "$H/results_123/compare_modes.py" "$W/exp" "$H/results_123" report reject downweight bound attach \
    attach_bound clade_reject clade_bound
python "$H/results_123/compare_modes.py" "$W/exp" "$H/results_123/tolerance" clade_bound_t0.05 clade_bound \
    clade_bound_t0.2
[ -z "$DOWN_MODES" ] || python "$H/results_123/pd_modes.py" "$W/down" "$H/results_123/downstream.tsv" $DOWN_MODES
