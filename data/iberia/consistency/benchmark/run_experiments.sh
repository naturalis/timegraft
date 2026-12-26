#!/usr/bin/env bash
# The backbone experiments of the gate (#56): clean builds, injected misplacements, perturbed ages,
# dropped genera, and the reproducibility builds. Run after the two full runs (see README.md).
# Since version 2 of the gate (#74) this includes the two injection variants, which version 1 ran
# separately (run_posthoc.sh); builds that already exist are not repeated.
# Exits non-zero if any build failed (listed in exp/failed.txt); rerunning it retries only those.
#
#   run_experiments.sh BENCH REPO OTOL [JOBS] [offline|collect|judged]
#   BENCH_CACHE=FILE run_experiments.sh ...     # start from FILE instead of timetree_cache.json.gz here
#
# BENCH: working folder; holds branch/results/iberia (the full default run) and gets exp/.
# REPO:  checkout of consistency-layer whose pipeline is run. OTOL: folder with the OTT and synthesis files.
# Every build starts from the benchmark cache (timetree_cache.json.gz: the TimeTree and ChecklistBank answers
# of all earlier builds, #87) together with the cache of the full run. With "offline", no build may ask
# TimeTree or ChecklistBank anything: a question the caches cannot answer makes the build fail.
# Every result has a record of what it was made from (inputs.json, by provenance.py) and is made again if any of that
# changed; evaluate.py refuses results that do not belong together.
#
# The arms of Gate 1b (#257):
# ARM_OVERLAY=FILE is a configuration on top of the defaults for the default arm, that of the full default run. If that
# run divided genera into graft units (units/graft_units.tsv), the legacy arm gets whole genera, and the genera are
# divided again for each injected taxonomy (graft_inputs.py).
# A0_GENERA=FILE is backbone/genera.tsv of arm A0, required with ARM_OVERLAY: the genera with an injected error are
# drawn from it in every arm, so that all arms are tested on the same errors.
# "judged" makes the run that is judged, in a new exp/: only from the locked cache BENCH_CACHE, whose checksum is
# committed as PINNED/cache.sha256, and with the cases committed as PINNED/release_gate.json. PINNED is
# data/gates/gate-1b/pinned by default. START_CACHE=FILE is the starting cache that GATE.md of Gate 1b declares. A
# missing answer stops a build (TIMEGRAFT_CACHE_ONLY). The full run has to be one of provenance.py full.
# "collect" makes a run that only collects answers for Gate 1b, which evaluate.py does not judge. Any run with
# ARM_OVERLAY that is not "judged" is one; for arm A0, which has no overlay, it has to be said.
set -euo pipefail
BENCH=$1; REPO=$2; OTOL=$3; JOBS=${4:-2}; OFFLINE=${5:-}
H=$(cd "$(dirname "$0")" && pwd)
U=$BENCH/branch/results/iberia/units
E=$BENCH/exp
SEEDS="1 2 3 4 5"
case "$OFFLINE" in ""|offline|collect|judged) ;; *) echo "the fifth argument is 'offline', 'collect', 'judged' or nothing, not '$OFFLINE'" >&2; exit 2;; esac
export PYTHONPATH=$H:$REPO/src
ARM=""
if [ -n "${ARM_OVERLAY:-}" ]; then
  [ -s "$ARM_OVERLAY" ] || { echo "ARM_OVERLAY $ARM_OVERLAY is missing or empty" >&2; exit 2; }
  ARM="--overlay $(realpath "$ARM_OVERLAY")"
  [ -s "${A0_GENERA:-}" ] || { echo "ARM_OVERLAY needs A0_GENERA, the table of genera of arm A0" >&2; exit 2; }
fi
if [ "$OFFLINE" = judged ]; then
  python "$H/provenance.py" judge "$E" --repo "$REPO" --full-run "$BENCH/branch" --cache "${BENCH_CACHE:?}" \
      --start "${START_CACHE:?}" --genera "${A0_GENERA:?}" --pinned "${PINNED:-$H/../../../gates/gate-1b/pinned}" $ARM
  export TIMEGRAFT_CACHE_ONLY=1
elif [ -e "$E/judged.json" ]; then
  echo "$E holds a judged run; collect answers in another folder" >&2; exit 2
fi
mkdir -p "$E"
if [ "$OFFLINE" = collect ] || { [ -n "$ARM" ] && [ "$OFFLINE" != judged ]; }; then
  echo '{"judged": false}' > "$E/collecting.json"
fi
if [ "$OFFLINE" = collect ]; then OFFLINE=""; fi
rm -f "$E/failed.txt"  # failures of an earlier attempt are retried below
AI=${ARM:+--input overlay=${ARM#--overlay }}  # the arm's configuration as an input of what is made with it
LI="--input overlay=$H/legacy.yaml"
made() { local record=$1; shift; python "$H/provenance.py" make "$E/$record" --repo "$REPO" "$@"; }
SCREENED="--output screened.tsv --output screened_representatives.tsv --output screened_unassigned.tsv --output seconds.txt"
WHOLE="--output representatives.tsv --output filtered.tsv --output screened.tsv"
W=$U  # the units of whole genera
PARTS=""
if [ -s "$U/graft_units.tsv" ]; then
  W=$E/whole_units
  PARTS="--output graft_units.tsv --output graft_unit_members.tsv"
  made whole_units/inputs.json --units "$U" $WHOLE -- python "$H/graft_inputs.py" whole "$U" "$W"
fi
CACHE=$E/start_cache.json
# made again on every invocation, so that answers added to the benchmark cache since the last one are used.
# BENCH_CACHE replaces the benchmark cache of this folder, e.g. by a cache rebuilt online for Gate 1 (#147)
BENCH_CACHE=${BENCH_CACHE:-$H/timetree_cache.json.gz}
[ -s "$BENCH_CACHE" ] || { echo "BENCH_CACHE $BENCH_CACHE is missing or empty" >&2; exit 2; }
echo "start cache: $BENCH_CACHE + $BENCH/branch/resources/api_cache.json" > "$E/start_cache_sources.txt"
python "$H/merge_caches.py" "$CACHE" "$BENCH_CACHE" "$BENCH/branch/resources/api_cache.json"

bb() {  # bb NAME UNITS CACHE_SOURCE [backbone.py options]: build one backbone with its own copy of the cache
  # A build that is there and was made from the same inputs is kept. A failed build is recorded in failed.txt, its
  # partial outputs are removed, and the function returns non-zero.
  local name=$1 units=$2 cache=$3 previous="" inputs=() o; shift 3
  for o in "$@"; do
    case "$previous" in --overlay|--taxonomy) inputs+=(--input "${previous#--}=$o");; esac
    previous=$o
  done
  for o in backbone.tre node_ages.tsv genera.tsv crown_ages.tsv concordance.tsv metadata.json cache.json seconds.txt; do
    inputs+=(--output "$o")
  done
  mkdir -p "$(dirname "$E/$name")"
  if ! made "$name/inputs.json" --units "$units" --otol "$OTOL" "${inputs[@]}" --cache "$cache" --copy-cache --fresh \
      --log "$E/$name.log" -- python "$H/backbone.py" --repo "$REPO" --units "$units" --otol "$OTOL" \
      --cache "$E/$name/cache.json" --out "$E/$name" ${OFFLINE:+--offline} "$@"; then
    echo "FAILED $name (log: $E/$name.log)" >> "$E/failed.txt"
    return 1
  fi
  if [ -e "$E/$name.log" ]; then mv "$E/$name.log" "$E/$name/stdout.log"; fi
}
export -f bb made; export E H REPO OTOL U CACHE OFFLINE

# 0. the screening with the layer off, and the two clean backbones
made legacy_units/inputs.json --raw-units "$W" $LI $SCREENED -- python "$H/screen.py" --repo "$REPO" --units "$W" --out "$E/legacy_units" --overlay "$H/legacy.yaml"
for f in representatives.tsv filtered.tsv; do ln -sf "$W/$f" "$E/legacy_units/$f"; done
# the default screening once more, for the reproducibility check
made default_units_again/inputs.json --raw-units "$U" $AI $SCREENED -- python "$H/screen.py" --repo "$REPO" --units "$U" --out "$E/default_units_again" $ARM
bb legacy_clean "$E/legacy_units" "$CACHE" --overlay "$H/legacy.yaml" & p1=$!
bb default_clean "$U" "$CACHE" $ARM & p2=$!
wait $p1 && wait $p2  # every later build depends on these two: stop here if either failed
# ages of the default without re-queries, which change no age: the reference of the offline noise runs
bb default_norequery "$U" "$E/default_clean/cache.json" $ARM --set backbone_build.ages.requery.mode=off
# every query either arm asks, for the offline runs
made union.json --input legacy="$E/legacy_clean/cache.json" --input default="$E/default_clean/cache.json" \
    --output union_cache.json \
    -- python "$H/provenance.py" union "$E/legacy_clean/cache.json" "$E/default_clean/cache.json" "$E/union_cache.json"

# 1. inputs of the experiments
GENERA=${A0_GENERA:-$E/default_clean/genera.tsv}
for s in $SEEDS; do
  for kind in inject inject_name inject_own; do  # the gate's injection, and the two variants (metrics 1h to 1m)
    D=$E/$kind/s$s; extra=()
    [ "$kind" = inject ] || extra=(12 "${kind#inject_}")
    made "$kind/s$s/inputs.json" --otol "$OTOL" --input genera="$GENERA" --output manifest.tsv --output taxonomy.tsv \
        -- python "$H/inject.py" "$OTOL/ott3.7.3/taxonomy.tsv" "$OTOL/opentree16.1/labelled_supertree.tre" "$GENERA" \
        "$s" "$D/taxonomy.tsv" "$D/manifest.tsv" ${extra[@]+"${extra[@]}"}
    [ "$W" = "$U" ] && continue
    made "$kind/s$s/units/divide.json" --raw-units "$W" --otol "$OTOL" --input taxonomy="$D/taxonomy.tsv" $AI \
        --output representatives.tsv --output filtered.tsv $PARTS \
        -- python "$H/graft_inputs.py" divide --repo "$REPO" --units "$W" --taxonomy "$D/taxonomy.tsv" --otol "$OTOL" \
        --out "$D/units" --threads "$JOBS" $ARM
    made "$kind/s$s/units/screen.json" --raw-units "$D/units" $AI $SCREENED \
        -- python "$H/screen.py" --repo "$REPO" --units "$D/units" --out "$D/units" --threads "$JOBS" $ARM
  done
  made "noise/s$s/inputs.json" --cache "$E/union_cache.json" --output cache.json \
      -- python "$H/perturb_cache.py" "$E/union_cache.json" "$s" "$E/noise/s$s/cache.json"
  made "sub/s$s/units/inputs.json" --units "$U" $WHOLE $PARTS --output genera.txt \
      -- python "$H/subsample.py" "$U" "$s" "$E/sub/s$s/units"
  [ "$W" = "$U" ] || made "sub/s$s/units_legacy/inputs.json" --units "$E/sub/s$s/units" $WHOLE \
      -- python "$H/graft_inputs.py" whole "$E/sub/s$s/units" "$E/sub/s$s/units_legacy"
done

# 2. the builds, JOBS at a time
{
  for s in $SEEDS; do
    I=$U SL=$E/sub/s$s/units
    [ "$W" = "$U" ] || { I=$E/inject/s$s/units; SL=$E/sub/s$s/units_legacy; }
    echo "bb inject/s$s/legacy $E/legacy_units $CACHE --overlay $H/legacy.yaml --taxonomy $E/inject/s$s/taxonomy.tsv"
    echo "bb inject/s$s/default $I $CACHE --taxonomy $E/inject/s$s/taxonomy.tsv $ARM"
    echo "bb noise/s$s/legacy $E/legacy_units $E/noise/s$s/cache.json --overlay $H/legacy.yaml --offline"
    echo "bb noise/s$s/default $U $E/noise/s$s/cache.json --set backbone_build.ages.requery.mode=off --offline $ARM"
    echo "bb sub/s$s/legacy $SL $CACHE --overlay $H/legacy.yaml"
    echo "bb sub/s$s/default $E/sub/s$s/units $CACHE $ARM"
    for mode in name own; do
      [ "$W" = "$U" ] || I=$E/inject_$mode/s$s/units
      echo "bb inject_$mode/s$s/default $I $CACHE --taxonomy $E/inject_$mode/s$s/taxonomy.tsv $ARM"
      echo "bb inject_$mode/s$s/legacy $E/legacy_units $CACHE --overlay $H/legacy.yaml --taxonomy $E/inject_$mode/s$s/taxonomy.tsv"
    done
  done
  # one feature of the layer switched back at a time (report only)
  echo "bb ablate/identifiers_from_ott $U $CACHE $ARM --set backbone_build.col.join=ott"
  echo "bb ablate/no_reanchoring $U $CACHE $ARM --set backbone_build.reanchor.mode=report"
  echo "bb ablate/mrca_anchoring $U $CACHE $ARM --set backbone_build.anchoring.rule=mrca --set backbone_build.anchoring.prefer_sampled=false"
  echo "bb ablate/precedence_ages $U $CACHE $ARM --set backbone_build.ages.method=precedence"
  echo "bb ablate/global_crowns $U $CACHE $ARM --set backbone_build.crown_query.basis=global"
  # reproducibility: the default again from the cache it left, with and without the network
  echo "bb repro/again $U $E/default_clean/cache.json $ARM"
  echo "bb repro/offline $U $E/default_clean/cache.json $ARM --offline"
} | tr '\n' '\0' | xargs -0 -n 1 -P "$JOBS" bash -c 'eval "$1"' _ || true  # xargs runs every job; failures are collected below
if [ -e "$E/failed.txt" ]; then
  echo "some builds failed; rerun this script to retry them:" >&2
  cat "$E/failed.txt" >&2
  exit 1
fi
