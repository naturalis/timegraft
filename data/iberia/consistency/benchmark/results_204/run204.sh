#!/usr/bin/env bash
# The comparison of #204: the modes of ages.node_check on the Iberian backbone again, with the TimeTree queries
# of #210 (PR #217) and the correspondence check of #204. See README.md for the design and what is judged.
#
#     bash run204.sh WORK OTOL [JOBS]
#
# WORK is a fresh scratch folder (about 4 GB); WORK/exp must not exist. OTOL holds the Open Tree files
# (opentree16.1/{labelled_supertree.tre,annotations.json}, ott3.7.3/taxonomy.tsv). The code under test is the
# checkout this script is in, which must have no uncommitted changes; its revision goes into WORK/manifest.txt.
#
# 1. Units: the reference units of #77 (the same as results_123, so that only the queries differ), and
#    subsamples with half the genera, seeds SEEDS (default 1 to 10).
# 2. Online: per sample (clean, s1, ...) every mode in turn, on one cache per sample that starts from the
#    Iberian and benchmark caches (as results_123 did). Answers TimeTree gives for the new queries are added;
#    answers already cached are reused. Samples run in parallel (JOBS, default 4), modes of a sample in turn,
#    so that no two builds write one cache.
# 3. The caches of step 2 merged into WORK/cache204.json (merge_caches.py stops if two disagree), then per mode
#    five builds with every TimeTree age perturbed, offline, re-queries off (as in the gate).
# 4. compare_204.py writes modes.tsv, seeds.tsv, switches.tsv and the tolerance tables to OUT (default: this
#    folder), and the merged cache is kept as WORK/cache204.json.gz.
#
# BACKBONE (default ../backbone.py) and the step-1 commands can be replaced for a toy check (toy_check.sh).
set -euo pipefail
die() { echo "run204: $*" >&2; exit 1; }
[ $# -ge 2 ] || die "usage: bash run204.sh WORK OTOL [JOBS]"
W=$(mkdir -p "$1" && cd "$1" && pwd); OTOL=$2; JOBS=${3:-4}
R=$(cd "$(dirname "$0")" && pwd); H=$(cd "$R/.." && pwd)
REPO=${REPO:-$(git -C "$R" rev-parse --show-toplevel)}
BACKBONE=${BACKBONE:-$H/backbone.py}
OUT=${OUT:-$R}
SEEDS=${SEEDS:-"1 2 3 4 5 6 7 8 9 10"}
NOISE="1 2 3 4 5"
MODES="report reject downweight bound bound_corr attach_bound clade_reject clade_reject_corr clade_bound clade_bound_corr"
TOLERANCE="clade_bound_t0.05 clade_bound_t0.2 clade_bound_corr_t0.05 clade_bound_corr_t0.2"

# guards: a fresh run of committed code, with every input in place
[ -z "$(git -C "$REPO" status --porcelain --untracked-files=no)" ] || die "$REPO has uncommitted changes"
[ ! -e "$W/exp" ] || die "$W/exp exists; give a fresh WORK folder"
for f in opentree16.1/labelled_supertree.tre opentree16.1/annotations.json ott3.7.3/taxonomy.tsv; do
  [ -s "$OTOL/$f" ] || die "missing $OTOL/$f"
done
# the code of this checkout, not an installed timegraft of another checkout
export PYTHONPATH=$H:$REPO/src
python -c "import timegraft, dendropy, numpy, yaml" 2>/dev/null || die "the environment lacks timegraft, dendropy, numpy or yaml"
python -c "import timegraft.backbone_build as b; assert 'check' in b.CORRESPONDENCE_MODES" 2>/dev/null \
  || die "timegraft from $REPO/src has no ages.node_check.correspondence: check out the branch of PR #204"
mkdir -p "$W/ref" "$W/sub" "$W/caches" "$W/exp" "$W/logs"
{
  echo "revision $(git -C "$REPO" rev-parse HEAD)"
  echo "started $(date -u +%FT%TZ) on $(hostname)"
  echo "jobs $JOBS"; echo "seeds $SEEDS"; echo "modes $MODES"; echo "tolerance $TOLERANCE"
} > "$W/manifest.txt"

# 1. units
if [ ! -s "$W/ref/units/filtered.tsv" ]; then
  if [ -n "${REF_UNITS:-}" ]; then cp -r "$REF_UNITS" "$W/ref/units"; else
    tar xzf "$REPO/data/iberia/iberia-reference.tar.gz" -C "$W/ref"
    (cd "$REPO" && mkdir -p resources/iberia && gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv \
       && snakemake --cores "$JOBS" --configfile config/config.yaml config/iberia.yaml -q -- results/iberia/units/filtered.tsv)
    cp "$REPO/results/iberia/units/filtered.tsv" "$W/ref/units/filtered.tsv"
  fi
fi
for s in $SEEDS; do [ -s "$W/sub/s$s/representatives.tsv" ] || python "$H/subsample.py" "$W/ref/units" "$s" "$W/sub/s$s"; done
[ -s "$W/start.json" ] || python "$H/merge_caches.py" "$W/start.json" ${START_CACHES:-"$REPO/data/iberia/timetree_cache.json" "$H/timetree_cache.json.gz"}

settings() {  # the backbone.py options of a mode
  local m=$1 o="" t=""
  case $m in *_t*) t=${m##*_t}; m=${m%_t*};; esac
  case $m in *_corr) o="--set backbone_build.ages.node_check.correspondence=check"; m=${m%_corr};; esac
  case $m in clade_*) o="$o --set backbone_build.ages.node_check.basis=clade"; m=${m#clade_};; esac
  [ -z "$t" ] || o="$o --set backbone_build.ages.node_check.tolerance=$t"
  echo "--set backbone_build.ages.node_check.mode=$m $o"
}
units_of() { [ "$1" = clean ] && echo "$W/ref/units" || echo "$W/sub/$1"; }

online() {  # online SAMPLE: every mode of one sample in turn, on that sample's cache
  local name=$1 units cache mode d
  units=$(units_of "$name"); cache=$W/caches/$name.json
  [ -s "$cache" ] || cp "$W/start.json" "$cache"
  for mode in $MODES $TOLERANCE; do
    d=$W/exp/$mode/$name
    [ -s "$d/backbone.tre" ] && continue
    mkdir -p "$d"
    # shellcheck disable=SC2046
    python "$BACKBONE" --repo "$REPO" --units "$units" --otol "$OTOL" --cache "$cache" --out "$d" \
        $(settings "$mode") > "$d/stdout.log" 2>&1 || { echo "FAILED $mode/$name (see $d/stdout.log)" >&2; return 1; }
  done
}
export -f online settings units_of; export W REPO OTOL BACKBONE MODES TOLERANCE

# 2. online, samples in parallel
echo "step 2: online builds, $(echo clean $SEEDS | wc -w) samples x $(echo $MODES $TOLERANCE | wc -w) modes, $JOBS at a time"
printf '%s\n' clean $(for s in $SEEDS; do echo "s$s"; done) | xargs -n 1 -P "$JOBS" bash -c 'online "$1"' _ \
  || die "an online build failed; fix it and run again with the same WORK after removing $W/exp/*/<failed build>"

# 3. merged cache, then the noise builds offline
python "$H/merge_caches.py" "$W/cache204.json" "$W/caches/"*.json
gzip -9nc "$W/cache204.json" > "$W/cache204.json.gz"
for s in $NOISE; do [ -s "$W/noise_s$s.json" ] || python "$H/perturb_cache.py" "$W/cache204.json" "$s" "$W/noise_s$s.json"; done
noise() {  # noise MODE SEED
  local mode=$1 s=$2 d=$W/exp/$1/n$2
  [ -s "$d/backbone.tre" ] && return 0
  mkdir -p "$d"; cp "$W/noise_s$s.json" "$d/cache.json"
  # shellcheck disable=SC2046
  python "$BACKBONE" --repo "$REPO" --units "$W/ref/units" --otol "$OTOL" --cache "$d/cache.json" --out "$d" \
      --offline $(settings "$mode") --set backbone_build.ages.requery.mode=off > "$d/stdout.log" 2>&1 \
      || { echo "FAILED $mode/n$s (see $d/stdout.log)" >&2; return 1; }
  rm -f "$d/cache.json"
}
export -f noise
echo "step 3: noise builds, offline"
for mode in $MODES; do for s in $NOISE; do echo "$mode $s"; done; done | xargs -n 2 -P "$JOBS" bash -c 'noise "$1" "$2"' _

# 4. the tables
echo "step 4: comparison"
SEEDS="$SEEDS" python "$R/compare_204.py" "$W/exp" "$OUT" $MODES
SEEDS="$SEEDS" python "$R/compare_204.py" "$W/exp" "$OUT/tolerance" clade_bound_t0.05 clade_bound clade_bound_t0.2 \
    clade_bound_corr_t0.05 clade_bound_corr clade_bound_corr_t0.2
echo "finished $(date -u +%FT%TZ)" >> "$W/manifest.txt"
cp "$W/manifest.txt" "$OUT/manifest.txt"
echo "done: tables in $OUT, merged cache $W/cache204.json.gz"
