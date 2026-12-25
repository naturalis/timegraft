#!/usr/bin/env bash
# Known-answer test of #151: draw the pairs, divide them, build the backbones and score them.
#
#   run_known_151.sh A0 OTOL CACHE WORK [JOBS]
#
# A0 is the output folder of arm A0 (units/ and backbone/), OTOL the Open Tree files, CACHE the cache of the
# declaration. ONLINE=1 lets TimeTree answer what CACHE does not hold, as in run_known_199.sh.
set -euo pipefail
[ $# -ge 4 ] || { sed -n 2,8p "$0" >&2; exit 2; }
a0=$(realpath "$1") otol=$(realpath "$2") cache=$(realpath "$3") jobs=${5:-4}
mkdir -p "$4"; work=$(realpath "$4")
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../../.." && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 repo otol cache
[ -e "$work/seed_05/pairs.tsv" ] || python "$here/known_151.py" make --units "$a0/units" --backbone "$a0/backbone" \
    --otol "$otol" --out "$work"
for s in 1 2 3 4 5; do
    [ -e "$work/seed_0$s/split/screened.tsv" ] || python "$here/known_151.py" split --work "$work" --seed $s \
        --otol "$otol" --threads "$jobs"
done
# the look-up of names and re-anchoring are off in all backbones of this test, the true one included
build() {
    out=$1 units=$2 taxonomy=$3 graft_units=$4
    [ -e "$out/seconds.txt" ] && exit 0
    mkdir -p "$out"
    cp "$cache" "$out/cache.json"
    set -- --repo "$repo" --units "$units" --otol "$otol" --cache "$out/cache.json" --out "$out"
    [ "$taxonomy" = - ] || set -- "$@" --taxonomy "$taxonomy"
    [ "$graft_units" = - ] || set -- "$@" --graft-units "$graft_units"
    [ "${ONLINE:-0}" = 1 ] || set -- "$@" --offline
    python "$repo/data/iberia/consistency/benchmark/backbone.py" "$@" --set backbone_build.col.enabled=false \
        --set backbone_build.concordance.enabled=false --set backbone_build.reanchor.mode=off \
        > "$out/run.log" 2>&1 || { echo "failed: $out (see run.log)" >&2; exit 1; }
}
export -f build
{
    printf '%s\0' "$work/true" "$a0/units" - -
    for s in 1 2 3 4 5; do
        d="$work/seed_0$s"
        printf '%s\0' "$d/off" "$d/merged" "$d/taxonomy.tsv" -
        printf '%s\0' "$d/on" "$d/split" "$d/taxonomy.tsv" "$d/split/graft_units.tsv"
    done
} | xargs -0 -n 4 -P "$jobs" bash -euo pipefail -c 'build "$@"' _
python "$here/known_151.py" score --work "$work"
