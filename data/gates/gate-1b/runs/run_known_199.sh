#!/usr/bin/env bash
# Known-answer test of #199, step 2: the backbones from the collapsed syntheses, without the option and with each value.
#
#   run_known_199.sh WORK UNITS OTOL CACHE [JOBS]
#
# WORK is the output folder of collapse.py, UNITS the folder units/ of arm A0, OTOL the Open Tree files and CACHE the
# cache of the declaration. With ONLINE=1 missing answers are asked and stay in the cache of each backbone, to be added
# to CACHE with merge_caches.py before it is locked; without it every request fails.
set -euo pipefail
[ $# -ge 4 ] || { sed -n 2,9p "$0" >&2; exit 2; }
work=$(realpath "$1") units=$(realpath "$2") otol=$(realpath "$3") cache=$(realpath "$4") jobs=${5:-4}
repo=$(cd "$(dirname "$0")/../../../.." && pwd)
export repo units otol cache
build() {
    folder=$1 mode=$2 out="$1/$2"
    [ -e "$out/seconds.txt" ] && exit 0
    mkdir -p "$out"
    cp "$cache" "$out/cache.json"
    offline=--offline; [ "${ONLINE:-0}" = 1 ] && offline=
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python "$repo/data/iberia/consistency/benchmark/backbone.py" \
        --repo "$repo" --units "$units" --otol "$otol" --cache "$out/cache.json" --out "$out" \
        --synth "$folder/labelled_supertree.tre" --set "backbone_build.polytomies.taxonomy=$mode" $offline \
        > "$out/run.log" 2>&1 || { echo "failed: $out (see run.log)" >&2; exit 1; }
}
export -f build
for folder in "$work"/seed_*; do
    for mode in off family family_order all_ranks; do printf '%s\0%s\0' "$folder" "$mode"; done
done | xargs -0 -n 2 -P "$jobs" bash -euo pipefail -c 'build "$1" "$2"' _
