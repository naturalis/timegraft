#!/usr/bin/env bash
# Close-out of the #204 comparison on the outputs of a finished run204.sh run (results review 6451737286).
# Builds only five backbones; the 204 scored builds are read, never made again.
#
#     bash close_204.sh WORK OTOL BASE OUT
#
# WORK: the finished run204.sh WORK (left unchanged; new files go under WORK/close). OTOL: as for run204.sh.
# BASE: a clean checkout of the merged base (epic-130-sequence-handling) for the regression. OUT: where the tables
# go (new or empty).
#
#   1. audit_204.py: integrity of the retained outputs and the descriptive tables (outcomes, correspondence,
#      bounds). Stops if an integrity check fails.
#   2. compare_204.py again, from the retained builds: the verdict on unrounded values, seeds.tsv with six digits.
#   3. replay: four of the scored builds (report and clade_bound_corr clean, clade_bound s1, report n1) made again
#      offline from a fresh copy of their cache; the copy must be unchanged as JSON (keys and values), and
#      backbone.tre and node_ages.tsv must equal the kept ones byte for byte.
#   4. regression: the clean build in mode report with the base's code and settings, on a copy of the frozen
#      cache, against the clean report build of this run: topology, ages, TimeTree answers and calibrations. The
#      base has no cache-only switch, so a request the frozen cache lacks (the base asks its probes with the bare
#      genus id, #208) goes online; report mode dates nothing by the probes, and the entries added are counted.
set -euo pipefail
die() { echo "close_204: $*" >&2; exit 1; }
[ $# -eq 4 ] || die "usage: bash close_204.sh WORK OTOL BASE OUT"
W=$(cd "$1" 2>/dev/null && pwd) || die "missing $1"; OTOL=$(cd "$2" 2>/dev/null && pwd) || die "missing $2"
BASE=$(cd "$3" 2>/dev/null && pwd) || die "missing $3"; OUT=$(mkdir -p "$4" && cd "$4" && pwd)
R=$(cd "$(dirname "$0")" && pwd); H=$(cd "$R/.." && pwd)
REPO=${REPO:-$(git -C "$R" rev-parse --show-toplevel)}
BACKBONE=${BACKBONE:-$H/backbone.py}
[ -s "$W/settings.txt" ] && [ -s "$W/frozen/DONE" ] || die "$W holds no finished run204.sh run"
[ -z "$(ls -A "$OUT")" ] || die "$OUT is not empty"
[ -z "$(git -C "$REPO" status --porcelain --untracked-files=no)" ] || die "$REPO has uncommitted changes"
[ -z "$(git -C "$BASE" status --porcelain --untracked-files=no)" ] || die "$BASE has uncommitted changes"
[ -s "$BASE/workflow/scripts/build_backbone.py" ] || die "$BASE is not a timegraft checkout"
field() { awk -v k="$1" '$1 == k { $1 = ""; sub(/^ /, ""); print }' "$W/settings.txt"; }
SEEDS=$(field seeds); NOISE=$(field noise); MODES=$(field modes); TOLERANCE=$(field tolerance)
C=$W/close; rm -rf "$C"; mkdir -p "$C"
{ echo "close revision $(git -C "$REPO" rev-parse HEAD)"; echo "run $(field revision)"
  echo "base revision $(git -C "$BASE" rev-parse HEAD)"; echo "started $(date -u +%FT%TZ)"; } > "$OUT/close.txt"

echo "1. audit"
PYTHONPATH=$H:$REPO/src python "$R/audit_204.py" "$W" "$OUT/audit" || die "an integrity check failed (see $OUT/audit/integrity.txt)"

echo "2. tables from the retained builds"
PYTHONPATH=$H:$REPO/src SEEDS="$SEEDS" NOISE="$NOISE" python "$R/compare_204.py" "$W/exp" "$OUT" $MODES > "$C/compare.log"
if [ -n "$TOLERANCE" ]; then
  PYTHONPATH=$H:$REPO/src SEEDS="$SEEDS" NOISE="$NOISE" python "$R/compare_204.py" "$W/exp" "$OUT/tolerance" clade_bound \
      clade_bound_t0.05 clade_bound_t0.2 clade_bound_corr clade_bound_corr_t0.05 clade_bound_corr_t0.2 > "$C/compare_tolerance.log"
fi
cp "$W/settings.txt" "$OUT/settings.txt"

opts() {  # the backbone.py options of a mode, as run204.sh gives them
  local m=$1 o="" t=""
  case $m in *_t*) t=${m##*_t}; m=${m%_t*};; esac
  case $m in *_corr) o="--set backbone_build.ages.node_check.correspondence=check"; m=${m%_corr};; esac
  case $m in clade_*) o="$o --set backbone_build.ages.node_check.basis=clade"; m=${m#clade_};; esac
  [ -z "$t" ] || o="$o --set backbone_build.ages.node_check.tolerance=$t"
  echo "--set backbone_build.ages.node_check.mode=$m $o --set backbone_build.ages.requery.mode=off"
}
units_of() { case $1 in clean|n*) echo "$W/units";; *) echo "$W/sub/$1";; esac; }
cache_of() { case $1 in n*) echo "$W/frozen/noise_s${1#n}.json";; *) echo "$W/frozen/cache.json";; esac; }

echo "3. replay"
: > "$OUT/replay.txt"
for pair in "report clean" "clade_bound_corr clean" "clade_bound s1" "report n1"; do
  set -- $pair; m=$1; s=$2; d=$C/replay/$m/$s; src=$(cache_of "$s")
  [ -d "$W/exp/$m/$s" ] || { echo "skip $m/$s: not in this run" >> "$OUT/replay.txt"; continue; }
  mkdir -p "$d"; cp "$src" "$d.cache"; chmod u+w "$d.cache"
  # shellcheck disable=SC2046
  TIMEGRAFT_CACHE_ONLY=1 PYTHONPATH=$H:$REPO/src python "$BACKBONE" --repo "$REPO" --units "$(units_of "$s")" \
      --otol "$OTOL" --cache "$d.cache" --out "$d" $(opts "$m") > "$d/stdout.log" 2>&1 || die "replay $m/$s failed (see $d/stdout.log)"
  same_cache=$(python -c "import json,sys; print('yes' if json.load(open(sys.argv[1])) == json.load(open(sys.argv[2])) else 'no')" "$src" "$d.cache")
  same_out=yes
  for f in backbone.tre node_ages.tsv; do cmp -s "$d/$f" "$W/exp/$m/$s/$f" || same_out=no; done
  echo "$m/$s: cache copy unchanged as JSON: $same_cache; backbone.tre and node_ages.tsv identical: $same_out" >> "$OUT/replay.txt"
  [ "$same_cache" = yes ] && [ "$same_out" = yes ] || die "replay of $m/$s differs (see $OUT/replay.txt)"
done
cat "$OUT/replay.txt"

echo "4. regression against the base"
d=$C/base/clean; mkdir -p "$d"; cp "$W/frozen/cache.json" "$d.cache"; chmod u+w "$d.cache"
# shellcheck disable=SC2046
PYTHONPATH=$H:$BASE/src python "$BACKBONE" --repo "$BASE" --units "$W/units" --otol "$OTOL" --cache "$d.cache" \
    --out "$d" $(opts report) > "$d/stdout.log" 2>&1 || die "the base build failed (see $d/stdout.log)"
PYTHONPATH=$H:$REPO/src python - "$d" "$W/exp/report/clean" "$W/frozen/cache.json" "$d.cache" > "$OUT/regression.txt" <<'PY'
import csv, json, math, sys
from pathlib import Path
import dendropy
csv.field_size_limit(10**9)
base, head, frozen, cache = map(Path, sys.argv[1:5])
def topo(p):
    t = dendropy.Tree.get(path=str(p / "backbone.tre"), schema="newick", preserve_underscores=True, rooting="force-rooted")
    return frozenset(frozenset(l.taxon.label for l in n.leaf_iter()) for n in t.preorder_internal_node_iter())
def rows(p):
    return {r["synth_node"] or r["node"]: r for r in csv.DictReader(open(p / "node_ages.tsv"), delimiter="\t")}
b, h = rows(base), rows(head)
added = len(json.load(open(cache))) - len(json.load(open(frozen)))
print(f"cache entries the base added (asked online): {added}")
print(f"topology identical: {'yes' if topo(base) == topo(head) else 'no'}")
shared = [k for k in h if k in b]
print(f"nodes: base {len(b)}, head {len(h)}, shared {len(shared)}")
for col in ("query_ids", "timetree_age", "timetree_mrca_ncbi", "calibration_sigma"):
    print(f"{col}: differs at {sum(b[k].get(col, '') != h[k].get(col, '') for k in shared)} nodes")
ratio = [abs(math.log(float(h[k]["age"]) / float(b[k]["age"]))) for k in shared
         if float(h[k]["age"] or 0) > 0 and float(b[k]["age"] or 0) > 0]
ratio.sort()
q = lambda p: ratio[min(len(ratio) - 1, int(p * len(ratio)))] if ratio else float("nan")
print(f"|log(age head / age base)|: median {q(0.5):.6f}, 90% {q(0.9):.6f}, max {ratio[-1] if ratio else float('nan'):.6f}")
print(f"ages identical: {sum(b[k]['age'] == h[k]['age'] for k in shared)} of {len(shared)}")
mb = json.load(open(base / "metadata.json"))["ages"]["final"]
mh = json.load(open(head / "metadata.json"))["ages"]["final"]
print(f"2a: base {mb['severe']} of {mb['n']}, head {mh['severe']} of {mh['n']}; 2b: base {mb['weighted_rms']}, head {mh['weighted_rms']}")
PY
cat "$OUT/regression.txt"
echo "finished $(date -u +%FT%TZ)" >> "$OUT/close.txt"
echo "done: $OUT"
