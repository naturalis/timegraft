#!/usr/bin/env bash
# End-to-end tests of run_build.sh on the toy data, each in a fresh worktree of HEAD (which must be committed).
# From the repository root, in the conda environment timegraft:
#
#   bash data/builds/bold-coi-1/test_launcher.sh SCRATCH
#
# SCRATCH must not exist. Cases: a complete build; an interrupted build carried on with RESUME=1 (two attempts
# in the manifest); resume refused after the package changed, after the records or the list of dropped records changed, and without a first
# attempt; an interrupted ingest redone on resume; and the refusals of a fresh start (WORK or output exists,
# a modified tracked file, a file committed outside the folder). Prints one line per case and exits 1 if any
# case fails.
set -uo pipefail
SCRATCH=${1:?SCRATCH}
if [ -e "$SCRATCH" ]; then echo "refusing: $SCRATCH exists"; exit 2; fi
mkdir -p "$SCRATCH"; SCRATCH=$(cd "$SCRATCH" && pwd)
REPO=$(git rev-parse --show-toplevel); HEAD=$(git rev-parse HEAD)
L=data/builds/bold-coi-1/run_build.sh
OUT=results/bold_coi_1_toy
FAIL=0
echo '{"toy": 1}' > "$SCRATCH/cache.json"
pass() { echo "ok    $1"; }
fail() { echo "FAIL  $1"; FAIL=1; }
fresh() { git -C "$REPO" worktree add -q --detach "$SCRATCH/$1" "$HEAD" && cd "$SCRATCH/$1"; }
expect() {  # expect NAME CODE PATTERN CMD...: CMD exits CODE and its output matches PATTERN
  local name=$1 code=$2 pattern=$3; shift 3; local out rc
  out=$("$@" 2>&1); rc=$?
  if [ "$rc" -eq "$code" ] && grep -qE -- "$pattern" <<< "$out"; then pass "$name"; else fail "$name (exit $rc)"; tail -5 <<< "$out"; fi
}
jq_py() { python -c "import json, sys; d = json.load(open(sys.argv[1])); print(eval(sys.argv[2]))" "$@"; }

# 1. a complete build
fresh complete
expect "complete build" 0 "^done:" bash $L toy "$SCRATCH/w_complete" 4 "$SCRATCH/cache.json"
[ "$(jq_py $OUT/manifest.json '[a["status"] for a in d["run"]["attempts"]]')" = "['completed']" ] && pass "one attempt, completed" || fail "one attempt, completed"
[ -s $OUT/replicates/trees/001.tre ] && [ ! -e $OUT/replicates/trees/002.tre ] && pass "only replicate 001 assembled" || fail "only replicate 001 assembled"
[ "$(jq_py $OUT/manifest.json 'd["run"]["assemble_one_replicate"]["returncode"]')" = 0 ] && pass "assembly cost recorded" || fail "assembly cost recorded"
[ -s $OUT.build/cache_start.json.gz ] && [ -s $OUT.build/cache_end.json.gz ] && pass "cache snapshots kept" || fail "cache snapshots kept"
! grep -q "Corallina" $OUT/genera.tsv && ! grep -q "ALGA1" resources/bold_toy/records.tsv && pass "non-animal phylum left out" || fail "non-animal phylum left out"
grep -q "^BADI1	" $OUT.build/dropped_records.tsv && ! grep -q "^BADI1	" resources/bold_toy/records.tsv \
  && pass "sequence with a non-nucleotide letter left out and listed" || fail "sequence with a non-nucleotide letter left out and listed"
[ "$(jq_py $OUT/manifest.json 'd["inputs"]["records_dropped_not_nucleotides"]["record_ids"]')" = "['BADI1']" ] \
  && pass "dropped record in the manifest" || fail "dropped record in the manifest"
M1=$(sha256sum $OUT.build/assemble_001.json | cut -d' ' -f1)
expect "report-only retry after a complete build" 0 "^done:" env RESUME=1 bash $L toy "$SCRATCH/w_retry" 4 "$SCRATCH/cache.json"
[ "$(sha256sum $OUT.build/assemble_001.json | cut -d' ' -f1)" = "$M1" ] && [ ! -e "$SCRATCH/w_retry/assemble_001.json" ] \
  && pass "assembly measurement kept on retry" || fail "assembly measurement kept on retry"
python - resources/bold_toy/records.tsv "$SCRATCH/w_complete/ingest.txt" <<'PY' && pass "records sorted, all kept records present" || fail "records sorted, all kept records present"
import csv, re, sys
rows = list(csv.reader(open(sys.argv[1], newline=""), delimiter="\t"))
kept = int(re.search(r"kept=(\d+)", open(sys.argv[2]).read()).group(1)) - 1   # less the record with an 'I'
body = rows[1:]
sys.exit(0 if rows[0][0] == "record_id" and len(body) == kept and body == sorted(body, key=lambda r: [f.encode() for f in r]) else 1)
PY
expect "fresh start refused: WORK exists" 2 "exists" bash $L toy "$SCRATCH/w_complete" 4
expect "fresh start refused: output exists" 2 "RESUME=1" bash $L toy "$SCRATCH/w_again" 4
echo x >> README.md
expect "refused: tracked file modified" 2 "tracked files modified" bash $L toy "$SCRATCH/w_dirty" 4
git checkout -q README.md
echo y > config/extra.yaml; git add config/extra.yaml
git -c user.email=t@t -c user.name=t commit -qm "outside the folder"
expect "refused: file outside the folder" 2 "outside" bash $L toy "$SCRATCH/w_outside" 4
git checkout -q --detach "$HEAD"

# 2. an interrupted build, carried on
fresh interrupted
setsid bash $L toy "$SCRATCH/w_int1" 4 "$SCRATCH/cache.json" > "$SCRATCH/int1.log" 2>&1 &
PID=$!
for i in $(seq 1 300); do grep -q '"start"' $OUT.build/attempts.jsonl 2>/dev/null && break; sleep 0.1; done
sleep 1; kill -TERM -- -"$PID" 2>/dev/null; wait "$PID" 2>/dev/null
if [ -s $OUT/timegraft.tre ]; then fail "interrupt landed mid-build (the toy build finished first)"; fi
expect "resume refused: without RESUME" 2 "RESUME=1" bash $L toy "$SCRATCH/w_int2" 4 "$SCRATCH/cache.json"
expect "resume carries on" 0 "^done:" env RESUME=1 bash $L toy "$SCRATCH/w_int3" 4 "$SCRATCH/cache.json"
[ "$(jq_py $OUT/manifest.json '[a["status"] for a in d["run"]["attempts"]]')" = "['interrupted', 'completed']" ] \
  && pass "two attempts in the manifest" || fail "two attempts in the manifest"
grep -q "resume\|records unchanged" "$SCRATCH/w_int3/records.txt" && pass "records kept on resume" || fail "records kept on resume"
cp resources/bold_toy/records.tsv "$SCRATCH/records.bak"
head -5 "$SCRATCH/records.bak" > resources/bold_toy/records.tsv
expect "resume refused: records changed" 2 "differs from the records" env RESUME=1 bash $L toy "$SCRATCH/w_int4" 4 "$SCRATCH/cache.json"
cp "$SCRATCH/records.bak" resources/bold_toy/records.tsv
mv $OUT.build/dropped_records.tsv "$SCRATCH/dropped.bak"
expect "resume refused: list of dropped records missing" 2 "dropped_records.tsv not found" env RESUME=1 bash $L toy "$SCRATCH/w_int6" 4 "$SCRATCH/cache.json"
cp "$SCRATCH/dropped.bak" $OUT.build/dropped_records.tsv; printf 'X1\tU\tG\tArthropoda\tI\n' >> $OUT.build/dropped_records.tsv
expect "resume refused: list of dropped records edited" 2 "differs from the dropped_records" env RESUME=1 bash $L toy "$SCRATCH/w_int7" 4 "$SCRATCH/cache.json"
cp "$SCRATCH/dropped.bak" $OUT.build/dropped_records.tsv
[ "$(jq_py $OUT.build/records.json 'd["counts"]["retained"] + d["counts"]["dropped_not_nucleotides"] == d["counts"]["ingest_kept"] and d["counts"]["dropped_not_nucleotides"] == 1')" = True ] \
  && pass "record counts pinned and adding up" || fail "record counts pinned and adding up"
echo "extra	line" >> resources/bold_toy/bcdm.tsv
expect "resume refused: package changed" 2 "identity changed" env RESUME=1 bash $L toy "$SCRATCH/w_int5" 4 "$SCRATCH/cache.json"
git checkout -q -- . 2>/dev/null

# 2b. a sort that finds the ingest's table broken publishes nothing, and a resume ingests again
fresh sortfault
expect "broken ingest output refused by the sort" 2 "sort refused" env BUILD_TEST_FAULT=sort bash $L toy "$SCRATCH/w_sf1" 4 "$SCRATCH/cache.json"
[ ! -e resources/bold_toy/records.tsv ] && [ ! -e resources/bold_toy/records.tsv.partial ] && [ ! -e $OUT.build/records.json ] \
  && pass "nothing published after a failed sort" || fail "nothing published after a failed sort"
expect "resume after a failed sort ingests again" 0 "^done:" env RESUME=1 bash $L toy "$SCRATCH/w_sf2" 4 "$SCRATCH/cache.json"
[ -s "$SCRATCH/w_sf2/ingest.txt" ] && [ -s $OUT.build/records.json ] && pass "records published by the resumed ingest" || fail "records published by the resumed ingest"

# 3. an interrupted ingest: identity recorded, records partial and not yet confirmed
fresh ingest

expect "resume refused: no first attempt" 2 "identity.json is missing" env RESUME=1 bash $L toy "$SCRATCH/w_ing0" 4 "$SCRATCH/cache.json"
DRYRUN=1 bash $L toy "$SCRATCH/w_ing1" 4 "$SCRATCH/cache.json" > /dev/null 2>&1
rm $OUT.build/records.json; echo "record_id	unit_id" > resources/bold_toy/records.tsv
expect "interrupted ingest redone on resume" 0 "^done:" env RESUME=1 bash $L toy "$SCRATCH/w_ing2" 4 "$SCRATCH/cache.json"
[ "$(wc -l < resources/bold_toy/records.tsv)" -gt 2 ] && pass "records complete after redone ingest" || fail "records complete after redone ingest"

cd "$REPO"
for w in complete interrupted sortfault ingest; do git worktree remove --force "$SCRATCH/$w" 2>/dev/null; done
exit $FAIL
