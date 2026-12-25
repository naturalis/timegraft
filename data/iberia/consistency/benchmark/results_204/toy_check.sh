#!/usr/bin/env bash
# Run run204.sh end to end on a toy case, in a few minutes, without network or Open Tree files (#204 review):
#
# - the guards: no arguments, missing Open Tree files, a WORK that is not empty, uncommitted code, a WORK made
#   with other settings;
# - a passing TimeTree error in the first acquisition, which leaves the evidence incomplete: the replay from the
#   frozen cache misses it (cache-only), the sample is acquired again, and the run goes on;
# - a scored build interrupted after writing backbone.tre: the run stops, and a second run with the same WORK
#   makes that build again and leaves the finished ones alone;
# - the arms share their evidence (check_arms.py), and the tables have every mode;
# - close_204.sh: the audit, the tables again, the replays and the regression, and a changed value caught;
# - PREFLIGHT=1.
#
# The builds are toy_backbone.py (the real date_topology on a toy tree, with a fake TimeTree that honours
# TIMEGRAFT_CACHE_ONLY as webapi does); the comparison is the real compare_204.py. Needs a clean checkout.
#
#     bash toy_check.sh [SCRATCH]      SCRATCH must not exist or be empty (default: a new temporary folder)
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
T=${1:-$(mktemp -d)}
mkdir -p "$T"
[ -z "$(ls -A "$T")" ] || { echo "toy: $T is not empty" >&2; exit 1; }
mkdir -p "$T/units" "$T/otol/opentree16.1" "$T/otol/ott3.7.3" "$T/out" "$T/marks"
for f in opentree16.1/labelled_supertree.tre opentree16.1/annotations.json ott3.7.3/taxonomy.tsv; do echo x > "$T/otol/$f"; done
python - "$T/units" <<'PY'
import csv, sys
out = sys.argv[1]
for name, cols in (("representatives.tsv", ["genus", "unit"]), ("filtered.tsv", ["genus", "unit"]),
                   ("screened.tsv", ["genus", "unit", "best_other_genus"])):
    with open(f"{out}/{name}", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for i in range(64):
            w.writerow([f"G{i}", f"u{i}", f"G{(i + 1) % 64}"][:len(cols)])
PY
echo '{"toy:start": "from the start cache"}' > "$T/empty.json"
export UNITS_FROM=$T/units START_CACHES=$T/empty.json BACKBONE=$R/toy_backbone.py SEEDS="1 2" NOISE="1 2"
fail() { echo "toy: $*" >&2; exit 1; }
expect_fail() {  # expect_fail MESSAGE COMMAND...
  local msg=$1; shift
  if "$@" > "$T/fail.log" 2>&1; then fail "expected a failure: $msg"; fi
  grep -q -- "$msg" "$T/fail.log" || { cat "$T/fail.log" >&2; fail "wrong failure, wanted '$msg'"; }
  echo "ok: refused ($msg)"
}
run() { bash "$R/run204.sh" "$@"; }

expect_fail "usage" run
expect_fail "missing" run "$T/w" "$T/nootol"
mkdir -p "$T/busy" && echo x > "$T/busy/x"
expect_fail "not empty" run "$T/busy" "$T/otol" 2
# uncommitted code: a clone of this checkout with a tracked file changed
git clone -q --shared "$(git -C "$R" rev-parse --show-toplevel)" "$T/dirty"
echo "# changed" >> "$T/dirty/README.md"
REPO=$T/dirty expect_fail "uncommitted" run "$T/wd" "$T/otol" 2

# a full run: a passing error in the first acquisition, and a scored build interrupted after backbone.tre
W=$T/w
export OUT=$T/out
TOY_FAIL_ONCE=$T/marks TOY_CRASH=$T/marks/crashed TOY_CRASH_AT=exp/clade_bound/s1 \
  expect_fail "a scored build failed" run "$W" "$T/otol" 2
[ -s "$T/marks/failed" ] || fail "the passing error was never raised"
grep -q "round 2: acquiring" "$T/fail.log" || fail "the incomplete sample was not acquired again"
grep -q "frozen cache lacks evidence" "$T/fail.log" || fail "the replay did not notice the missing evidence"
echo "ok: a passing error was caught by the cache-only replay and acquired again"
[ -s "$W/exp/clade_bound/s1/backbone.tre" ] && [ ! -e "$W/exp/clade_bound/s1/DONE" ] || fail "no interrupted build"
done_before=$(find "$W/exp" -name DONE | wc -l)
stamp=$(stat -c %Y "$W/exp/report/clean/DONE")
expect_fail "another revision or with other settings" env SEEDS="1 2 3" bash "$R/run204.sh" "$W" "$T/otol" 2
sleep 1
TOY_CRASH=$T/marks/crashed TOY_CRASH_AT=exp/clade_bound/s1 run "$W" "$T/otol" 2 > "$T/run.log" 2>&1 \
  || { cat "$T/run.log"; fail "the resumed run failed"; }
grep -q "resuming" "$T/run.log" || fail "not resumed"
[ -s "$W/exp/clade_bound/s1/DONE" ] || fail "the interrupted build was not made again"
[ "$(stat -c %Y "$W/exp/report/clean/DONE")" = "$stamp" ] || fail "a finished build was made again"
echo "ok: resumed; the interrupted build made again, $done_before finished ones kept"

# every build, the arms' evidence, the frozen cache, the tables
n=$(find "$W/exp" -name DONE | wc -l)
[ "$n" -eq $((14 * 3 + 10 * 2)) ] || fail "$n scored builds, expected $((14 * 3 + 10 * 2))"
grep -q "check_arms: 62 builds checked, 0 differ" "$W/logs/check_arms.log" || fail "check_arms: $(cat "$W/logs/check_arms.log")"
(cd "$W/frozen" && sha256sum -c --quiet DONE) || fail "frozen cache changed"
# the acquisition started from the start caches (in new shells too)
python -c "import json,sys; assert json.load(open(sys.argv[1]))['toy:start']" "$W/frozen/cache.json" \
  || fail "the frozen cache lacks the start cache"
[ ! -w "$W/frozen/cache.json" ] || [ "$(id -u)" = 0 ] || fail "frozen cache writable"
grep -q "clade_bound_corr" "$OUT/modes.tsv" && grep -q "^verdict" "$OUT/modes.tsv" || fail "modes.tsv incomplete"
grep -q "clade_bound_corr_t0.2" "$OUT/tolerance/modes.tsv" || fail "tolerance table incomplete"
[ "$(wc -l < "$OUT/seeds.tsv")" -eq 3 ] || fail "seeds.tsv"
grep -q "^frozen cache sha256" "$OUT/manifest.txt" && grep -q "^revision" "$OUT/manifest.txt" || fail "manifest"
echo "ok: $n scored builds share their evidence; tables, verdicts and manifest written"
grep -E "^(verdict|5c half|5d half|flag differs|bounds: settled|common subset)" "$OUT/modes.tsv" | cut -f1-5

# the close-out (close_204.sh): audit, tables again, replays, regression (here against a clone of this checkout)
git clone -q --shared "$(git -C "$R" rev-parse --show-toplevel)" "$T/base"
bash "$R/close_204.sh" "$W" "$T/otol" "$T/base" "$T/close" > "$T/close.log" 2>&1 || { cat "$T/close.log"; fail "close-out failed"; }
grep -q "^FAIL" "$T/close/audit/integrity.txt" && fail "audit: $(grep FAIL "$T/close/audit/integrity.txt")"
grep -q "^ok   1 builds: 62 of 62" "$T/close/audit/integrity.txt" || fail "audit builds: $(head -3 "$T/close/audit/integrity.txt")"
grep -q "^ok   4 arms: 57 builds compared" "$T/close/audit/integrity.txt" || fail "audit arms: $(grep ' 4 ' "$T/close/audit/integrity.txt")"
[ "$(grep -c "identical: yes" "$T/close/replay.txt")" -eq 4 ] || fail "replay: $(cat "$T/close/replay.txt")"
grep -q "topology identical: yes" "$T/close/regression.txt" && grep -q "ages identical: \([0-9]*\) of \1" "$T/close/regression.txt" \
  || fail "regression: $(cat "$T/close/regression.txt")"
grep -q "full precision" "$T/close/modes.tsv" && [ -s "$T/close/audit/outcomes.tsv" ] && [ -s "$T/close/audit/bounds.tsv" ] \
  && [ -s "$T/close/audit/correspondence.tsv" ] || fail "close-out tables incomplete"
grep "^verdict" "$T/close/modes.tsv" | grep -q "not eligible" && fail "complete modes called not eligible"
grep "^verdict" "$T/close/tolerance/modes.tsv" | grep -q "not eligible" || fail "tolerance arms without noise builds called eligible"
cut -f2 "$T/close/seeds.tsv" | tail -1 | grep -q "\.[0-9]\{6\}$" || fail "seeds.tsv without six digits"
echo "ok: close-out (audit, tables, 4 replays, regression)"
expect_fail "not empty" bash "$R/close_204.sh" "$W" "$T/otol" "$T/base" "$T/close"
# a changed evidence value in one noise build: the audit must notice
cp -a "$W" "$T/w2"
python - "$T/w2/exp/reject/n1/node_ages.tsv" <<'PY'
import csv, sys
p = sys.argv[1]
rows = list(csv.DictReader(open(p), delimiter="\t"))
r = next(r for r in rows if r["timetree_age"])
r["timetree_age"] = str(float(r["timetree_age"]) * 1.01)
with open(p, "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
PY
expect_fail "an integrity check failed" bash "$R/close_204.sh" "$T/w2" "$T/otol" "$T/base" "$T/close2"
grep -q "^FAIL 1 builds: 61 of 62" "$T/close2/audit/integrity.txt" && grep -q "^FAIL 4 arms.*reject/n1" "$T/close2/audit/integrity.txt" \
  || fail "audit missed the change: $(cat "$T/close2/audit/integrity.txt")"
echo "ok: the audit caught a changed evidence value"

# the preflight
unset OUT
PREFLIGHT=1 SEEDS= NOISE= run "$T/pre" "$T/otol" 2 > "$T/pre.log" 2>&1 || { cat "$T/pre.log"; fail "preflight failed"; }
[ "$(find "$T/pre/exp" -name DONE | wc -l)" -eq $((3 * 2 + 3 * 1)) ] || fail "preflight builds"
[ -s "$T/pre/tables/modes.tsv" ] || fail "preflight tables"
echo "ok: preflight (3 modes, clean and s1, one noise build each)"
echo "toy check passed; scratch in $T"
