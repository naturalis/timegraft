#!/usr/bin/env bash
# Run run204.sh end to end on a toy case, in a few minutes and without network or Open Tree files: every step,
# the guards, a resumed run and a failing build. The builds are toy_backbone.py (the real date_topology on a
# toy tree with a fake TimeTree); the comparison is the real compare_204.py. Needs a clean checkout.
#
#     bash toy_check.sh [SCRATCH]
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
T=${1:-$(mktemp -d)}
rm -rf "$T"; mkdir -p "$T/units" "$T/otol/opentree16.1" "$T/otol/ott3.7.3" "$T/out"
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
echo '{}' > "$T/empty.json"
export REF_UNITS=$T/units START_CACHES=$T/empty.json BACKBONE=$R/toy_backbone.py OUT=$T/out SEEDS="1 2 3"
expect_fail() {  # expect_fail MESSAGE COMMAND...
  local msg=$1; shift
  if "$@" > "$T/fail.log" 2>&1; then echo "toy: expected a failure: $msg" >&2; exit 1; fi
  grep -q "$msg" "$T/fail.log" || { echo "toy: wrong failure, wanted '$msg':" >&2; cat "$T/fail.log" >&2; exit 1; }
  echo "ok: refused ($msg)"
}
expect_fail "usage" bash "$R/run204.sh" "$T/w"
expect_fail "missing" bash "$R/run204.sh" "$T/w" "$T/nootol"
# a build that fails stops the run, and the run resumes where it stopped
BACKBONE=/bin/false expect_fail "an online build failed" bash "$R/run204.sh" "$T/w0" "$T/otol" 2
rm -rf "$T/w0/exp"
bash "$R/run204.sh" "$T/w0" "$T/otol" 2 > "$T/run.log" 2>&1 || { cat "$T/run.log"; exit 1; }
echo "ok: full run"
expect_fail "exists" bash "$R/run204.sh" "$T/w0" "$T/otol" 2
# every build is there, the noise builds ran offline from the merged cache, and the tables have every mode
n=$(find "$T/w0/exp" -name backbone.tre | wc -l)
[ "$n" -eq $((10 * (4 + 5) + 4 * 4)) ] || { echo "toy: $n builds" >&2; exit 1; }
grep -q "bound_corr" "$T/out/modes.tsv" && grep -q "clade_bound_corr_t0.2" "$T/out/tolerance/modes.tsv"
[ "$(wc -l < "$T/out/seeds.tsv")" -eq 4 ]
grep -q "correspondence" "$T/out/modes.tsv"
python -c "import json,sys; d=json.load(open(sys.argv[1])); assert sum(k.startswith('mrca:') for k in d) > 10" "$T/w0/cache204.json"
gzip -t "$T/w0/cache204.json.gz"
grep -q "^revision " "$T/out/manifest.txt" && grep -q "^finished " "$T/out/manifest.txt"
# a noise build that asks TimeTree anything fails, so the offline builds were served by the merged cache
if cat "$T"/w0/exp/*/n*/stdout.log | grep -q "offline build asked"; then echo "toy: a noise build went online" >&2; exit 1; fi
echo "ok: $n builds, tables and merged cache; scratch in $T"
cut -f1-6 "$T/out/modes.tsv"
