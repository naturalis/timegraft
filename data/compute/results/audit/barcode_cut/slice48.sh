#!/usr/bin/env bash
# #221 on the genera of the #150 slice whose alignments were longer than 860 columns (slice_genera.txt, 48),
# before and after, on srv-0002. From the root of a checkout of the branch of #221, in the conda environment:
#
#   bash data/compute/results/audit/barcode_cut/slice48.sh SLICE_RUN WORK [CORES]
#
# SLICE_RUN is the #210 slice rerun (results/slice210: its backbone/ and units/). WORK must not exist. Two
# worktrees, WORK/base at origin/epic-130-sequence-handling and WORK/after at origin/issue-221-folmer-cut, run the
# harness (downstream.py) on those genera with the slice's settings (config/iberia.yaml, data/compute/node.yaml,
# data/compute/slice210.yaml), each with its own new memo; compare.py writes WORK/compare.tsv and a summary.
set -euo pipefail
SLICE="$(cd "$1" && pwd)"; WORK="$2"; CORES="${3:-96}"
H=data/compute/results/audit/barcode_cut
[ -e "$WORK" ] && { echo "$WORK exists: give a new folder"; exit 1; }
for f in backbone/backbone.tre units/screened_representatives.tsv; do
    [ -s "$SLICE/$f" ] || { echo "missing: $SLICE/$f"; exit 1; }
done
for b in epic-130-sequence-handling issue-221-folmer-cut; do git fetch -q origin "+refs/heads/$b:refs/remotes/origin/$b"; done
mkdir -p "$WORK"; WORK="$(cd "$WORK" && pwd)"
git worktree add --detach "$WORK/base" origin/epic-130-sequence-handling
git worktree add --detach "$WORK/after" origin/issue-221-folmer-cut
cp "${GENERA:-$H/slice_genera.txt}" "$WORK/genera.txt"  # GENERA: for the sandbox test only
{ echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "slice: $SLICE";
  echo "base: $(git -C "$WORK/base" rev-parse HEAD)"; echo "after: $(git -C "$WORK/after" rev-parse HEAD)"; } > "$WORK/run.txt"
# one math-library thread per shard process, as under Snakemake (#226)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for arm in base after; do
    echo "$(date '+%H:%M') $arm (log: $WORK/$arm.log)"
    (cd "$WORK/$arm" && PYTHONPATH=data/iberia/consistency/benchmark python data/iberia/consistency/benchmark/downstream.py \
        --repo . --backbone "$SLICE/backbone" --units "$SLICE/units" --genera "$WORK/genera.txt" \
        --base config/iberia.yaml --overlay data/compute/node.yaml --overlay data/compute/slice210.yaml \
        --out "$WORK/out_$arm" --memo "$WORK/memo_$arm" --jobs "$CORES" --threads "$CORES" \
        < /dev/null > "$WORK/$arm.log" 2>&1) || { echo "$arm failed; see $WORK/$arm.log"; exit 1; }
done
python "$H/compare.py" "$WORK/out_base" "$WORK/out_after" "$WORK/genera.txt" "$WORK/compare.tsv" | tee "$WORK/summary.txt"
