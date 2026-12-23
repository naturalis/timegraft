#!/usr/bin/env bash
# The Gate 1 tree-set runs and checks (#147), fail closed. From the root of a clean worktree at the run commit,
# in the conda environment timegraft (see RUNBOOK.md):
#
#   bash data/gates/gate-1/runs/run_gate1.sh toy    WORK CORES
#   bash data/gates/gate-1/runs/run_gate1.sh iberia WORK CORES CACHE
#
# toy:    step 0, the three toy tree sets (runs/toy_*.yaml, 5 replicates) and every check on them.
# iberia: metrics 8 and 7 (full test suite, constants check), then the three Iberian tree sets
#         (runs/treeset_{a,b,off}.yaml, R = 100) one after another, then the checks of 2a, 2b, 2c (i) to (iii).
# WORK must not exist; it gets the logs, the exit status of every step (status.tsv), and provenance.txt (commit,
# dirty state, effective configuration, environment, input and cache checksums). CACHE is the TimeTree and
# ChecklistBank cache the Iberian runs start from; it is copied to resources/api_cache.json and its checksum
# recorded. The output folders of the runs must not exist either: nothing is resumed or judged from an
# earlier attempt. A failed run stops the script; a failed check is a result and is recorded, and the script
# exits 1 at the end if any check failed.
set -euo pipefail
MODE=${1:?toy or iberia}; WORK=${2:?WORK}; CORES=${3:?CORES}; CACHE=${4:-}
RUNS=data/gates/gate-1/runs
case "$MODE" in
  toy)    BASE=(config/config.yaml); SETS=(toy_a toy_b toy_off); R=5; SAMPLES=tests/data/toy/asv_table.tsv ;;
  iberia) BASE=(config/config.yaml config/iberia.yaml); SETS=(treeset_a treeset_b treeset_off); R=100
          SAMPLES=resources/compute/samples.tsv
          if [ -z "$CACHE" ] || [ ! -s "$CACHE" ]; then echo "iberia needs CACHE, a non-empty cache file"; exit 2; fi ;;
  *) echo "MODE is toy or iberia"; exit 2 ;;
esac
if [ -e "$WORK" ]; then echo "refusing: $WORK exists (use a fresh folder)"; exit 2; fi
if [ ! -f "$RUNS/run_gate1.sh" ]; then echo "run from the repository root"; exit 2; fi
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then echo "refusing: tracked files modified"; git status --short; exit 2; fi
outdir() { python -c "import sys, yaml; print(yaml.safe_load(open(sys.argv[1]))['outdir'])" "$RUNS/$1.yaml"; }
for s in "${SETS[@]}"; do o=$(outdir "$s"); if [ -e "$o" ]; then echo "refusing: $o exists"; exit 2; fi; done
for tool in snakemake mafft vsearch; do if ! command -v "$tool" > /dev/null; then echo "missing: $tool"; exit 2; fi; done
mkdir -p "$WORK"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
printf 'step\texit\tstarted\tended\n' > "$WORK/status.tsv"
FAILED=0
step() {  # step NAME must|check CMD...: run CMD with output to WORK/NAME.txt, record its exit status
  local name=$1 kind=$2; shift 2; local start rc
  start=$(date -Iseconds); echo "$(date '+%H:%M') $name"
  set +e; "$@" > "$WORK/$name.txt" 2>&1; rc=$?; set -e
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$start" "$(date -Iseconds)" >> "$WORK/status.tsv"
  tail -3 "$WORK/$name.txt"
  if [ "$rc" -ne 0 ]; then
    if [ "$kind" = must ]; then echo "STOP: $name failed (exit $rc), see $WORK/$name.txt"; exit 1; fi
    FAILED=1
  fi
}

if [ "$MODE" = iberia ]; then
  mkdir -p resources/iberia resources/compute
  if [ ! -s resources/iberia/records.tsv ]; then gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv; fi
  if [ ! -s "$SAMPLES" ]; then python data/compute/samples.py resources/iberia/records.tsv "$SAMPLES"; fi
  cp "$CACHE" resources/api_cache.json
fi
{
  echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "mode: $MODE"; echo "cores: $CORES"
  echo "commit: $(git rev-parse HEAD)"; echo "dirty (tracked): $(git status --porcelain --untracked-files=no | wc -l)"
  if [ -n "$CACHE" ]; then echo "cache source: $CACHE"; fi
  for f in resources/api_cache.json resources/iberia/records.tsv "$SAMPLES" resources/otol/*/* ; do
    if [ -f "$f" ]; then echo "sha256 $(sha256sum "$f" | cut -d' ' -f1) $f"; fi
  done
  { mafft --version 2>&1 || true; } | head -1; { vsearch --version 2>&1 || true; } | head -1
  snakemake --version || echo "snakemake --version failed"
  (iqtree3 --version 2>/dev/null || iqtree2 --version 2>/dev/null || echo "no IQ-TREE") | head -1
} > "$WORK/provenance.txt"
conda list --export > "$WORK/conda_env.txt" 2>/dev/null || pip freeze > "$WORK/conda_env.txt"
for s in "${SETS[@]}"; do   # the effective configuration of each run, as Snakemake merges it
  python - "${BASE[@]}" "$RUNS/$s.yaml" > "$WORK/config_$s.yaml" <<'EOF'
import sys, yaml
def merge(a, b):
    for k, v in b.items():
        a[k] = merge(dict(a.get(k) or {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a
cfg = {}
for name in sys.argv[1:]:
    cfg = merge(cfg, yaml.safe_load(open(name)) or {})
yaml.safe_dump(cfg, sys.stdout, sort_keys=True)
EOF
done

if [ "$MODE" = iberia ]; then
  step metric_8_tests must python -m pytest -q tests
  step metric_7_constants must env PYTHONPATH=src python -m timegraft.constants --check
fi
for s in "${SETS[@]}"; do
  o=$(outdir "$s")
  TREES=$(for r in $(seq 1 $R); do printf '%s/replicates/trees/%03d.tre ' "$o" "$r"; done)
  step "run_$s" must python data/iberia/consistency/benchmark/monitor.py "$WORK/run_$s.json" \
      snakemake --cores "$CORES" --configfile "${BASE[@]}" "$RUNS/$s.yaml" -- all $TREES
done
A=$(outdir "${SETS[0]}"); B=$(outdir "${SETS[1]}"); OFF=$(outdir "${SETS[2]}")
SHARDS=$(python -c "import sys, yaml; print(yaml.safe_load(open(sys.argv[1]))['n_shards'])" "$WORK/config_${SETS[0]}.yaml")
step metric_2a check python "$RUNS/compare_treesets.py" produced "$A" --replicates $R --shards "$SHARDS"
step metric_2b check python "$RUNS/compare_treesets.py" same "$A" "$B" --replicates $R --shards "$SHARDS"
step metric_2c_i check python "$RUNS/compare_treesets.py" off "$OFF" --replicates $R --shards "$SHARDS" --samples "$SAMPLES"
if [ "$MODE" = iberia ]; then
  step metric_2c_ii check python "$RUNS/crown_centre_gate.py" "$A/provenance.tsv" 4000
fi
if [ -f "$A/backbone/backbone.tre" ]; then
  step metric_2c_iii check python "$RUNS/centre_backbone.py" "$A" --replicates $R
else
  echo "no built backbone in $A: 2c (iii) not checked" | tee "$WORK/metric_2c_iii.txt"
  if [ "$MODE" = iberia ]; then FAILED=1; fi
fi
echo "status: $WORK/status.tsv"; cat "$WORK/status.tsv"
exit $FAILED
