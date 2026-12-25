#!/usr/bin/env bash
# The first full BOLD COI build (#152), fail closed. From the root of a clean worktree at the build commit (the
# tag gate-1 plus only this folder), in the conda environment timegraft (see README.md):
#
#   bash data/builds/bold-coi-1/run_build.sh toy  WORK CORES
#   bash data/builds/bold-coi-1/run_build.sh bold WORK CORES PACKAGE.parquet CACHE.json OTOL_DIR
#
# toy:  every step below on the toy data (a BCDM table made from tests/data/toy/records.tsv, 5 replicates).
# bold: the build: the records cut from the BOLD package (COI-5P, at most ten records per BIN, as the Iberian
#       records Gate 1 judged), the point tree and the tree set of 100 replicates at the frozen settings
#       (config/config.yaml, config/iberia.yaml, bold.yaml), timed as a whole (monitor.py) and per job.
# Then, for both: the genus report (every genus built or listed with its reason; genera_report.py) and the
# provenance manifest (manifest.py), in WORK and in the output folder.
#
# WORK must not exist: it gets the logs, the exit status of every step (status.tsv), inputs.tsv, tools.txt,
# run.json, genera.tsv and manifest.json. CACHE is the TimeTree and ChecklistBank cache the build starts from;
# it is copied to resources/api_cache.json (never written back) and its checksum and size recorded. OTOL_DIR
# holds the OToL release files already downloaded (opentree16.1, ott3.7.3); it is linked as resources/otol. The output
# folder must not exist either, unless RESUME=1 is set: then the records and cache already in resources/ are
# kept and Snakemake carries on where the earlier attempt stopped (a new WORK each time). With DRYRUN=1 the
# script stops after a dry run of Snakemake (snakemake -n, in WORK/dryrun.txt): the preflight on the node.
set -euo pipefail
MODE=${1:?toy or bold}; WORK=${2:?WORK}; CORES=${3:?CORES}; PACKAGE=${4:-}; CACHE=${5:-}; OTOL=${6:-}
HERE=data/builds/bold-coi-1
TAG=gate-1
RESUME=${RESUME:-0}
DRYRUN=${DRYRUN:-0}
case "$MODE" in
  toy)  BASE=(config/config.yaml "$HERE/toy.yaml"); RECORDS=resources/bold_toy/records.tsv
        PACKAGE=resources/bold_toy/bcdm.tsv ;;
  bold) BASE=(config/config.yaml config/iberia.yaml "$HERE/bold.yaml"); RECORDS=resources/bold/records.tsv
        if [ -z "$PACKAGE" ] || [ ! -s "$PACKAGE" ]; then echo "bold needs PACKAGE, the BOLD data package"; exit 2; fi
        if [ -z "$CACHE" ] || [ ! -s "$CACHE" ]; then echo "bold needs CACHE, a non-empty cache file"; exit 2; fi
        if [ -z "$OTOL" ] || [ ! -d "$OTOL/opentree16.1" ] || [ ! -d "$OTOL/ott3.7.3" ]; then
          echo "bold needs OTOL_DIR, holding opentree16.1/ and ott3.7.3/"; exit 2; fi ;;
  *) echo "MODE is toy or bold"; exit 2 ;;
esac
if [ ! -f "$HERE/run_build.sh" ]; then echo "run from the repository root"; exit 2; fi
if [ -e "$WORK" ]; then echo "refusing: $WORK exists (use a fresh folder)"; exit 2; fi
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then echo "refusing: tracked files modified"; git status --short; exit 2; fi
TAG_COMMIT=$(git rev-list -n 1 "$TAG" 2>/dev/null) || { echo "refusing: tag $TAG not found (git fetch origin tag $TAG)"; exit 2; }
if ! git merge-base --is-ancestor "$TAG_COMMIT" HEAD; then echo "refusing: HEAD does not descend from $TAG"; exit 2; fi
OTHER=$(git diff --name-only "$TAG_COMMIT" HEAD | grep -v "^$HERE/" || true)
if [ -n "$OTHER" ]; then echo "refusing: files outside $HERE changed since $TAG:"; echo "$OTHER"; exit 2; fi
OUT=$(python -c "import sys, yaml; print(yaml.safe_load(open(sys.argv[1]))['outdir'])" "${BASE[-1]}")
if [ -e "$OUT" ] && [ "$RESUME" != 1 ]; then echo "refusing: $OUT exists (RESUME=1 to carry on with it)"; exit 2; fi
for tool in snakemake mafft vsearch; do if ! command -v "$tool" > /dev/null; then echo "missing: $tool"; exit 2; fi; done
command -v iqtree3 > /dev/null || command -v iqtree2 > /dev/null || { echo "missing: IQ-TREE"; exit 2; }

mkdir -p "$WORK"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
printf 'step\texit\tstarted\tended\n' > "$WORK/status.tsv"
step() {  # step NAME CMD...: run CMD with output to WORK/NAME.txt, record its exit status, stop if it failed
  local name=$1; shift; local start rc
  start=$(date -Iseconds); echo "$(date '+%H:%M') $name"
  set +e; "$@" > "$WORK/$name.txt" 2>&1; rc=$?; set -e
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$start" "$(date -Iseconds)" >> "$WORK/status.tsv"
  tail -3 "$WORK/$name.txt"
  if [ "$rc" -ne 0 ]; then echo "STOP: $name failed (exit $rc), see $WORK/$name.txt"; exit 1; fi
}

# 1. the records
mkdir -p "$(dirname "$RECORDS")"
if [ "$MODE" = toy ] && [ ! -s "$PACKAGE" ]; then  # a BCDM table from the toy records, so the ingest is exercised
  python - tests/data/toy/records.tsv "$PACKAGE" <<'EOF'
import csv, sys
src, dst = sys.argv[1:]
head = ["processid", "bin_uri", "phylum", "class", "order", "family", "subfamily", "genus", "species",
        "country/ocean", "marker_code", "nuc"]
with open(src, newline="") as fh, open(dst, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(head)
    for r in csv.DictReader(fh, delimiter="\t"):
        w.writerow([r["record_id"], r["unit_id"], r.get("phylum") or "None", r.get("class") or "None",
                    r.get("order") or "None", r.get("family") or "None", "None", r.get("genus") or "None",
                    "None", "None", "COI-5P", r["sequence"]])
EOF
fi
if [ "$RESUME" = 1 ] && [ -s "$RECORDS" ]; then
  echo "resume: keeping $RECORDS" | tee "$WORK/ingest.txt"
else
  step ingest env PYTHONPATH=src python -m timegraft.bcdm "$PACKAGE" "$RECORDS" --marker COI-5P --max-per-unit 10
fi

# 2. the OToL files and the cache the build starts from
if [ "$MODE" = bold ]; then
  if [ ! -e resources/otol ]; then ln -s "$(cd "$OTOL" && pwd)" resources/otol; fi
  if [ "$(cd resources/otol && pwd -P)" != "$(cd "$OTOL" && pwd -P)" ]; then echo "refusing: resources/otol is not $OTOL"; exit 2; fi
  if [ "$RESUME" = 1 ] && [ -s resources/api_cache.json ]; then
    echo "resume: keeping resources/api_cache.json"
  else
    if [ -e resources/api_cache.json ]; then echo "refusing: resources/api_cache.json exists (fresh worktree, or RESUME=1)"; exit 2; fi
    cp "$CACHE" resources/api_cache.json
  fi
fi
python - "${CACHE:-}" resources/api_cache.json "$RESUME" > "$WORK/start_cache.json" <<'EOF'
import hashlib, json, sys
from pathlib import Path
source, used, resume = sys.argv[1:]
def facts(p):
    p = Path(p)
    if not p.is_file():
        return {"path": str(p), "sha256": None, "entries": None}
    data = p.read_bytes()
    try:
        entries = len(json.loads(data))
    except ValueError:
        entries = "unreadable"
    return {"path": str(p), "sha256": hashlib.sha256(data).hexdigest(), "entries": entries}
json.dump({"source": facts(source) if source else None, "used": facts(used), "resumed": resume == "1"},
          sys.stdout, indent=2)
EOF

# 3. what the run reads and runs with
{
  printf 'role\tpath\tsha256\n'
  printf 'host\t%s\t\n' "$(hostname)"
  for pair in "bold_package:$PACKAGE" "records:$RECORDS"; do
    f=${pair#*:}; printf '%s\t%s\t%s\n' "${pair%%:*}" "$f" "$(sha256sum "$f" | cut -d' ' -f1)"
  done
} > "$WORK/inputs.tsv"
{
  echo "date: $(date -Iseconds)"; echo "mode: $MODE"; echo "cores: $CORES"; echo "commit: $(git rev-parse HEAD)"
  { mafft --version 2>&1 || true; } | head -1; { vsearch --version 2>&1 || true; } | head -1
  snakemake --version || echo "snakemake --version failed"
  (iqtree3 --version 2>/dev/null || iqtree2 --version 2>/dev/null || echo "no IQ-TREE") | head -1
} > "$WORK/tools.txt"
conda list --export > "$WORK/conda_env.txt" 2>/dev/null || pip freeze > "$WORK/conda_env.txt"

# 4. the build: point tree, placements and every replicate tree
R=$(python -c "import sys, yaml; print(yaml.safe_load(open(sys.argv[1]))['replicates']['n'])" "${BASE[-1]}")
TREES=$(for r in $(seq 1 "$R"); do printf '%s/replicates/trees/%03d.tre ' "$OUT" "$r"; done)
if [ "$DRYRUN" = 1 ]; then
  step dryrun snakemake -n --cores "$CORES" --configfile "${BASE[@]}" -- all $TREES
  echo "dry run only: $WORK/dryrun.txt"; cat "$WORK/status.tsv"; exit 0
fi
step build python data/iberia/consistency/benchmark/monitor.py "$WORK/run.json" \
    snakemake --cores "$CORES" --rerun-incomplete --configfile "${BASE[@]}" -- all $TREES
missing=0
for t in "$OUT/timegraft.tre" $TREES; do if [ ! -s "$t" ]; then echo "missing or empty: $t"; missing=1; fi; done
if [ "$missing" -ne 0 ]; then echo "STOP: the build left trees missing"; exit 1; fi

# 5. every genus built or listed with its reason, and the manifest
step genera python "$HERE/genera_report.py" "$RECORDS" "$OUT" "$WORK/genera.tsv"
step manifest_json sh -c "python '$HERE/manifest.py' '$WORK' '$OUT' ${BASE[*]} > '$WORK/manifest.json'"
cp "$WORK/genera.tsv" "$WORK/manifest.json" "$OUT/"
echo "done: $OUT (manifest $OUT/manifest.json, genera $OUT/genera.tsv)"
cat "$WORK/status.tsv"
