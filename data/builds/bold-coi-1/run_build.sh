#!/usr/bin/env bash
# The first full BOLD COI build (#152), fail closed. From the root of a clean worktree at the build commit (the
# tag gate-1 plus only this folder), in the conda environment timegraft (see README.md):
#
#   bash data/builds/bold-coi-1/run_build.sh toy  WORK CORES [CACHE.json]
#   bash data/builds/bold-coi-1/run_build.sh bold WORK CORES PACKAGE.parquet CACHE.json OTOL_DIR CACHE_SHA256
#
# toy:  every step below on the toy data (a BCDM table made from tests/data/toy/records.tsv, 5 replicates).
# bold: the build: the records cut from the BOLD package (COI-5P, animal phyla only (animal_phyla.txt), at
#       most ten records per BIN, as the Iberian records Gate 1 judged; records whose sequence is not nucleotide
#       codes left out and listed in OUT.build/dropped_records.tsv), the point tree and the tree set of 100 replicates at the frozen settings
#       (config/config.yaml, config/iberia.yaml, bold.yaml), timed as a whole (monitor.py) and per job.
# The tree set is kept as its parts (replicate backbones and genus tables), from which any replicate is
# assembled on demand; one replicate (001) is assembled at the end, alone and timed, to measure that cost.
# Then: the genus report (every genus built or listed with its reason; genera_report.py) and the provenance
# manifest (manifest.py), in WORK and in the output folder.
#
# A build has a state folder next to its output (OUT.build/) that outlives each attempt: identity.json (commit,
# package, source cache, OToL files and overlays, with checksums), records.json (the checksum of the complete
# record table), cache_start.json.gz (the cache the build started from), attempts.jsonl (every attempt: start
# and end, its WORK, the cache at each moment, its exit status and run time and memory) and, once complete,
# cache_end.json.gz. RESUME=1 carries on an interrupted build with a new WORK: it checks that the identity and
# the records are those of the first attempt and refuses otherwise. DRYRUN=1 stops after `snakemake -n`.
#
# CACHE is the TimeTree and ChecklistBank cache the build starts from, copied to resources/api_cache.json and
# never written back; for bold its full SHA-256 must be given and match. OTOL_DIR holds the OToL release files
# (opentree16.1/, ott3.7.3/), linked as resources/otol. WORK must not exist.
set -euo pipefail
MODE=${1:?toy or bold}; WORK=${2:?WORK}; CORES=${3:?CORES}
HERE=data/builds/bold-coi-1
TAG=gate-1
RESUME=${RESUME:-0}
DRYRUN=${DRYRUN:-0}
case "$MODE" in
  toy)  BASE=(config/config.yaml "$HERE/toy.yaml"); RECORDS=resources/bold_toy/records.tsv
        PACKAGE=resources/bold_toy/bcdm.tsv; CACHE=${4:-}; OTOL=; CACHE_SHA= ;;
  bold) BASE=(config/config.yaml config/iberia.yaml "$HERE/bold.yaml"); RECORDS=resources/bold/records.tsv
        PACKAGE=${4:-}; CACHE=${5:-}; OTOL=${6:-}; CACHE_SHA=${7:-}
        if [ -z "$PACKAGE" ] || [ ! -s "$PACKAGE" ]; then echo "bold needs PACKAGE, the BOLD data package"; exit 2; fi
        if [ -z "$CACHE" ] || [ ! -s "$CACHE" ]; then echo "bold needs CACHE, a non-empty cache file"; exit 2; fi
        if [ -z "$OTOL" ] || [ ! -d "$OTOL/opentree16.1" ] || [ ! -d "$OTOL/ott3.7.3" ]; then
          echo "bold needs OTOL_DIR, holding opentree16.1/ and ott3.7.3/"; exit 2; fi
        if ! [[ "$CACHE_SHA" =~ ^[0-9a-f]{64}$ ]]; then echo "bold needs CACHE_SHA256, the full checksum of CACHE"; exit 2; fi ;;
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
STATE="$OUT.build"
if [ "$RESUME" = 1 ]; then
  if [ ! -f "$STATE/identity.json" ]; then echo "refusing: RESUME=1 but $STATE/identity.json is missing (no first attempt)"; exit 2; fi
else
  for d in "$OUT" "$STATE"; do if [ -e "$d" ]; then echo "refusing: $d exists (RESUME=1 to carry on with it)"; exit 2; fi; done
fi
for tool in snakemake mafft vsearch; do if ! command -v "$tool" > /dev/null; then echo "missing: $tool"; exit 2; fi; done
command -v iqtree3 > /dev/null || command -v iqtree2 > /dev/null || { echo "missing: IQ-TREE"; exit 2; }
BS="python $HERE/build_state.py"

mkdir -p "$WORK"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
printf 'step\texit\tstarted\tended\n' > "$WORK/status.tsv"
step() {  # step NAME CMD...: run CMD with output to WORK/NAME.txt, record its exit status, stop if it failed
          # (exit 2 where a check of build_state.py or genera_report.py refused, 1 otherwise)
  local name=$1; shift; local start rc
  start=$(date -Iseconds); echo "$(date '+%H:%M') $name"
  set +e; "$@" > "$WORK/$name.txt" 2>&1; rc=$?; set -e
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$start" "$(date -Iseconds)" >> "$WORK/status.tsv"
  tail -3 "$WORK/$name.txt"
  if [ "$rc" -eq 2 ] && [ "${name}" != ingest ]; then echo "STOP: $name refused, see $WORK/$name.txt"; exit 2; fi
  if [ "$rc" -ne 0 ]; then echo "STOP: $name failed (exit $rc), see $WORK/$name.txt"; exit 1; fi
}

# 1. the identity of the build: recorded at the first attempt, checked at every later one
if [ -n "$CACHE" ]; then step source_cache $BS check-cache "$CACHE" "$CACHE_SHA"; fi
if [ "$MODE" = bold ]; then
  if [ ! -e resources/otol ]; then mkdir -p resources; ln -s "$(cd "$OTOL" && pwd)" resources/otol; fi
  if [ "$(cd resources/otol && pwd -P)" != "$(cd "$OTOL" && pwd -P)" ]; then echo "refusing: resources/otol is not $OTOL"; exit 2; fi
fi
mkdir -p "$(dirname "$RECORDS")"
if [ "$MODE" = toy ] && [ ! -s "$PACKAGE" ]; then  # a BCDM table from the toy records, so the ingest is exercised
  python - tests/data/toy/records.tsv "$PACKAGE.tmp" <<'EOF'
import csv, sys
src, dst = sys.argv[1:]
head = ["processid", "bin_uri", "phylum", "class", "order", "family", "subfamily", "genus", "species",
        "country/ocean", "marker_code", "nuc"]
with open(src, newline="") as fh, open(dst, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(head)
    for r in csv.DictReader(fh, delimiter="\t"):
        w.writerow([r["record_id"], r["unit_id"], r.get("phylum") or "Arthropoda", r.get("class") or "None",
                    r.get("order") or "None", r.get("family") or "None", "None", r.get("genus") or "None",
                    "None", "None", "COI-5P", r["sequence"]])
        last = r
    # one record of a red alga, which the phylum filter leaves out, and one with a letter that is not a
    # nucleotide code, which the sort leaves out (both seen in the BOLD build of 25 December 2026)
    w.writerow(["ALGA1", "BOLD:ALG0001", "Rhodophyta", "Florideophyceae", "Corallinales", "Corallinaceae",
                "None", "Corallina", "None", "None", "COI-5P", last["sequence"]])
    w.writerow(["BADI1", last["unit_id"], "Arthropoda", "None", "None", last.get("family") or "None", "None",
                last.get("genus") or "None", "None", "None", "COI-5P", "I" + last["sequence"][1:]])
EOF
  mv "$PACKAGE.tmp" "$PACKAGE"
fi
step identity $BS identity "$STATE" "$PACKAGE" "$CACHE" "$OTOL" "${BASE[@]}"

# 2. the records: written to a temporary file, sorted, and published only when both are complete
if [ "$RESUME" = 1 ] && [ -f "$STATE/records.json" ]; then
  step records $BS records "$STATE" "$RECORDS" "$STATE/dropped_records.tsv"
else
  rm -f "$RECORDS" "$RECORDS.partial" "$RECORDS.unsorted"
  step ingest env PYTHONPATH=src python -m timegraft.bcdm "$PACKAGE" "$RECORDS.unsorted" --marker COI-5P --max-per-unit 10 \
      --taxon "phylum=@$HERE/animal_phyla.txt"
  # the ingest writes the records in no fixed order (DuckDB on a parquet package), so the same package gives
  # differently ordered tables from run to run; sorted by their fields (bytewise), the table is the same each
  # time. The sort reads logical records, checks the header, the fields of each and their number against the
  # ingest's kept count, and writes the sorted table only if all of that holds.
  KEPT=$(grep -o 'kept=[0-9]*' "$WORK/ingest.txt" | head -n 1 | cut -d= -f2)
  if [ -z "$KEPT" ]; then echo "STOP: no kept= count in $WORK/ingest.txt"; exit 1; fi
  if [ "${BUILD_TEST_FAULT:-}" = sort ]; then printf 'broken\n' >> "$RECORDS.unsorted"; fi  # test_launcher.sh only
  step sort $BS sort-records "$RECORDS.unsorted" "$RECORDS.partial" "$KEPT" "$STATE/dropped_records.tsv"
  rm -f "$RECORDS.unsorted"
  mv "$RECORDS.partial" "$RECORDS"
  step records $BS records "$STATE" "$RECORDS" "$STATE/dropped_records.tsv" "$KEPT"
fi

# 3. the cache: copied at the first attempt; at a later one, the build's own copy, which must still parse
if [ -n "$CACHE" ]; then
  if [ "$RESUME" = 1 ] && [ -f "$STATE/attempts.jsonl" ]; then
    step cache_now $BS check-cache resources/api_cache.json
  else
    if [ "$RESUME" != 1 ] && [ -e resources/api_cache.json ]; then echo "refusing: resources/api_cache.json exists (use a fresh worktree)"; exit 2; fi
    cp "$CACHE" resources/api_cache.json
    step cache_now $BS check-cache resources/api_cache.json "$CACHE_SHA"
  fi
fi
{
  echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "mode: $MODE"; echo "cores: $CORES"; echo "commit: $(git rev-parse HEAD)"
  { mafft --version 2>&1 || true; } | head -1; { vsearch --version 2>&1 || true; } | head -1
  snakemake --version || echo "snakemake --version failed"
  (iqtree3 --version 2>/dev/null || iqtree2 --version 2>/dev/null || echo "no IQ-TREE") | head -1
} > "$WORK/tools.txt"
conda list --export > "$WORK/conda_env.txt" 2>/dev/null || pip freeze > "$WORK/conda_env.txt"

if [ "$DRYRUN" = 1 ]; then
  step dryrun snakemake -n --cores "$CORES" --configfile "${BASE[@]}" -- all
  echo "dry run only: $WORK/dryrun.txt"; cat "$WORK/status.tsv"; exit 0
fi

# 4. the build: point tree, placements and the tree set's parts; each attempt is logged in the state folder
$BS attempt "$STATE" "$WORK" start
set +e
python data/iberia/consistency/benchmark/monitor.py "$WORK/run.json" \
    snakemake --cores "$CORES" --rerun-incomplete --configfile "${BASE[@]}" -- all > "$WORK/build.txt" 2>&1
rc=$?
set -e
printf 'build\t%s\t\t%s\n' "$rc" "$(date -Iseconds)" >> "$WORK/status.tsv"
$BS attempt "$STATE" "$WORK" end "$rc"
tail -3 "$WORK/build.txt"
if [ "$rc" -ne 0 ]; then echo "STOP: build failed (exit $rc), see $WORK/build.txt; carry on with RESUME=1 and a new WORK"; exit 1; fi
if [ ! -s "$OUT/timegraft.tre" ]; then echo "STOP: $OUT/timegraft.tre missing or empty"; exit 1; fi

# 5. one replicate assembled from the parts, alone, to measure what assembling on demand costs
#    (kept in the state folder; a later attempt that finds the tree and its measurement keeps both)
if [ -s "$OUT/replicates/trees/001.tre" ] && [ -s "$STATE/assemble_001.json" ]; then
  echo "replicate 001 already assembled; measurement kept in $STATE/assemble_001.json"
else
  rm -f "$OUT/replicates/trees/001.tre"
  step assemble_001 python data/iberia/consistency/benchmark/monitor.py "$WORK/assemble_001.json" \
      snakemake --cores 1 --configfile "${BASE[@]}" -- "$OUT/replicates/trees/001.tre"
  if [ ! -s "$OUT/replicates/trees/001.tre" ]; then echo "STOP: replicate 001 not assembled"; exit 1; fi
  cp "$WORK/assemble_001.json" "$STATE/assemble_001.json"
fi

# 6. every genus built or listed with its reason, the final cache, and the manifest
step genera python "$HERE/genera_report.py" "$RECORDS" "$OUT" "$WORK/genera.tsv"
if [ -f resources/api_cache.json ]; then gzip -c resources/api_cache.json > "$STATE/cache_end.json.gz"; fi
step manifest_json sh -c "python '$HERE/manifest.py' '$WORK' '$OUT' '$STATE' ${BASE[*]} > '$WORK/manifest.json'"
cp "$WORK/genera.tsv" "$WORK/genera.txt" "$WORK/manifest.json" "$OUT/"
echo "done: $OUT (manifest $OUT/manifest.json, genera $OUT/genera.tsv)"
cat "$WORK/status.tsv"
