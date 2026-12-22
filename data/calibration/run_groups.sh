#!/usr/bin/env bash
# The #145 re-check of #83 (Gate 1 metric 3) on the calibration groups, on the bare-metal node.
# From the repository root, in the conda environment of environment.yml, with network access to TimeTree,
# OpenTree and ChecklistBank (the backbone stage queries them; the caches are per group):
#
#   bash data/calibration/run_groups.sh /path/to/BOLD_Public.30-Oct-2026.parquet [CORES] [GROUPS]
#
# GROUPS is a comma-separated subset of data/calibration/groups.tsv (default: all six). cand49 (23 beetle
# families) is by far the largest: run it last, or leave it out if the others take long.
# Per group: the COI-5P records of its whole clade (groups.tsv, column taxon), a run at the frozen defaults
# with the Iberian rooting (config/iberia.yaml without its records, crown table or output) and, where TimeTree
# has no age for the root of the group's backbone, the ingroup crown of the group's reference tree as root age
# (root_age.py), and then
#   backbone_coverage.py  (held-out TimeTree ages, 40 halves x 40 replicates, the adopted #145 settings)
#   crown_shape.py        (where TimeTree's genus crowns fall between barcode age and stem cap)
# SPLITS and REPLICATES (environment, default 40 each) set the size of the coverage check; smaller only to test.
# Results land in data/calibration/results/spreads/<group>/: commit that folder.
# For a rerun on other settings or code (Gate 1 metric 3 on the final settings, #147), set both SPREADS and RUNS
# (environment) to new folders, e.g. SPREADS=data/calibration/results/spreads_gate1 RUNS=results/calibration_gate1.
# Setting only one of them is refused. In such a fresh run:
#   - a group whose result folder already holds results, or whose run or input folder exists, is refused, so that
#     no earlier result (in particular an earlier backbone_coverage.tsv.gz, which is otherwise kept) is taken for
#     a new one;
#   - each group's records are extracted again from PACKAGE with the current code, into RUNS/inputs/<group>/
#     (the extracts in resources/calibration/<group>/ were made with older code: until #210 the records kept per
#     BIN were the first 50 by record id, not the best 50), and SPREADS/<group>/inputs.txt records the package
#     (path, size, SHA-256), the cap, the filter and the extract's line count and SHA-256;
#   - the TimeTree/OpenTree caches in resources/calibration/<group>/ are reused (answers, not inputs).
set -euo pipefail
PACKAGE="$1"
CORES="${2:-96}"
GROUPS_WANTED="${3:-}"
# GNU time for wall time and peak memory, where it is installed
TIMER=(); [ -x /usr/bin/time ] && TIMER=(/usr/bin/time -v -o)
for tool in mafft vsearch snakemake; do command -v "$tool" > /dev/null || { echo "missing: $tool"; exit 1; }; done
python -c "import scipy, duckdb" || { echo "missing: scipy or duckdb (conda install -n timegraft -c conda-forge scipy duckdb)"; exit 1; }
# the loop reads groups.tsv on descriptor 3, so that no command inside it can swallow the remaining groups
# from standard input; a group that fails is reported and the next one is run
DEFAULT_SPREADS=data/calibration/results/spreads; DEFAULT_RUNS=results/calibration
SPREADS="${SPREADS:-$DEFAULT_SPREADS}"
RUNS="${RUNS:-$DEFAULT_RUNS}"
fresh=0
if [ "$SPREADS" != "$DEFAULT_SPREADS" ] || [ "$RUNS" != "$DEFAULT_RUNS" ]; then
    if [ "$SPREADS" = "$DEFAULT_SPREADS" ] || [ "$RUNS" = "$DEFAULT_RUNS" ]; then
        echo "set both SPREADS and RUNS to new folders, not one of them"; exit 1
    fi
    fresh=1
    [ -f "$PACKAGE" ] || { echo "missing: $PACKAGE"; exit 1; }
    package_sha=$(sha256sum "$PACKAGE" | cut -d" " -f1)
fi
MAX_PER_UNIT=50
failed=""
while IFS=$'\t' read -r id cls clade taxon note <&3; do
    if [ -n "$GROUPS_WANTED" ] && [[ ",$GROUPS_WANTED," != *",$id,"* ]]; then continue; fi
    res="$SPREADS/$id"
    if [ "$fresh" = 1 ] && [ -n "$(ls -A "$res" 2> /dev/null)" ]; then
        echo "$id: $res already holds results; give new SPREADS and RUNS folders"; failed="$failed $id"; continue
    fi
    if [ "$fresh" = 1 ] && { [ -e "$RUNS/$id" ] || [ -e "$RUNS/inputs/$id" ]; }; then
        echo "$id: $RUNS/$id or $RUNS/inputs/$id exists; give new SPREADS and RUNS folders"; failed="$failed $id"; continue
    fi
    mkdir -p "resources/calibration/$id" "$res"
    if [ "$fresh" = 1 ]; then
        # always extracted again, with the current code, beside the run (see the top)
        records="$RUNS/inputs/$id/records.tsv"
        PYTHONPATH=src python -m timegraft.bcdm "$PACKAGE" "$records" --taxon "$taxon" --max-per-unit "$MAX_PER_UNIT" \
            < /dev/null | tee "$res/extract.txt"
        { echo "package: $(realpath "$PACKAGE")"; echo "package_bytes: $(stat -c %s "$PACKAGE")";
          echo "package_sha256: $package_sha"; echo "max_per_unit: $MAX_PER_UNIT"; echo "taxon: $taxon";
          echo "records: $records"; echo "records_lines: $(wc -l < "$records")";
          echo "records_sha256: $(sha256sum "$records" | cut -d" " -f1)"; } > "$res/inputs.txt"
    else
        records="resources/calibration/$id/records.tsv"
        # (re-)extract unless an earlier extraction kept a plausible number of records
        if [ ! -f "$records" ] || [ "$(wc -l < "$records")" -lt 100 ]; then
            PYTHONPATH=src python -m timegraft.bcdm "$PACKAGE" "$records" --taxon "$taxon" --max-per-unit "$MAX_PER_UNIT" \
                < /dev/null | tee "$res/extract.txt"
        fi
    fi
    if [ "$(wc -l < "$records")" -lt 100 ]; then
        echo "$id: fewer than 100 records with filter $taxon; check BOLD's names in groups.tsv"; failed="$failed $id"; continue
    fi
    runyaml="$res/run.yaml"
    cat > "$runyaml" <<YAML
records: $records
outdir: $RUNS/$id
crown_ages:
samples:
asvs:
asv_table:
validation:
  reference_tree:
backbone_build:
  enabled: true
  source: static
  synthesis: opentree16.1
  taxonomy: ott3.7.3
  context: Metazoa
  cache: resources/calibration/$id/api_cache.json
  root_age: $(python data/calibration/root_age.py "$id" 2> /dev/null)
YAML
    { echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "commit: $(git rev-parse HEAD)"; } > "$res/run.txt"
    echo "$id: running the pipeline (log in $res/snakemake.txt)"
    timer=(); [ ${#TIMER[@]} -gt 0 ] && timer=("${TIMER[@]}" "$res/time.txt")
    if ! "${timer[@]}" snakemake --cores "$CORES" --configfile config/config.yaml config/iberia.yaml \
            "$runyaml" -- "$RUNS/$id/provenance.tsv" \
            < /dev/null > "$res/snakemake.txt" 2>&1; then
        echo "$id: the pipeline failed; see the end of $res/snakemake.txt"; failed="$failed $id"; continue
    fi
    echo "$id: #145 checks"
    if [ ! -s "$res/backbone_coverage.tsv.gz" ]; then
        if ! FACTORS="1.75,1" PYTHONPATH=src python data/iberia/consistency/calibration/backbone_coverage.py \
                "$RUNS/$id/backbone" "$res/backbone_coverage.tsv" "${SPLITS:-40}" "${REPLICATES:-40}" "$CORES" final < /dev/null; then
            echo "$id: backbone_coverage.py failed"; failed="$failed $id"; continue
        fi
        gzip -f "$res/backbone_coverage.tsv"
    fi
    if ! PYTHONPATH=src python data/iberia/consistency/calibration/crown_shape.py \
            "$RUNS/$id/provenance.tsv" < /dev/null > "$res/crown_shape.txt"; then
        rm -f "$res/crown_shape.txt"; echo "$id: crown_shape.py failed"; failed="$failed $id"; continue
    fi
    echo "$id: done"
done 3< <(tail -n +2 data/calibration/groups.tsv)
if [ -n "$failed" ]; then echo "failed:$failed"; exit 1; fi
echo "all groups done"
