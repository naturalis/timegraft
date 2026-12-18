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
# with the Iberian rooting (config/iberia.yaml without its records, crown table or output), and then
#   backbone_coverage.py  (held-out TimeTree ages, 40 halves x 40 replicates, the adopted #145 settings)
#   crown_shape.py        (where TimeTree's genus crowns fall between barcode age and stem cap)
# Results land in data/calibration/results/spreads/<group>/: commit that folder.
set -euo pipefail
PACKAGE="$1"
CORES="${2:-96}"
GROUPS_WANTED="${3:-}"
for tool in mafft vsearch snakemake; do command -v "$tool" > /dev/null || { echo "missing: $tool"; exit 1; }; done
tail -n +2 data/calibration/groups.tsv | while IFS=$'\t' read -r id cls clade taxon note; do
    if [ -n "$GROUPS_WANTED" ] && [[ ",$GROUPS_WANTED," != *",$id,"* ]]; then continue; fi
    res="data/calibration/results/spreads/$id"
    mkdir -p "resources/calibration/$id" "$res"
    records="resources/calibration/$id/records.tsv"
    [ -f "$records" ] || PYTHONPATH=src python -m timegraft.bcdm "$PACKAGE" "$records" --taxon "$taxon" --max-per-unit 50 \
        | tee "$res/extract.txt"
    cat > "resources/calibration/$id/run.yaml" <<YAML
records: $records
outdir: results/calibration/$id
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
YAML
    { echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "commit: $(git rev-parse HEAD)"; } > "$res/run.txt"
    /usr/bin/time -v snakemake --cores "$CORES" --configfile config/config.yaml config/iberia.yaml \
        "resources/calibration/$id/run.yaml" -- "results/calibration/$id/provenance.tsv" 2> "$res/time.txt"
    FACTORS="1.75,1" PYTHONPATH=src python data/iberia/consistency/calibration/backbone_coverage.py \
        "results/calibration/$id/backbone" "$res/backbone_coverage.tsv" 40 40 "$CORES" final
    gzip -f "$res/backbone_coverage.tsv"
    PYTHONPATH=src python data/iberia/consistency/calibration/crown_shape.py "results/calibration/$id/provenance.tsv" \
        > "$res/crown_shape.txt"
done
