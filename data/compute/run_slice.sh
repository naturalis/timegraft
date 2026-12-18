#!/usr/bin/env bash
# The scaling slice of #150, after the node run (run_node.sh). From the repository root, in the conda environment
# of environment.yml, on the node that made the node run (its results/compute and .snakemake/metadata are needed):
#
#   bash data/compute/run_slice.sh [CORES] BOLD_PACKAGE.parquet [TARGET_UNITS]
#
# 1. whole genera of BOLD drawn at random up to TARGET_UNITS BINs (default 200,000; slice_genera.py), their
#    records cut from the package as the Iberian ones were (at most ten per BIN), and samples of Gate 1's PD
#    designs drawn from them;
# 2. the point tree, placement and a tree set of 20 replicates with its diversity, at the node run's settings,
#    timed as a whole (monitor.py) and per job (Snakemake), with the peak memory per kind of job
#    (script_memory.py);
# 3. the exponents of placement, screening and the tree set's diversity from the node run and the slice
#    (slice_scaling.py), and the release predicted again with them (analyse.py --scaling), once as the
#    workflow stands and once with treeset_diversity sharded by replicate (#152).
# The backbone of the slice queries TimeTree and ChecklistBank for the genera the reference run did not have
# (politely, a few at a time, and cached in resources/api_cache.json, where the release build will find them);
# that time is not used in the scaling.
# Everything lands in results/slice/ and data/compute/results/slice/; commit the latter.
set -euo pipefail
CORES="${1:-96}"
PACKAGE="${2:?usage: run_slice.sh [CORES] BOLD_PACKAGE.parquet [TARGET_UNITS]}"
TARGET="${3:-200000}"
OUT=data/compute/results/slice
REPS=$(python -c "import yaml; print(yaml.safe_load(open('data/compute/slice.yaml'))['replicates']['n'])")
[ -d results/compute ] && [ -f results/compute/provenance.tsv ] || { echo "the node run (results/compute) is needed"; exit 1; }
mkdir -p resources/slice "$OUT"
[ -f data/compute/results/bold_genus_sizes.tsv ] || python data/compute/genus_sizes.py "$PACKAGE" data/compute/results/bold_genus_sizes.tsv
python data/compute/slice_genera.py data/compute/results/bold_genus_sizes.tsv "$OUT/genera.txt" --target "$TARGET"
[ -f resources/slice/records.tsv ] || PYTHONPATH=src python -m timegraft.bcdm "$PACKAGE" resources/slice/records.tsv \
    --taxon "genus=@$OUT/genera.txt" --max-per-unit 10
[ -f resources/slice/samples.tsv ] || python data/compute/samples.py resources/slice/records.tsv resources/slice/samples.tsv
[ -f resources/api_cache.json ] || cp data/iberia/timetree_cache.json resources/api_cache.json
{ echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "cores: $CORES"; nproc; free -g | head -2;
  echo "commit: $(git rev-parse HEAD)"; echo "target units: $TARGET"; echo "replicates: $REPS"; } > "$OUT/machine.txt"
TREES=$(for r in $(seq 1 "$REPS"); do printf 'results/slice/replicates/trees/%03d.tre ' "$r"; done)
python data/iberia/consistency/benchmark/monitor.py "$OUT/run.json" \
    python data/compute/script_memory.py "$OUT/memory.tsv" \
    snakemake --cores "$CORES" --configfile config/config.yaml config/iberia.yaml data/compute/node.yaml \
    data/compute/slice.yaml -- all $TREES
PYTHONPATH=src python data/compute/slice_scaling.py results/compute results/slice "$OUT/memory.tsv" \
    data/compute/results/bold_genus_sizes.tsv "$OUT" --ref-replicates 100 --slice-replicates "$REPS"
for variant in as-is sharded; do
    PYTHONPATH=src python data/compute/analyse.py results/compute "$OUT/$variant" --cores "$CORES" \
        --run-json data/compute/results/run.json --genus-sizes data/compute/results/bold_genus_sizes.tsv \
        --large data/compute/results/large_genera.tsv --scaling "$OUT/scaling.tsv" \
        $([ "$variant" = sharded ] && echo --sharded treeset_diversity)
done
