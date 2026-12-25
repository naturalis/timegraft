#!/usr/bin/env bash
# The measurement run of #150, as one job on the bare-metal node. From the repository root, in the conda
# environment of environment.yml (MAFFT, IQ-TREE, VSEARCH, ITSx on the path):
#
#   bash data/compute/run_node.sh [CORES] [BOLD_PACKAGE.parquet]
#
# 1. the Iberian reference data at the defaults Gate 1 is to freeze, with a tree set of 100 replicates, every
#    replicate tree assembled and the diversity of the samples of Gate 1 on each, timed as a whole (wall time
#    and peak memory) and per job;
# 2. with a BOLD package given, the BINs per genus of all of BOLD, for the extrapolation;
#    and the alignment and tree of the largest genera of BOLD (about 500, 1,000, 2,000 and 5,000 BINs, and the
#    largest), timed one by one, since the Iberian genera stop at about 1,000 sequences;
# 3. the analysis: cost per route and genus size, per 10,000 BINs, and for a BOLD release on this node.
# Everything lands in results/compute/ and data/compute/results/; commit the latter.
set -euo pipefail
CORES="${1:-96}"
PACKAGE="${2:-}"
mkdir -p resources/iberia data/compute/results
[ -f resources/iberia/records.tsv ] || gunzip -c data/iberia/records.tsv.gz > resources/iberia/records.tsv
# samples of the PD designs of Gate 1, so the run includes the tree set's diversity step (placements replayed)
mkdir -p resources/compute
[ -f resources/compute/samples.tsv ] || python data/compute/samples.py resources/iberia/records.tsv resources/compute/samples.tsv
# the TimeTree and ChecklistBank answers of the reference run, so the run does not wait on either service
[ -f resources/api_cache.json ] || cp data/iberia/timetree_cache.json resources/api_cache.json
for tool in mafft vsearch snakemake; do command -v "$tool" > /dev/null || { echo "missing: $tool"; exit 1; }; done
command -v iqtree3 > /dev/null || command -v iqtree2 > /dev/null || { echo "missing: IQ-TREE"; exit 1; }
{ echo "date: $(date -Iseconds)"; echo "host: $(hostname)"; echo "cores: $CORES"; nproc; free -g | head -2;
  echo "commit: $(git rev-parse HEAD)"; mafft --version 2>&1 | head -1; (iqtree3 --version 2>/dev/null || iqtree2 --version) | head -1;
  vsearch --version 2>&1 | head -1; snakemake --version; } > data/compute/results/machine.txt
# the point tree and every replicate tree assembled, as a release would hold them
TREES=$(for r in $(seq 1 100); do printf 'results/compute/replicates/trees/%03d.tre ' "$r"; done)
python data/iberia/consistency/benchmark/monitor.py data/compute/results/run.json \
    snakemake --cores "$CORES" --configfile config/config.yaml config/iberia.yaml data/compute/node.yaml -- all $TREES
if [ -n "$PACKAGE" ]; then
    python data/compute/genus_sizes.py "$PACKAGE" data/compute/results/bold_genus_sizes.tsv
    PYTHONPATH=src python data/compute/large_genera.py "$PACKAGE" data/compute/results/bold_genus_sizes.tsv \
        data/compute/results/large_genera.tsv --max --timeout 86400
fi
PYTHONPATH=src python data/compute/analyse.py results/compute data/compute/results \
    --cores "$CORES" --run-json data/compute/results/run.json \
    ${PACKAGE:+--genus-sizes data/compute/results/bold_genus_sizes.tsv --large data/compute/results/large_genera.tsv}
