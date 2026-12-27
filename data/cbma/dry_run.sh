#!/usr/bin/env bash
# Dry run of the CBMA case study on made-up data (#185): converts, checks and builds, checks the trees (#265), and
# measures criterion 2.
# It tries the path the real data will take, onto a finished tree set, and says nothing about them.
# From the repository root:
#   bash data/cbma/dry_run.sh WORK [CORES]
# WORK must not exist. The data are the five ASVs of the toy data set at five positions along a stream, on the toy tree
# with a tree set of three replicates. Needs snakemake and vsearch; asks no web service.
set -euo pipefail
work=${1:?usage: dry_run.sh WORK [CORES]}
cores=${2:-2}
[ ! -e "$work" ] || { echo "$work exists" >&2; exit 2; }
mkdir -p "$work"
work=$(cd "$work" && pwd)
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
python data/cbma/make_dry_run.py "$work"
python -m timegraft.case_study convert "$work/feature_table.tsv" --fasta tests/data/toy/asvs.fasta --drop taxonomy \
    --out "$work/case"
mv "$work/samples.tsv" "$work/case/"
python -m timegraft.case_study check "$work/case" --design cbma
cat > "$work/overlay.yaml" <<EOF
outdir: $work/run
replicates:
  n: 3
  seed: 1
  sources: {backbone_polytomies: true, genus_crowns: true, genus_roots: true, genus_rate: true, placement_stems: true}
EOF
snakemake --cores "$cores" --quiet rules --configfile config/config.yaml "$work/overlay.yaml"
python -m timegraft.acceptance "$work/run" --configfile config/config.yaml "$work/overlay.yaml" --out "$work/tree_checks.tsv"
python -m timegraft.sample_pd "$work/run" --configfile config/config.yaml "$work/overlay.yaml" --out "$work/diversity" \
    --asvs "$work/case/asvs.fasta" --asv-table "$work/case/asv_table.tsv" --trees --threads "$cores" --modes
python -m timegraft.case_study share "$work/case" "$work/diversity"
python -m timegraft.case_study positions "$work/case" "$work/diversity"
echo "diversity with intervals: $work/diversity/diversity.tsv"
