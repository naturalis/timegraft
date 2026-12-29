#!/usr/bin/env bash
# The example of the diversity measures on the Iberian run (#65). From the root of a checkout, with R and its package
# ape on the path:
#   bash data/iberia/diversity-example/run.sh OUTDIR OUT CONFIG...
# OUTDIR is the output folder of an Iberian run with a tree set, and is only read. OUT must not exist. CONFIG are the
# files that the run was built with, in their order.
set -euo pipefail
[ $# -ge 3 ] || { echo "usage: run.sh OUTDIR OUT CONFIG..." >&2; exit 2; }
run=$1; out=$2; shift 2
here=data/iberia/diversity-example
records=${RECORDS:-data/iberia/records.tsv.gz}
[ ! -e "$out" ] || { echo "$out exists" >&2; exit 2; }
Rscript -e 'library(ape)'
mkdir -p "$out"
export PYTHONPATH="$PWD/src"
# shellcheck disable=SC2086
python "$here/make_samples.py" "$records" "$out/samples.tsv" ${SAMPLE_OPTIONS:-}
# Faith's PD, MPD, UniFrac and PhyloSor, with the trees of the samples' BINs
python -m timegraft.sample_pd "$run" --configfile "$@" --table "$out/samples.tsv" --trees --out "$out/diversity"
# VPD, Rao's D and Dnn on the same trees
Rscript examples/sample_diversity.R "$out/diversity"
python "$here/summary.py" "$out/diversity" "$run/units/representatives.tsv" > "$out/summary.tsv"
echo "$out/summary.tsv"
