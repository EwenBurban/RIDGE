#!/usr/bin/env bash
# Run the RIDGE V1.0 pipeline (Snakemake 7 + raw singularity calls) on the mini
# dataset, in "test" mode, without the plots (R_visual.sif is not needed).
#
# Usage: make_reference.sh <RIDGE V1.0 checkout> <work_dir> [jobs]
set -euo pipefail

ridge_dir=$(realpath "$1")
work_dir=$(realpath -m "$2")
jobs=${3:-8}
data_dir=$(cd "$(dirname "$0")/../data/mini" && pwd)

mkdir -p "$work_dir"
cp "$data_dir"/mini.vcf.gz "$data_dir"/popfile.csv "$data_dir"/contig_data.txt "$work_dir"/
sed -e "s#__WORK_DIR__#${work_dir}#" -e "s#__CONTAINER_DIR__#${ridge_dir}/container#" \
    "$data_dir/config_v1.0.yaml" > "$work_dir/config.yaml"

# Targets come first: --config takes every following word as a key=value pair.
snakemake \
    "$work_dir/genome_segmentation.txt" "$work_dir/ABCstat_locus.txt" \
    "$work_dir/prior_bound_suggestion.txt" "$work_dir/ABCstat_global.txt" \
    "$work_dir/gof_prior.txt" \
    --snakefile "$ridge_dir/core/RIDGE_pipeline.py" --directory "$work_dir" \
    -p -j "$jobs" --latency-wait 60 \
    --configfile "$work_dir/config.yaml" --config binpath="$ridge_dir" mode=test
