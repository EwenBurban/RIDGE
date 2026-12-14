#!/usr/bin/env bash
# Run the whole RIDGE chain on the mini dataset ("test" mode sizes, plus the
# posterior, barrier detection and plot steps), with a given Snakemake profile.
#
# Usage: run_mini.sh <work_dir> <containers.yaml> <profile dir> [snakemake options...]
#   <containers.yaml>: `containers:` entry with the python and r images
# Check the results with: python3 tests/compare_reference.py <work_dir>
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
work_dir=$(realpath -m "$1")
containers=$(realpath "$2")
profile=$(realpath "$3")
shift 3
snakemake="${SNAKEMAKE:-$repo/.venv/bin/snakemake}"

mkdir -p "$work_dir"
cp "$repo"/tests/data/mini/{mini.vcf.gz,popfile.csv,contig_data.txt,config.yaml} "$work_dir"/

targets=""
for t in genome_segmentation.txt ABCstat_locus.txt prior_bound_suggestion.txt ABCstat_global.txt \
         gof_prior.txt posterior.txt model_weight.txt gof_posterior.txt Pbarrier.txt \
         barrier_proportion_and_ratio.txt QC_plot/QC_prior_density.pdf QC_plot/QC_prior_acp.pdf \
         QC_plot/QC_posterior_density.pdf QC_plot/QC_posterior_acp.pdf visual_posterior.pdf \
         visual_model_weight.pdf; do
    targets="$targets $work_dir/$t"
done

# shellcheck disable=SC2086
"$snakemake" $targets \
    --snakefile "$repo/src/ridge/workflow/Snakefile" \
    --profile "$profile" \
    --directory "$work_dir" \
    --configfile "$work_dir/config.yaml" "$containers" \
    --apptainer-args="--cleanenv --bind $repo/src/ridge/workflow/scripts" \
    "$@" \
    --config mode=test
