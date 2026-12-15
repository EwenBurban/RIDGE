#!/usr/bin/env bash
# Run the whole RIDGE chain on the mini dataset with `ridge run` ("test" mode
# sizes, plus the posterior, barrier detection and plot steps).
#
# Usage: run_mini.sh <work_dir> [ridge run options...]
#   e.g. run_mini.sh /tmp/mini --profile local -j 6
# The images must be installed (ridge install, or $RIDGE_IMAGE_DIR).
# Check the results with: python3 tests/compare_reference.py <work_dir>
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
work_dir=$(realpath -m "$1")
shift
ridge="${RIDGE:-$repo/.venv/bin/ridge}"

mkdir -p "$work_dir"
cp "$repo"/tests/data/mini/{popfile.csv,contig_data.txt,config.yaml} "$work_dir"/
# The VCF stays outside the work directory, behind a link, as users often do
ln -sfn "$repo/tests/data/mini/mini.vcf.gz" "$work_dir/mini.vcf.gz"

targets=()
for t in genome_segmentation.txt ABCstat_locus.txt prior_bound_suggestion.txt ABCstat_global.txt \
         gof_prior.txt posterior.txt model_weight.txt gof_posterior.txt Pbarrier.txt \
         barrier_proportion_and_ratio.txt QC_plot/QC_prior_density.pdf QC_plot/QC_prior_acp.pdf \
         QC_plot/QC_posterior_density.pdf QC_plot/QC_posterior_acp.pdf visual_posterior.pdf \
         visual_model_weight.pdf; do
    targets+=("$work_dir/$t")
done

"$ridge" run "$work_dir/config.yaml" --mode test "$@" -- "${targets[@]}"
