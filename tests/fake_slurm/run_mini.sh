#!/usr/bin/env bash
# Run the mini dataset through the RIDGE slurm profile, with the fake SLURM
# commands of this directory: every step goes through sbatch, then srun.
# The sbatch options of each job are written in <work_dir>/.fake_slurm/sbatch_calls.tsv.
#
# Usage: run_mini.sh <work_dir> <containers.yaml> [snakemake options...]
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work_dir=$(realpath -m "$1")
containers=$2
shift 2

export FAKE_SLURM_DIR="$work_dir/.fake_slurm"
export PATH="$repo/tests/fake_slurm/bin:$PATH"

# The RIDGE slurm profile, with an account, two partitions and limits suited to a workstation
"$repo/.venv/bin/python" "$repo/tests/derive_profile.py" \
    "$repo/src/ridge/profiles/slurm" "$work_dir/.profile_slurm" '
jobs: 6
max-threads: 4
slurm-init-seconds-before-status-checks: 5
default-resources: {slurm_account: ridge_test, slurm_partition: fast}
set-resources:
  estimation_posterior_and_model_weight: {slurm_partition: long}
  barrier_detection_current: {slurm_partition: long}
'

"$repo/tests/run_mini.sh" "$work_dir" "$containers" "$work_dir/.profile_slurm" "$@"
