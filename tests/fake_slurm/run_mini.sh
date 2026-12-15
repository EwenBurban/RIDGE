#!/usr/bin/env bash
# Run the mini dataset through the slurm profile of RIDGE, with the fake SLURM
# commands of this directory, on a machine without SLURM. The main process is
# submitted as a job too (ridge run --submit).
#
# Usage: tests/fake_slurm/run_mini.sh <work_dir>
# The images must be installed in $RIDGE_IMAGE_DIR.
# The sbatch calls are in <work_dir>/.fake_slurm/sbatch_calls.tsv
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work_dir=$(realpath -m "$1")
ridge="$repo/.venv/bin/ridge"

export FAKE_SLURM_DIR="$work_dir/.fake_slurm"
export PATH="$repo/tests/fake_slurm/bin:$PATH"
export XDG_CONFIG_HOME="$work_dir/.config"  # not the settings of the user
profile="$XDG_CONFIG_HOME/ridge/profiles/slurm"

"$ridge" cluster-setup --yes --long-partition long
# Sizes for a workstation: 6 jobs at a time, 4 CPUs each
"$repo/.venv/bin/python" "$repo/tests/derive_profile.py" "$profile" "$profile" '
jobs: 6
max-threads: 4
slurm-init-seconds-before-status-checks: 5
'
"$repo/tests/run_mini.sh" "$work_dir" --submit

main_job=$(head -n 1 "$FAKE_SLURM_DIR/sbatch_calls.tsv" | cut -f 1)
tail -n +1 -F "$work_dir/logs/ridge_$main_job.log" &
trap 'kill $!' EXIT
until [ -f "$FAKE_SLURM_DIR/jobs/$main_job.exit" ]; do sleep 5; done
exit "$(cat "$FAKE_SLURM_DIR/jobs/$main_job.exit")"
