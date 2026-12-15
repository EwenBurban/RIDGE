#!/usr/bin/env bash
# Cancel the main job of `ridge run --submit` while simulations are running: its jobs
# must stop and the directory must be unlocked, so that the analysis can be resumed.
#
# Usage: cancel_main_job.sh <work_dir>   (on a SLURM cluster, after ridge cluster-setup)
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
work_dir=$(realpath -m "$1")
ridge="${RIDGE:-$repo/.venv/bin/ridge}"

wait_for() {  # wait_for <seconds> <what> <command...>
    local seconds=$1 what=$2
    shift 2
    for _ in $(seq "$seconds"); do
        if "$@"; then return 0; fi
        sleep 1
    done
    echo "FAILED after $seconds s: $what" >&2
    tail -n 30 "$log" >&2
    exit 1
}
simulation_running() { ls "$work_dir"/modelComp/*/exec.sh > /dev/null 2>&1; }
no_job_left() { [ -z "$(squeue --noheader --user "$(id -un)" --format=%i)" ]; }

mkdir -p "$work_dir"
cp "$repo"/tests/data/mini/{mini.vcf.gz,popfile.csv,contig_data.txt,config.yaml} "$work_dir"/
job_id=$("$ridge" run "$work_dir/config.yaml" --mode test --submit | sed -n 's/.*submitted: job //p')
log="$work_dir/logs/ridge_$job_id.log"
wait_for 300 "a simulation starts" simulation_running
scancel "$job_id"
wait_for 60 "every job stops" no_job_left
if ls "$work_dir"/.snakemake/locks/* > /dev/null 2>&1; then
    echo "FAILED: $work_dir is still locked" >&2
    exit 1
fi
"$ridge" run "$work_dir/config.yaml" --mode test --dry-run
echo "OK: jobs stopped, directory unlocked"
