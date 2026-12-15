# Running RIDGE on a SLURM cluster

With the `slurm` profile, every step of the pipeline is submitted as a SLURM job. The main process (Snakemake) only submits jobs, watches them and starts the next ones; it uses almost no CPU.

## Requirements

- **Apptainer** (or SingularityCE) on the login node and on the compute nodes. If your cluster provides it as a module, load it before starting RIDGE (`module load apptainer`): the jobs inherit the environment of the shell that starts RIDGE.
- **A shared file system** between the login node and the compute nodes for the work directory, the RIDGE installation and the images.
- **The images**, downloaded once with `ridge install`. Compute nodes do not need internet access.

## Set up the profile once

```bash
ridge cluster-setup
```

It lists the partitions and your accounts, asks which ones to use, and writes your profile in `~/.config/ridge/profiles/slurm/config.v8+.yaml`. The requests are adapted to the largest node of the chosen partitions: number of CPUs (`max-threads`), memory (never above 95 % of that of the node) and time limit. You can edit this file afterwards:

```yaml
max-threads: 50               # at most the number of CPUs of one node
default-resources:
  runtime: 1440               # minutes
  slurm_account: my_account
  slurm_partition: fast
set-resources:
  estimation_posterior_and_model_weight:
    slurm_partition: long     # e.g. a partition with a longer time limit
    mem_mb: min(30000 * threads * attempt, 243200)
```

Without questions, for example in an installation script: `ridge cluster-setup --yes --account my_account --partition fast --long-partition long`.

## Start an analysis

On the login node, in a `tmux` or `screen` session so that it survives the end of your SSH connection:

```bash
module load apptainer
ridge run config.yaml --mode all --dry-run   # number of jobs of each step
ridge run config.yaml --mode all
```

Once `ridge cluster-setup` has been run, the `slurm` profile is the default one. Before that, RIDGE asks you to choose (`--profile slurm` or `--profile local`), so that an analysis never starts on the login node by mistake.

If your cluster does not allow long processes on the login node, submit the main process as a job itself (1 CPU, 4 GB):

```bash
ridge run config.yaml --mode all --submit
```

This job must last as long as the whole analysis. It uses the partition for the longest jobs, for 7 days or the limit of this partition; change it with `--submit-partition` and `--submit-time` (in minutes).

To stop the analysis, stop the main process: Ctrl-C on the login node, or `scancel` with the number of its job. It cancels the jobs that are running and unlocks the directory.

To resume after an interruption (end of the main job, failed step, node failure), start the same command again: finished steps are not run again, interrupted ones are restarted. If RIDGE was killed, it may say that the directory is locked: check with `squeue` that no RIDGE main process is still running, then run `ridge unlock config.yaml`.

## Resources of each step

| Step | Jobs | CPUs | Memory (first attempt) |
|---|---|---|---|
| `generate_abc_stat_locus`, `generate_abc_stat_global` | 1 each | 1 | 4 × the VCF size (×15 if gzipped), at least 4 GB |
| `simulationsModelComp` | 14 models × 10 (`lightMode: True`) or 40 | 4 | 10 GB |
| `estimation_posterior_and_model_weight` | 1 | 8 | 240 GB |
| `simulation_locus` | 1 | 50 | 2.5 GB per CPU |
| `barrier_detection_current` | 1 | 8 | 240 GB |
| other steps | 1 each | 1 | 5 GB |

- CPUs are capped by `max-threads` of the profile; the memory of a step that depends on its CPUs is computed after this cap.
- A failed job is resubmitted (`retries: 2`) with 2, then 3 times its memory, up to the limit written by `ridge cluster-setup`.
- Values come from RIDGE 1.0. If SLURM refuses a job (*Requested node configuration is not available*), lower its `mem_mb` under `set-resources` in your profile.

## Logs

- `<work_dir>/logs/<step>.log`: output of each step (one file per model and iteration for `simulationsModelComp`).
- `<work_dir>/logs/slurm/`: SLURM output of the jobs that failed (those of successful jobs are deleted).

## Other job schedulers

For SGE, PBS/Torque or LSF, Snakemake offers other executor plugins (for example `snakemake-executor-plugin-cluster-generic`). They are not tested with RIDGE.
