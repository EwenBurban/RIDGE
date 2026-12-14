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

It asks for your SLURM account and partitions and writes your profile. To write it by hand, copy `src/ridge/profiles/slurm/config.v8+.yaml`, then set at least:

```yaml
default-resources:
  runtime: 1440               # minutes
  slurm_account: my_account   # optional: SLURM default account otherwise
  slurm_partition: my_partition
max-threads: 32               # at most the number of CPUs of one node
```

## Start an analysis

On the login node, in a `tmux` or `screen` session so that it survives the end of your SSH connection:

```bash
module load apptainer
ridge run config.yaml --mode all --profile slurm
```

If your cluster does not allow long processes on the login node, submit the main process as a job itself (1 CPU, little memory, as long as the whole analysis):

```bash
ridge run config.yaml --mode all --profile slurm --submit
```

To resume after an interruption (end of the main job, failed step, node failure), start the same command again: finished steps are not run again, interrupted ones are restarted.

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
- A failed job is resubmitted (`retries: 2`) with 2, then 3 times its memory.
- Values come from RIDGE 1.0. When a request is above what your nodes offer (SLURM then refuses the job: *Requested node configuration is not available*), lower it in your profile:

```yaml
set-resources:
  estimation_posterior_and_model_weight:
    mem_mb: 180000
    slurm_partition: long   # e.g. a partition with a longer time limit
  barrier_detection_current:
    mem_mb: 180000
    slurm_partition: long
```

## Logs

- `<work_dir>/logs/<step>.log`: output of each step (one file per model and iteration for `simulationsModelComp`).
- `<work_dir>/logs/slurm/`: SLURM output of the jobs that failed (those of successful jobs are deleted).

## Other job schedulers

For SGE, PBS/Torque or LSF, Snakemake offers other executor plugins (for example `snakemake-executor-plugin-cluster-generic`). They are not tested with RIDGE.
