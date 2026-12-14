# Changelog

## 1.1.0 (in progress)

### Containers
- Images are built by GitHub Actions and published on ghcr.io: users no longer build them (no sudo, no Sylabs token).
- 4 images merged into 2: `ridge-python` (replaces `python.sif` and `scrm_py.sif`) and `ridge-r` (replaces `R.sif` and `R_visual.sif`).
- Up-to-date software: Python 3.13, numpy 2.5, pandas 3.1, scikit-allel 1.3.13, R 4.6.2, abcrf 2.0, ranger 0.18, ggplot2 4.0. Versions are pinned, and listed in `/opt/ridge/versions.txt` inside each image.
- Fixed: R packages installed in the user's home (`~/R/...`) were loaded instead of those of the image.
- Removed: unused images (bcftools, pcadapt, raisd, shapeit) and the build scripts `configure.sh` and `cluster_configure.sh`.

### Workflow
- Snakemake 9 (was 7.7). The pipeline moved to `src/ridge/workflow/Snakefile`, the scripts to `src/ridge/workflow/scripts/`.
- Containers are declared per rule (`container:`) and run by Snakemake itself (`--software-deployment-method apptainer`), instead of `singularity exec` written in each command.
- The config is checked before anything runs (`schemas/config.schema.yaml`), with a clear message for a missing or wrong value.
- Config keys no longer needed: `config_yaml`, `container_path`, `work_dir` (default: the directory RIDGE runs in). A V1.0 config still works: these keys are ignored with a warning.
- New defaults: `rec_rate_map: NA`, `homo_rec_rate: NA`, `hetero_theta: False`, `M_min: 0.1`, `M_max: 50`, `Pbarrier_max: 0.2`. The `scan` mode no longer needs the prior bounds.
- Changing a prior bound now reruns the simulations automatically: no need to delete `modelComp/` by hand.
- One log file per step, in `<work_dir>/logs/`.
- CPUs and memory declared per step: the random forest steps get the 8 CPUs they use, GNU parallel uses the CPUs given to its step instead of the whole node, and memory requests grow with each retry.
- An interrupted simulation step no longer leaves files that duplicate simulations when it is restarted.

### SLURM
- Jobs are submitted with the Snakemake SLURM executor plugin (`profiles/slurm`), instead of `--cluster "sbatch ..."` and `cluster.json` (removed).
- Account and partitions are set once in a profile; the random forest steps can use another partition (`set-resources`).
- CPUs are requested as `--cpus-per-task` (RIDGE 1.0 asked for `--ntasks`), capped by `max-threads` for clusters with smaller nodes.
- Failed jobs are resubmitted with more memory; other jobs go on meanwhile.
- SLURM output of failed jobs kept in `<work_dir>/logs/slurm/`.
- Tested in CI on a real SLURM cluster (`.github/workflows/tests.yml`). See `docs/slurm.md`.

### Core scripts
- `vcf2abc.py`: `np.in1d` (removed in numpy 2.4) replaced by `np.isin`, which gives the same result.
