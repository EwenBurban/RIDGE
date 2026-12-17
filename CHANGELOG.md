# Changelog

## 1.1.0 (in progress)

### Installation and documentation
- `install.sh` installs the `ridge` command, Python, the Python packages (versions of `requirements.lock`) and the images in one directory, without root access. A whole team can share an installation (`--prefix`).
- `environment.yml`: installation with conda, Apptainer included.
- The user manual is now `docs/manual.md` (it replaces `user_manual.pdf`, which is still in the tag `v1.0`), updated for the `ridge` command. It explains how to check analyses made with RIDGE 1.0.
- `CITATION.cff` and `.zenodo.json`: citation of the article, archiving of the releases on Zenodo.

### Command line
- New command `ridge`, installed as a Python package (`pyproject.toml`). It replaces `RIDGE.sh` and `config/launch_param.sh`:
  `bash RIDGE.sh config.yaml all` becomes `ridge run config.yaml --mode all`.
- `ridge install` gets the images, `ridge doctor` checks the installation, `ridge cluster-setup` writes the SLURM profile.
- The logo is shown by every command, in a terminal.
- `ridge init` prepares a new analysis (config, `contig_data.txt` from the header of the VCF).
- `ridge check` finds the problems of the config and of the input files before the analysis starts, among them some that gave wrong results silently (empty cells in the popfile, individuals absent from the VCF, contig names with `-` or `:`). `ridge run` does it too.
- `ridge run`: `--dry-run`, `--submit` (main process as a SLURM job), links to input files outside the work directory.
- `ridge clean` removes the simulations of a finished analysis, `ridge unlock` unlocks a directory after a crash.
- `template/RIDGE_template.yaml` is replaced by the config written by `ridge init`.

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
- Config keys no longer needed: `config_yaml`, `container_path`, `work_dir` (default: the directory of the config file). A V1.0 config still works: `work_dir` is used, the other two are ignored with a warning.
- New defaults: `rec_rate_map: NA`, `homo_rec_rate: NA`, `hetero_theta: False`, `M_min: 0.1`, `M_max: 50`, `Pbarrier_max: 0.2`. The `scan` mode no longer needs the prior bounds.
- One log file per step, in `<work_dir>/logs/`.
- CPUs and memory declared per step: the random forest steps get the 8 CPUs they use, GNU parallel uses the CPUs given to its step instead of the whole node, and memory requests grow with each retry.
- An interrupted simulation step no longer leaves files that duplicate simulations when it is restarted.
- **A step runs again when a config value it uses changes** (`mu`, `Nref`, `window_size`, `nLoci`, prior bounds...). RIDGE 1.0 kept the old results, unless they were deleted by hand. `locus_datafile` (θ and ρ of the simulated loci) was not among the files that the manual said to delete: after a change of `Nref` or `mu` in the same directory, the simulations used the old θ and ρ.
- `all` after `test` in the same directory simulates everything at full size. RIDGE 1.0 kept the 14 small simulations of the test mode (10 datasets instead of 250) in the analysis.
- Simulations of a previous run that are not part of the current one are moved to `.ridge/unused_simulations/`, since the R scripts read all those present.
- `nLoci: -1` (all the loci), described in the manual of RIDGE 1.0, works: it stopped with an error.
- The scan mode ends with the suggested prior bounds, ready to copy in the config.

### SLURM
- Jobs are submitted with the Snakemake SLURM executor plugin (`profiles/slurm`), instead of `--cluster "sbatch ..."` and `cluster.json` (removed).
- Account and partitions are set once in a profile; the random forest steps can use another partition (`set-resources`).
- CPUs are requested as `--cpus-per-task` (RIDGE 1.0 asked for `--ntasks`), capped by `max-threads` for clusters with smaller nodes.
- Failed jobs are resubmitted with more memory; other jobs go on meanwhile.
- SLURM output of failed jobs kept in `<work_dir>/logs/slurm/`.
- When the main process is stopped (Ctrl-C, `scancel`, time limit), its running jobs are cancelled and the directory is unlocked.
  Fixed after 1.1.0rc1: with `--submit`, `scancel` left the jobs running and the directory locked.
- CI test on a real SLURM cluster (`.github/workflows/tests.yml`). See `docs/slurm.md`.

### Core scripts
- `vcf2abc.py`: `np.in1d` (removed in numpy 2.4) replaced by `np.isin`, which gives the same result.
- `plot_posterior.R`: in the panels `M_cur_Q` and `M_anc_Q` of `visual_posterior.pdf`, a locus kept its migration with probability Q (proportion of barriers) instead of 1-Q, so that migration looked almost absent. Only these two panels change, no other result.
- `generate_genome_segmentation.R`: stopped with an error when a contig was shorter than `window_size`. Such a contig is now used entirely, as a single locus, with a warning.
- `vcf2abc.py`: stopped with an error ("need at least one array to concatenate") on a window where no individual has a genotype. Such a window is now left out, like those with fewer than 3 SNPs.
