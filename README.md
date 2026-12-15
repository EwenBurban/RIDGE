# RIDGE

RIDGE detects the genomic regions that resist gene flow between two populations. It first infers the demographic history of the populations with Approximate Bayesian Computation (ABC) and random forests, averaging 14 demographic × genomic models. It then uses this history to give each locus of the genome a posterior probability and a Bayes factor of being a barrier to gene flow.

RIDGE runs on a workstation or on a SLURM cluster. A whole analysis needs several hundred CPU hours or more: a cluster is recommended.

- [User manual](docs/manual.md): input files, parameters, outputs and how to interpret them
- [Running on a SLURM cluster](docs/slurm.md)
- [Changelog](CHANGELOG.md), and [what changes if you used RIDGE 1.0](docs/manual.md#coming-from-ridge-10)

## Installation

RIDGE needs Linux (x86_64) and [Apptainer](https://apptainer.org) or SingularityCE. No root access is needed, and there is nothing to compile: the installer downloads the `ridge` command and two ready-to-use software images (about 650 MB, 1 GB in total).

```bash
module load apptainer   # on most clusters
curl -LsSf https://raw.githubusercontent.com/EwenBurban/RIDGE/v1.1.0rc1/install.sh | bash
ridge doctor            # checks the installation
```

On a cluster, then describe your account and partitions, once:

```bash
ridge cluster-setup
```

<details>
<summary>Other ways to install: for a team, without internet access, with conda</summary>

**For a team.** Install RIDGE once in a directory that everyone can read. Each user then adds `<directory>/bin` to their `PATH`.

```bash
curl -LsSf https://raw.githubusercontent.com/EwenBurban/RIDGE/v1.1.0rc1/install.sh | bash -s -- --prefix /shared/software/ridge
```

**If the images cannot be downloaded from the cluster.** Download `ridge-python.sif` and `ridge-r.sif` from the [release page](https://github.com/EwenBurban/RIDGE/releases) on another machine, copy them to the cluster, then:

```bash
ridge install --from-dir <directory of the .sif files>
```

**With conda**, for example on a machine without Apptainer (it is included):

```bash
git clone -b v1.1.0rc1 https://github.com/EwenBurban/RIDGE.git
cd RIDGE
conda env create -f environment.yml
conda activate ridge
ridge install
```

**To remove RIDGE**, delete `~/.local/share/ridge`, `~/.local/bin/ridge` and `~/.config/ridge`.

</details>

## Quick start

```bash
ridge init my_analysis --vcf my_data.vcf.gz          # writes config.yaml and contig_data.txt
# add my_analysis/popfile.csv, and fill in my_analysis/config.yaml
ridge run my_analysis/config.yaml --mode scan        # summary statistics, suggested prior bounds
# copy the suggested bounds in config.yaml
ridge run my_analysis/config.yaml --mode test        # are the priors suitable? see gof_prior.txt and QC_plot/
ridge run my_analysis/config.yaml --mode all         # whole analysis
```

The main result is `my_analysis/Pbarrier.txt`: one line per locus, with its probability of being a barrier. The manual has a [complete example](docs/manual.md#example) with the dataset of the `example/` folder.

Useful to know:

- `ridge run` checks the input files before anything starts. `ridge check` does only that.
- Add `--dry-run` to see what would run.
- After an interruption, the same command resumes the analysis. When a parameter changes, only the steps that depend on it run again.
- `ridge --help` and `ridge run --help` describe all the commands and options.

## Troubleshooting

| Message | What to do |
|---|---|
| `Apptainer was not found` | Load it (`module load apptainer`), then start `ridge` again in the same terminal |
| `The RIDGE images are not installed` | `ridge install` |
| `... is locked` | RIDGE is already running in this directory, or was killed. If it is not running: `ridge unlock config.yaml` |
| A step fails | The end of its log is shown. All logs are in `logs/`, next to the results |
| SLURM refuses a job | See [docs/slurm.md](docs/slurm.md#resources-of-each-step) |

For any other problem, open an [issue](https://github.com/EwenBurban/RIDGE/issues) with the output of `ridge doctor`, or write to burban_ewen@mailfence.com.

## Citation

Burban E., Tenaillon M. I., Glémin S. (2024). RIDGE, a tool tailored to detect gene flow barriers across species pairs. *Molecular Ecology Resources*, 24(4), e13944. https://doi.org/10.1111/1755-0998.13944

## License

GNU General Public License, version 3 or later (see [LICENSE](LICENSE)).
