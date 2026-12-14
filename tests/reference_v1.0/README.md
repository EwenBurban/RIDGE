# V1.0 reference outputs

Outputs of the V1.0 pipeline on the mini dataset (`tests/data/mini`), used to check that V1.1 gives the same results.

- Code: commit `2e051b8` (master, before the V1.1 work), Snakemake 7.7.0, singularity-ce 4.0.1
- Containers (`.sif` built in May 2024):
  - R 4.1.0, abcrf 1.9, ranger 0.16.0, ggplot2 3.4.4, ggpubr 0.6.0
  - Python 3.9.19, scikit-allel 1.3.8, pandas 2.2.2, numpy 1.26.4, scrm 1.7.4, GNU parallel 20221122
- Mode `test`, without the plots: `make_reference.sh <RIDGE checkout> <work_dir> 6` took 5 min on 6 cores.

## Files

| File | Check | Why |
|---|---|---|
| `genome_segmentation.txt` | values | deterministic |
| `ABCstat_locus.txt` | values, row order ignored | deterministic; row order follows a Python `set` and changes between runs |
| `prior_bound_suggestion.txt` | values | deterministic (computed from `ABCstat_locus.txt`) |
| `ABCstat_global.txt` | columns only | depends on the random sampling of `nLoci` loci |
| `gof_prior.txt` | columns only | depends on simulations |

Two independent V1.0 runs give the same values for the three deterministic files.

## Usage

```bash
python3 tests/compare_reference.py <work_dir>
```
