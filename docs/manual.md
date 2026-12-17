# RIDGE user manual

1. [How RIDGE works](#how-ridge-works)
2. [Input files](#input-files)
3. [Parameters](#parameters)
4. [Running an analysis](#running-an-analysis)
5. [Output files](#output-files)
6. [Example](#example)
7. [Interpreting the results](#interpreting-the-results)
8. [Coming from RIDGE 1.0](#coming-from-ridge-10)

For the installation, see the [README](../README.md#installation). For clusters, see [slurm.md](slurm.md).

## How RIDGE works

RIDGE takes a VCF file with individuals of two populations.

1. It uses Approximate Bayesian Computation (ABC) to infer their demographic history. It simulates 14 demographic × genomic models to produce a *reference table*. Random forests trained on this table give the weight of each model and the value of each parameter, according to their fit to the observed data.
2. It builds a *hypermodel*, in which the posterior distribution of each parameter is the weighted average over the 14 models.
3. With this hypermodel, it simulates one set of barrier loci (no gene flow during divergence) and one set of non-barrier loci. A second random forest, trained on these simulations, gives each observed locus a posterior probability and a Bayes factor of being a barrier.

The methods are described in [Burban et al. (2024)](https://doi.org/10.1111/1755-0998.13944).

The name of a model gives its scenario, then the variation of migration and of population size along the genome:

| Part of the name | Meaning |
|---|---|
| `SI`, `AM`, `IM`, `SC` | strict isolation, ancestral migration, isolation with migration, secondary contact |
| `1M`, `2M` | same migration for all the loci, or a proportion of loci without migration (barriers) |
| `1N`, `2N` | same population size for all the loci, or a size that varies between loci |

```mermaid
flowchart TD
    contig[contig_data.txt]:::input --> seg[generate_genome_segmentation.R]
    seg --> windows(genome_segmentation.txt)
    vcf[VCF file + popfile.csv]:::input --> stat1[vcf2abc.py]
    windows --> stat1
    stat1 --> locus(ABCstat_locus.txt)
    locus --> sugg[make_prior_bound_suggestion.R] --> bounds(prior_bound_suggestion.txt)
    locus --> data[generate_locus_datafile.R]
    map[recombination map, if any]:::input --> data
    data --> datafile(locus_datafile)
    data --> bed(bed_global_dataset.txt)
    bed --> stat2[vcf2abc.py] --> obs(ABCstat_global.txt)
    datafile --> prior[submit_priorgen_newsim.py + scrm + scrm_calc.py]
    prior --> table(modelComp/: reference table of the 14 models)
    table --> post[estimate_posterior_and_mw.R]
    obs --> post
    post --> posterior(posterior.txt, model_weight.txt)
    table --> gof[gof_estimate.R]
    obs --> gof
    posterior --> gof
    gof --> goffile(gof_prior.txt, gof_posterior.txt)
    posterior --> sim[submit_priorgen_locus.py + scrm + scrm_calc.py]
    datafile --> sim
    sim --> simlocus(sim_locus/: 50 % barrier, 50 % non-barrier loci)
    simlocus --> detect[barrier_detection.R]
    locus --> detect
    detect --> result(Pbarrier.txt):::result
    classDef input fill:#dbe9f6,stroke:#4a78a8,color:#000
    classDef result fill:#dff0d8,stroke:#4f8a3c,color:#000
```

*Pipeline of RIDGE. Blue: files given by the user. Square boxes: scripts. Rounded boxes: result files.*

## Input files

An analysis takes place in one directory, the *work directory*:

```
my_analysis/
├── config.yaml         parameters
├── popfile.csv         individuals of each population
├── contig_data.txt     contigs to analyse
├── my_data.vcf.gz      polymorphism data
└── rec_rate_map.txt    recombination map (optional)
```

`ridge init my_analysis --vcf my_data.vcf.gz` creates this directory, with a commented `config.yaml` and a `contig_data.txt` made from the header of the VCF. The input files can also be elsewhere: give their absolute path in `config.yaml`, or put a link in the work directory. Paths must not contain spaces or the characters `=`, `,`, `:` and `+`.

`ridge check config.yaml` checks all these files.

### VCF file

VCF format ≥ 4.0, compressed (`.vcf.gz`) or not, with the genotypes (`GT`) of haploid or diploid individuals. It must contain only biallelic sites. To filter it:

```bash
bcftools view -m2 -M2 -v snps my_data.vcf.gz -Oz -o biallelic.vcf.gz
```

### popfile.csv

One column of individuals per population, separated by commas, with the names of the populations in the header. The individuals must have the same names as in the VCF. If the populations have different sizes, fill the shorter one with `NA`, **not with empty cells**: they would be counted as individuals.

```
wild,dom
W1,Dx1
W3,Dx10
W5,NA
W7,Dx11
```

Population names must start with a letter and contain only letters, digits, `_` and `.`. The file can contain more than two populations: `nameA` and `nameB` select those to compare.

### contig_data.txt

Contigs (or chromosomes) to analyse, separated by tabs. Contigs of the VCF that are not in this file are ignored.

```
contig_name	contig_length	index
Chr1	43270923	1
Chr2	35937250	2
Chr3	36413819	3
```

- `contig_name`: name of the contig in the VCF. It must not contain `-` or `:`.
- `contig_length`: length in bp.
- `index`: number of the contig in the recombination map.

A contig shorter than `window_size` is used entirely, as a single shorter locus. `ridge check` and `ridge run` show a warning with the number of these contigs. Like the last locus of each contig, they are simulated with the length `window_size`. Remove them from this file to leave them out.

### Recombination rate

Either a constant rate (`homo_rec: True`, with the rate in `homo_rec_rate`), or a recombination map (`homo_rec: False`, with the file name in `rec_rate_map`). The map is separated by tabs:

```
chr	start	end	r
9	21800000	21900000	7.17e-07
9	21900000	22000000	6.77e-07
```

- `chr`: `index` of the contig in `contig_data.txt`, not its name.
- `start`, `end`: bounds of the window, in bp.
- `r`: recombination rate in the window, per bp per generation.

The rate of a locus is that of the window that contains its middle. It is 0 if the map has no value there.

## Parameters

Parameters of `config.yaml`:

| Parameter | Meaning |
|---|---|
| `vcf_file`, `contig_data`, `popfile` | Input files: names in the work directory, or absolute paths |
| `nameA`, `nameB` | The two populations, as named in the popfile |
| `ploidy` | 1 for haploid data, 2 for diploid data |
| `window_size` | Size of a locus, in bp. Choose it according to the SNP density of your data |
| `nLoci` | Number of loci sampled to infer the demographic history. 1000 is a good balance between the representation of the genome and the computation time. `-1` uses all the loci: 10 to 100 times slower |
| `lightMode` | `True`: 4 times fewer simulations, faster but less precise |
| `mu` | Mutation rate, per bp per generation, constant along the genome. Needed even if `hetero_theta` is `True`, to suggest the prior bounds |
| `hetero_theta` | `False` (default): θ = 4·`Nref`·`mu`·`window_size` for every locus. `True`: θ of each locus estimated from its number of SNPs (Watterson's estimator), to take into account the variation of the mutation rate or of the coverage along the genome |
| `homo_rec`, `homo_rec_rate`, `rec_rate_map` | [Recombination rate](#recombination-rate) |

Bounds of the priors:

| Parameter | Meaning | Default |
|---|---|---|
| `Nref` | Reference population size, in individuals, used to rescale the values in coalescent units | |
| `N_min`, `N_max` | Population sizes, in individuals | |
| `Tsplit_min`, `Tsplit_max` | Time of split of the ancestral population, in generations | |
| `M_min`, `M_max` | Migration rate, in units of 4·`Nref`·m | 0.1 and 50 |
| `Pbarrier_max` | Maximum proportion of the genome under barrier to gene flow | 0.2 |

**The quality of the results depends on these bounds.** For `Nref`, `N` and `Tsplit`, use values based on your data rather than on the literature: the `scan` mode suggests them. Avoid more than two orders of magnitude between the minimum and the maximum.

Optional, for particular cases: `mode` (default mode of `ridge run`), `work_dir` (work directory, if it is not the directory of `config.yaml`), `containers` (other images than those of `ridge install`, keys `python` and `r`).

## Running an analysis

```bash
ridge run config.yaml --mode <mode>
```

| Mode | What it does |
|---|---|
| `scan` | Computes the summary statistics of each locus, and suggests prior bounds. The bounds are not needed in the config |
| `test` | Checks the prior bounds with few simulations: 10 datasets per model, instead of 2500 (`lightMode`) or 10000 |
| `all` | Whole analysis |
| `all_no_vis` | Whole analysis, without the plots |
| `prior` | Only computes the summary statistics of the observed data used by the inference |

Use them in this order: `scan`, then `test` until the bounds are satisfactory, then `all`.

On a workstation, `-j 8` limits RIDGE to 8 CPUs (default: all). On a cluster, see [slurm.md](slurm.md).

**Duration.** With `nLoci: 1000` and ρ/θ = 20, a whole analysis took about 5 days on 4 CPUs with `lightMode: True`, and 22 days with `lightMode: False` (measured with RIDGE 1.0 at 2.5 GHz). Simulations make up about 80 % of this time, and run in parallel: more CPUs shorten it almost in proportion. It can be 3 to 4 times longer for a high ρ/θ (e.g. 500).

**Changing a parameter.** Edit `config.yaml`, then start the same command again. The steps that depend on this parameter run again, the others keep their results. Nothing has to be deleted by hand. `--dry-run` shows which steps would run.

**Stopping and resuming.** Ctrl-C stops the analysis. The same command resumes it.

**Disk space.** `ridge clean config.yaml` removes the simulations of a finished analysis and keeps the results. Do it last: the plots cannot be drawn again without the simulations.

## Output files

Main results, in the work directory:

| File | Content |
|---|---|
| `Pbarrier.txt` | **Result for each locus**: summary statistics, then `allocation` (class given by the random forest), `post.prob` (posterior probability of being a barrier), `tree_vote` (proportion of trees that vote "barrier"), `bayes_factor` and `BF_approxQ` (Bayes factors) |
| `barrier_proportion_and_ratio.txt` | Average proportion of barriers (Q), and the two non-barrier/barrier ratios used for `bayes_factor` and `BF_approxQ` |
| `model_weight.txt`, `visual_model_weight.pdf` | Weight of each of the 14 models. The plot shows the difference with equal weights |
| `posterior.txt`, `visual_posterior.pdf` | Posterior distribution of the demographic parameters. In the text file, population sizes are divided by `Nref` and times by 4·`Nref`, and `M_current` and `M_ancestral` are migration rates per generation (m). The plot shows individuals, generations and 4·`Nref`·m |
| `point_posterior.txt` | Expected value of each parameter, in the same units |

Quality of the analysis:

| File | Content |
|---|---|
| `gof_prior.txt`, `gof_posterior.txt` | Goodness of fit of the priors and of the posteriors (`pval`) |
| `QC_plot/QC_prior_density.pdf`, `QC_plot/QC_prior_acp.pdf` | Observed summary statistics compared with the priors: distributions, and PCA |
| `QC_plot/QC_posterior_density.pdf`, `QC_plot/QC_posterior_acp.pdf` | The same with the posteriors |
| `confusion_matrix_barrier.txt` | Errors of the random forest that detects the barriers |
| `variable_importance_barrier.txt` | Importance of each summary statistic in this random forest |
| `class_error_data.txt` | Errors of this random forest according to the number of SNPs of the locus |

Intermediate files: `genome_segmentation.txt` (bounds of the loci), `ABCstat_locus.txt` (summary statistics of each locus; those with fewer than 3 SNPs, or without any genotype in the two populations, are left out), `prior_bound_suggestion.txt`, `locus_datafile` and `bed_global_dataset.txt` (the `nLoci` sampled loci: values for the simulations, and positions), `ABCstat_global.txt` (average statistics of these loci), `modelComp/`, `sim_posterior/` and `sim_locus/` (simulations), `logs/` (one log per step).

## Example

The `example/` folder has a subset of the crow dataset of Poelstra et al. (2014) and Vijay et al. (2016), NCBI project PRJNA192205: the 9 scaffolds (out of 1300) that carry the genes of interest of Poelstra et al. (2014), for the same individuals, mapped on GCF_000738735.1. Besides the input files, `list_gene_poelstra.txt` gives the position of these genes.

### Prepare

```bash
git clone -b v1.1.0rc2 https://github.com/EwenBurban/RIDGE.git
cd RIDGE/example
tar -xzf test_dataset.vcf.tar.gz      # 600 MB
ridge init --vcf test_dataset.vcf     # writes config.yaml
```

`popfile.csv` and `contig_data.txt` are already there. In `config.yaml`, set `nameA: cor` and `nameB: cnx`. For a quick trial, also set `nLoci: 100` and `lightMode: True`.

### Get prior bounds

```bash
ridge run --mode scan
```

Without a file name, `ridge` uses the `config.yaml` of the current directory. This takes less than a minute, and ends with:

```
Suggested prior bounds, to adapt and add to the config:
Nref: 95000
N_min: 42500
N_max: 147500
Tsplit_min: 5000
Tsplit_max: 120000
```

Copy these lines in `config.yaml`. They depend on `mu`: if you change it, run the scan mode again.

### Test the prior bounds

```bash
ridge run --mode test
```

This takes about 10 minutes on 6 CPUs, with `nLoci: 100`. Look first at `QC_plot/QC_prior_density.pdf`: **the observed value of each statistic must be inside the distribution of the simulations.** To show what to look for, here are the suggested bounds, and bounds that are too high:

| Parameter | Good bounds | Bad bounds |
|---|---|---|
| `N_min`, `N_max` | 42500, 147500 | 140500, 300500 |
| `Tsplit_min`, `Tsplit_max` | 5000, 120000 | 100000, 120000 |
| `M_min`, `M_max` | 0.1, 50 | 0.1, 50 |
| `Pbarrier_max` | 0.2 | 0.2 |

![Distribution of summary statistics with good and bad prior bounds](figures/prior_density_good_and_bad.png)

*Distribution of four summary statistics in the simulations (blue), and observed value (red line). Left: with good bounds, the observed value is within the 95 % interval of the simulations. Right: with bad bounds, the observed values of `piA_avg`, `piB_avg` (π of each population) and `divAB_avg` (Dxy) are in the tail or outside.*

The PCA (`QC_plot/QC_prior_acp.pdf`) can be used in the same way, but it is less sensitive. The goodness of fit (`pval` of `gof_prior.txt`) is only reliable to reject: below 5 %, the bounds are not suitable.

If the bounds are not suitable, change them in `config.yaml` and run the test mode again. Wide bounds cost little.

### Run the whole analysis

```bash
ridge run --mode all
```

## Interpreting the results

The values below come from the whole analysis of the example dataset.

### Is the demographic inference reliable?

**Compare the posteriors with the priors.** In `QC_plot/QC_posterior_density.pdf`, the posteriors must be narrower than the priors and more centered on the observed values. The goodness of fit must increase between `gof_prior.txt` and `gof_posterior.txt` (in the example, from 0.26 to 0.31).

![Distribution of summary statistics for the priors and the posteriors](figures/posterior_density.png)

*Distribution of four summary statistics in simulations from the priors (blue) and from the posteriors (green), and observed value (red line).*

**Compare the parameters with what is known**, if your species have been studied. For the example, Tsplit is expected around 80,000 generations (Poelstra et al. 2014; Vijay et al. 2016), and population sizes between 100,000 and 300,000 individuals, with a secondary contact.

- *Models* (`visual_model_weight.pdf`): `IM_2M_2N` and `SC_2M_2N` contribute the most. This is consistent with the expectation: both have ongoing migration, and migration and population sizes that vary along the genome.
- *Parameters* (`visual_posterior.pdf`): the average Tsplit is 73,414 generations, and the population sizes are about 100,000. Migration is higher now (`M_cur`) than in the past (`M_anc`).

![Weight of the 14 models](figures/model_weight.png)

*Weight of each model, minus the weight it would have if all models were equal.*

![Posterior distribution of the demographic parameters](figures/posterior_parameters.png)

*Posterior distribution of the parameters. Dashed line: mean of the priors. Red line: mean of the posteriors.*

### Is the detection of barriers reliable?

**Confusion matrix** (`confusion_matrix_barrier.txt`): how the random forest classifies simulated loci whose status is known. In the example, 1.5 % of the barriers are classified as non-barriers. The higher `class.error`, the less reliable the results. Around 0.5, the random forest cannot tell barriers from non-barriers.

| True status ↓ / allocation → | barrier | non-barrier | class.error |
|---|---|---|---|
| barrier | 95695 | 1464 | 0.0150 |
| non-barrier | 1285 | 101407 | 0.0125 |

**Importance of the statistics** (`variable_importance_barrier.txt`): some statistics, such as `ss`, `FST`, `netDivAB` (Da) and `sf`, are expected to matter more than others. If all have the same importance, be careful: the random forest found no statistic that separates the two classes.

![Importance of each summary statistic](figures/variable_importance.png)

*Relative importance of the summary statistics in the example.*

### Which loci are barriers?

**One dataset: use the posterior probability** (`post.prob` in `Pbarrier.txt`). Loci above 0.5 are likely barriers. Use at least this threshold, and a stricter one if needed. In the example, 0.5 separates the two groups of loci of the distribution.

![Distribution of the posterior probability of being a barrier](figures/barrier_posterior_probability.png)

*Distribution of `post.prob` along the genome of the example. Red line: threshold of 0.5.*

**Several datasets: use the Bayes factor** (`bayes_factor`). The posterior probability depends on the demographic model of each dataset, and cannot be compared between datasets. The Bayes factor can. A value of 10 means that the locus is 10 times more likely to be a barrier than a non-barrier, given the proportion of barriers Q. At 100, it is very probably a barrier.

Choose one threshold and apply it to all the datasets. 100 is a good starting point, but the scale of the Bayes factors can differ a lot between datasets (0 to 100 in one, 0 to 3000 in another). This happens when a dataset has a low Tsplit, which biases the Bayes factors upwards. In this case, use `BF_approxQ`, which is more reliable (see Burban et al. 2024).

## Coming from RIDGE 1.0

The method and the scripts are the same. What changes is how RIDGE is installed and started.

| RIDGE 1.0 | RIDGE 1.1 |
|---|---|
| `bash cluster_configure.sh` (builds the images) | `ridge install` (downloads them) |
| `config/launch_param.sh`, `config/cluster.json` | `ridge cluster-setup` |
| `cp template/RIDGE_template.yaml config.yaml` | `ridge init` |
| `bash RIDGE.sh config.yaml all` | `ridge run config.yaml --mode all` |
| `rm -r modelComp gof_prior.txt QC_plot` before a new run | nothing to delete |

Your `config.yaml` files still work. `config_yaml` and `container_path` are no longer needed, and are ignored.

**Check your past analyses in these cases.** RIDGE 1.0 did not recompute a file that already existed when a parameter changed, which could affect the results without any message:

- *`Nref`, `mu`, `nLoci` or the recombination rate changed after a first run in `test`, `prior` or `all` mode, in the same directory.* The values used by the simulations (`locus_datafile`: θ and ρ of each locus) were kept from the first run, even after deleting `modelComp/`, `gof_prior.txt` and `QC_plot/` as the manual said. For example, if `Nref` was doubled, θ and ρ were half of what they should have been. You are not concerned if `locus_datafile` was also deleted, or if the last analysis was done in a new directory.
- *Populations of different sizes, with empty cells instead of `NA` in the popfile.* The empty cells were counted as individuals in the simulations.

To check an analysis, compare the `theta` column of `locus_datafile` with 4 · `Nref` · `mu` · `window_size` (when `hetero_theta` is `False`).

## References

- Burban E., Tenaillon M. I., Glémin S. (2024). RIDGE, a tool tailored to detect gene flow barriers across species pairs. *Molecular Ecology Resources* 24(4), e13944.
- Csilléry K., François O., Blum M. G. B. (2012). abc: an R package for approximate Bayesian computation (ABC). *Methods in Ecology and Evolution* 3(3), 475–479.
- Poelstra J. W. et al. (2014). The genomic landscape underlying phenotypic integrity in the face of gene flow in crows. *Science* 344(6190), 1410–1414.
- Raynal L. et al. (2019). ABC random forests for Bayesian parameter inference. *Bioinformatics* 35(10), 1720–1728.
- Staab P. R. et al. (2015). scrm: efficiently simulating long sequences using the approximated coalescent with recombination. *Bioinformatics* 31(10), 1680–1682.
- Vijay N. et al. (2016). Evolution of heterogeneous genome differentiation across multiple contact zones in a crow species complex. *Nature Communications* 7, 13195.
