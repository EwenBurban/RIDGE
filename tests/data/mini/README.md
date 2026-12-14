# Mini test dataset

Small dataset (~1.4 MB) used for continuous integration and V1.0 → V1.1 non-regression checks.

| File | Content |
|---|---|
| `mini.vcf.gz` | `scaffold_75` and `scaffold_78` (5.36 Mb, ~86 000 SNPs, 60 diploid samples) extracted from `example/test_dataset.vcf` |
| `contig_data.txt` | lengths of the two scaffolds |
| `popfile.csv` | copy of `example/popfile.csv` (populations `cor` and `cnx`, 30 samples each) |
| `config_v1.0.yaml` | config in the V1.0 format, same priors as `example/config.yaml`, `nLoci: 40` |

How `mini.vcf.gz` was made (from the extracted `example/test_dataset.vcf.tar.gz`):

```bash
awk -F'\t' 'BEGIN{OFS="\t"}
  /^##contig=<ID=scaffold_(75|78),/ {print; next}
  /^##contig/ {next}
  /^#/ {print; next}
  $1=="scaffold_75" || $1=="scaffold_78" {print}' example/test_dataset.vcf | gzip -9 -n > mini.vcf.gz
```
