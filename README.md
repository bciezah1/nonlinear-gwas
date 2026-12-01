# Nonlinear-GWAS

**A reproducible pipeline for genome-wide association studies of quantitative traits with additive and nonlinear genetic effects.**

![Python](https://img.shields.io/badge/Python-3.11-blue.svg)
![PLINK](https://img.shields.io/badge/PLINK-1.9-green.svg)
![License](https://img.shields.io/badge/License-MIT-yellow.svg)
![Version](https://img.shields.io/badge/Version-1.0.0-blue.svg)

## Overview

Genome-wide association studies (GWAS) traditionally model the relationship between genotype dosage and phenotype using a linear additive effect. However, genetic effects may deviate from strict additivity due to dominance, recessive effects, heterozygote advantage, or other biological mechanisms.

Nonlinear-GWAS extends the conventional GWAS framework by fitting both additive and quadratic genetic effects for each genetic variant while adjusting for covariates and population structure.

The pipeline integrates sample matching, genotype quality control, principal component analysis (PCA), genome-wide association testing, result aggregation, and visualization into a reproducible workflow.

## Features

- End-to-end GWAS pipeline for quantitative phenotypes
- Automatic genotype and phenotype sample matching
- Genotype quality control
- Principal component analysis
- Population structure adjustment
- Conventional additive GWAS
- Polynomial (additive + quadratic) GWAS
- Nested-model comparison
- Estimation of explained phenotypic variance
- Manhattan and QQ plots
- Combined summary statistics
- Restart-safe execution
- Chromosome-level parallelization
- Reproducibility reports

## Statistical models

For each eligible SNP, the pipeline fits the following models:

### Null model

$$
Y = \beta_0 + \sum_{j=1}^{k}\gamma_j C_j + \epsilon
$$

### Additive model

$$
Y = \beta_0 + \beta_1G + \sum_{j=1}^{k}\gamma_j C_j + \epsilon
$$

### Polynomial model

$$
Y = \beta_0 + \beta_1G + \beta_2G^2 + \sum_{j=1}^{k}\gamma_j C_j + \epsilon
$$

where:

- $Y$ is the quantitative phenotype.
- $G$ is the genotype dosage (0, 1, or 2).
- $G^2$ is the quadratic genotype term.
- $C_j$ represents covariates and genetic principal components.
- $\epsilon$ is the residual error.

The additive GWAS tests the genotype coefficient in the additive model.

The nonlinear GWAS tests the quadratic coefficient in the polynomial model, identifying deviations from additivity.

The pipeline also compares the additive and polynomial models using a nested-model F-test and calculates the additional variance explained by the quadratic term:

$$
\Delta R^2 = R^2_{\mathrm{polynomial}} - R^2_{\mathrm{additive}}
$$

## Pipeline overview

```text
PLINK genotype files + Phenotype file
                    |
                    v
           Sample matching
                    |
                    v
         PCA quality control
                    |
                    v
              LD pruning
                    |
                    v
                   PCA
                    |
                    v
             GWAS quality control
                    |
                    v
         Sample order verification
                    |
                    v
           Chromosome scans
        (Additive + Polynomial)
                    |
                    v
             Merge results
                    |
                    v
       Summary statistics and plots
```

## Repository structure

```text
nonlinear-gwas/
+-- README.md
+-- LICENSE
+-- run_nonlinear_gwas.sh
+-- run_step1_prepare.sh
+-- run_step2_chr.sh
+-- run_step3_finalize.sh
+-- scripts/
+-- figures/
+-- toy_data/
```

## Requirements

### Software

- Linux or a compatible Bash environment
- Python
- PLINK 1.9

### Python packages

- numpy
- pandas
- scipy
- statsmodels
- patsy
- matplotlib

The pipeline was successfully tested using:

| Software | Version |
|---|---|
| Python | 3.11.14 |
| PLINK | 1.90b6.26 (2 April 2022) |
| Operating system | Linux |

## Installation

Clone the repository:

```bash
git clone https://github.com/bciezah1/nonlinear-gwas.git

cd nonlinear-gwas
```

Create a Conda environment:

```bash
conda create -n nonlinearGWAS python=3.11 \
    numpy pandas scipy statsmodels patsy matplotlib

conda activate nonlinearGWAS
```

Install PLINK 1.9 if it is not already available:

https://www.cog-genomics.org/plink/1.9/

Ensure that the PLINK executable is available in your PATH.

Verify the installation:

```bash
python --version

plink --version

bash run_nonlinear_gwas.sh version
```

## Input files

### Genotype data

The pipeline requires PLINK binary genotype files:

```text
dataset.bed
dataset.bim
dataset.fam
```

Provide the common file prefix (`dataset`) using the `--bfile` argument.

### Phenotype data

The phenotype file must be a tab-delimited text file containing a header, sample identifiers, a quantitative phenotype, and any additional covariates.

Example:

```text
FID     IID     Height    Age    Sex
1001    1001    170.2     65     1
1002    1002    162.8     72     2
1003    1003    181.4     68     1
```

Sample identifiers must correspond to those in the PLINK `.fam` file.

Quantitative and categorical covariates are specified separately. Multiple covariates can be provided as comma-separated column names.

Use `none` when no covariates of a given type are required.

Genetic principal components are calculated automatically by the pipeline.

## Quick start

The pipeline consists of three main steps.

Run the following commands from the repository directory, replacing the input paths and phenotype column names with those corresponding to your dataset.

### Step 1 — Data preparation

```bash
bash run_nonlinear_gwas.sh prepare \
    --bfile /path/to/dataset \
    --pheno /path/to/phenotype.tsv \
    --fid-column FID \
    --iid-column IID \
    --outcome Height \
    --quantitative-covariates Age \
    --categorical-covariates Sex \
    --outdir "$(pwd)/gwas_run"
```

This step performs:

- Input validation
- Sample matching
- PCA quality control and LD pruning
- Principal component analysis
- Covariate and PC integration
- GWAS quality control
- Sample order verification

### Step 2 — Association analysis

Run a single chromosome:

```bash
bash run_nonlinear_gwas.sh chromosome \
    --outdir "$(pwd)/gwas_run" \
    --chr 1
```

Alternatively, run all 22 autosomal chromosomes sequentially:

```bash
for chr in $(seq 1 22); do
    bash run_nonlinear_gwas.sh chromosome \
        --outdir "$(pwd)/gwas_run" \
        --chr "${chr}" || break
done
```

Each chromosome can also be processed independently, enabling parallel execution on HPC clusters.

### Step 3 — Finalization

After completing the chromosome scans, execute:

```bash
bash run_nonlinear_gwas.sh finalize \
    --outdir "$(pwd)/gwas_run"
```

This step merges association results, generates plots, calculates genomic inflation factors, and creates summary reports.

### Check pipeline status

```bash
bash run_nonlinear_gwas.sh status \
    --outdir "$(pwd)/gwas_run"
```

### Help

```bash
bash run_nonlinear_gwas.sh help
```

## Default quality control parameters

| Parameter | Default |
|---|---:|
| Number of principal components | 10 |
| PCA minimum MAF | 0.05 |
| PCA maximum variant missingness | 0.02 |
| PCA HWE P-value threshold | 1e-6 |
| PCA sample missingness filtering | Disabled |
| LD pruning window (variants) | 200 |
| LD pruning step (variants) | 50 |
| LD pruning R² threshold | 0.2 |
| GWAS minimum MAF | 0.01 |
| GWAS maximum variant missingness | 0.05 |
| Minimum count per genotype group | 20 |
| Genome-wide significance threshold | 5e-8 |
| Suggestive significance threshold | 1e-5 |
| Threads | 4 |
| Chromosomes | 1–22 |

The minimum genotype-group count requirement ensures that each of the three genotype groups has sufficient observations before fitting the polynomial model.

Both association models are evaluated using the same eligible variants and the same per-variant complete-case samples.

Missing genotypes are not imputed during association testing.

## Demonstration dataset

The pipeline was evaluated using a subset of the European genotype dataset provided by the PRS Tutorial, which is based on the 1000 Genomes Project.

The demonstration dataset contains:

| Parameter | Value |
|---|---:|
| Genotyped individuals | 503 |
| Individuals with phenotypes | 475 |
| Genetic variants | 22,000 |
| Variants per chromosome | 1,000 |
| Autosomal chromosomes | 22 |
| Simulated causal variants | 5 |

Five artificial genetic effects were introduced into the tutorial height phenotype.

| Chromosome | SNP | Simulated genetic effect |
|---:|---|---|
| 2 | rs6729317 | Positive additive |
| 6 | rs9385414 | Negative additive |
| 10 | rs7099035 | U-shaped nonlinear |
| 15 | rs11071720 | Inverted U-shaped nonlinear |
| 20 | rs6047844 | Additive and nonlinear |

The simulated causal variants and their effect sizes are documented in:

```text
toy_data/simulated_causal_snps.tsv
```

### Demonstration input files

The demonstration analysis uses the following files:

```text
toy_data/toy.geno.bed
toy_data/toy.geno.bim
toy_data/toy.geno.fam
toy_data/toy.pheno.txt
```

Individual-level demonstration files are not currently distributed with this repository. The original tutorial dataset is available from:

https://choishingwan.github.io/PRS-Tutorial/

Once the demonstration input files are available locally, the analysis can be executed as follows.

### Run the demonstration

```bash
bash run_nonlinear_gwas.sh prepare \
    --bfile "$(pwd)/toy_data/toy.geno" \
    --pheno "$(pwd)/toy_data/toy.pheno.txt" \
    --fid-column FID \
    --iid-column IID \
    --outcome Height_simulated \
    --quantitative-covariates none \
    --categorical-covariates Sex \
    --outdir "$(pwd)/toy_run"
```

```bash
(
    for chr in $(seq 1 22); do
        bash run_nonlinear_gwas.sh chromosome \
            --outdir "$(pwd)/toy_run" \
            --chr "${chr}" || exit 1
    done

    bash run_nonlinear_gwas.sh finalize \
        --outdir "$(pwd)/toy_run"
)
```

### Demonstration results

The pipeline successfully recovered all five simulated causal variants at the genome-wide significance threshold of 5e-8 across the two association tests.

| SNP | Additive P-value | Nonlinear P-value |
|---|---:|---:|
| rs6729317 | 1.01e-20 | 0.418 |
| rs9385414 | 3.76e-15 | 0.932 |
| rs7099035 | 1.03e-4 | 1.41e-24 |
| rs11071720 | 7.86e-6 | 1.17e-31 |
| rs6047844 | 1.98e-12 | 1.79e-24 |

The additive GWAS identified the two purely additive variants and the variant with mixed effects.

The nonlinear GWAS identified the two purely nonlinear variants and the variant with mixed effects.

No additional genome-wide significant variants were observed in this demonstration.

### Additive GWAS

![Additive GWAS Manhattan plot](figures/additive_manhattan.png)

### Nonlinear GWAS

![Nonlinear GWAS Manhattan plot](figures/nonlinear_manhattan.png)

### Execution summary

| Parameter | Result |
|---|---:|
| Individuals analyzed | 475 |
| Input variants | 22,000 |
| Variants after GWAS QC | 21,755 |
| Variants excluded by genotype-group count | 15,413 |
| Successfully tested variants | 6,342 |
| Failed statistical models | 0 |
| Chromosomes completed | 22/22 |
| Simulated causal variants recovered | 5/5 |
| Additional genome-wide significant variants | 0 |
| Additive genomic inflation factor | 0.976 |
| Nonlinear genomic inflation factor | 1.005 |
| Total execution time | Approximately 5 min 21 sec |

Runtime was measured on a Linux HPC environment with sequential chromosome execution and the default thread configuration.

The demonstration is intended to verify software functionality and illustrate the complementary behavior of additive and nonlinear association tests. The simulated effects are deliberately strong and are not intended to represent realistic genetic effect sizes.

## Output files

The pipeline generates the following output structure:

```text
gwas_run/
+-- logs/
+-- pca/
+-- plots/
+-- reproduce/
+-- sumstats/
+-- tables/
+-- work/
```

### Summary statistics

```text
sumstats/
+-- additive_gwas.tsv.gz
+-- nonlinear_gwas.tsv.gz
+-- combined_gwas.tsv.gz
```

The combined summary statistics include variant information, allele frequencies, genotype counts, sample sizes, regression coefficients, standard errors, P-values, model R² values, and multiple-testing-adjusted P-values.

Selected columns include:

| Column | Description |
|---|---|
| CHR | Chromosome |
| BP | Base-pair position |
| SNP_ID | Variant identifier |
| A1 | Counted allele |
| A2 | Other allele |
| N | Number of individuals analyzed |
| MAF | Minor allele frequency |
| geno0 | Number of individuals with genotype 0 |
| geno1 | Number of individuals with genotype 1 |
| geno2 | Number of individuals with genotype 2 |
| beta_g_linear | Additive-model genotype coefficient |
| p_g_linear | Additive association P-value |
| beta_g_poly | Polynomial-model linear coefficient |
| beta_g2_poly | Polynomial-model quadratic coefficient |
| p_g2_poly | Nonlinear association P-value |
| p_model_compare | Nested-model comparison P-value |
| r2_null | Null-model R² |
| r2_linear | Additive-model R² |
| r2_poly | Polynomial-model R² |
| delta_r2 | Difference between polynomial and additive R² |

### Plots

```text
plots/
+-- additive_manhattan.png
+-- nonlinear_manhattan.png
+-- additive_qqplot.png
+-- nonlinear_qqplot.png
+-- model_comparison_qqplot.png
+-- additive_vs_nonlinear.png
+-- pca_pc1_pc2.png
```

### Reports

The `tables/` directory contains:

- Sample matching and order verification reports
- Variant quality control summaries
- Chromosome inclusion status
- Genome-wide significant associations
- Top additive and nonlinear associations
- Genomic inflation factors
- Overall execution summary

## Restart-safe execution

Completed stages are recorded using `.done` files.

If an analysis is interrupted, rerunning the same command with the same configuration and output directory skips previously completed stages.

Use a new output directory when changing input files or analysis parameters.

## Parallel execution

Chromosome-level association scans are independent and can be executed concurrently.

This enables straightforward integration with HPC job schedulers, including SLURM job arrays.

Finalization should normally be performed after all requested chromosome scans have completed.

## Reproducibility

Each analysis records:

- Pipeline version
- Software versions
- Command-line arguments
- Resolved configuration
- Configuration hash
- Input file manifest
- Statistical model formulas
- Analysis warnings

These files are stored in the `reproduce/` directory to support reproducibility and auditing.

## Limitations

- The current implementation supports quantitative phenotypes.
- Association testing uses ordinary least squares regression.
- Population structure is adjusted using genetic principal components.
- Genetic relatedness is not explicitly modeled.
- Association testing is restricted to eligible autosomal variants.
- Variants with insufficient observations in any genotype group are excluded.
- The quadratic term identifies deviations from additivity but does not establish an underlying biological mechanism.
- The demonstration dataset provides a functional sanity test rather than comprehensive statistical validation.

## Citation

If you use Nonlinear-GWAS in your research, please cite this GitHub repository.

A manuscript citation will be provided when available.

### Demonstration data acknowledgment

Choi SW, Mak TS-H, O'Reilly PF.

Tutorial: a guide to performing polygenic risk score analyses.

Nature Protocols. 2020;15:2759-2772.

https://doi.org/10.1038/s41596-020-0353-1

## License

Nonlinear-GWAS is distributed under the MIT License.

See [LICENSE](LICENSE) for details.

The software license does not supersede the terms governing third-party datasets.

## Contact

Basilio Cieza

Columbia University

Please use the [GitHub Issues page](https://github.com/bciezah1/nonlinear-gwas/issues) to report bugs or request new features.
