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
- Manhattan and QQ plots, additive-versus-nonlinear association plots, and PCA visualization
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

The pipeline also compares the additive and polynomial models using a nested-model F-test (equivalent to the quadratic-term t-test under the same ordinary least squares model assumptions) and calculates the additional variance explained by the quadratic term:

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

The pipeline was evaluated using a semi-synthetic dataset derived from the European genotype dataset provided by the [PRS Tutorial](https://choishingwan.github.io/PRS-Tutorial/), based on the 1000 Genomes Project.

| Parameter | Value |
|---|---:|
| Genotyped individuals | 503 |
| Individuals with phenotypes | 475 |
| Genetic variants | 44,000 |
| Variants per chromosome | 2,000 |
| Autosomal chromosomes | 22 |
| Simulated causal variants | 5 |

Participant identifiers (FID and IID) were reassigned. Five predefined genetic effects were added to the original tutorial's simulated height phenotype to generate a quantitative outcome named `Simulated_trait`. Variants in strong linkage disequilibrium (LD; R² ≥ 0.80 in the candidate selection) with the causal variants were deliberately retained to illustrate regional association signals. The underlying genotypes and genomic coordinates were not simulated.

### Simulation design

For each causal variant, the added genetic signal was defined as

$$
s(G) = a(G-1) + b(G-1)^2
$$

where $G$ is the counted effect-allele dosage. Each signal was mean-centered before being added to the baseline phenotype.

| Chromosome | Causal SNP | Effect allele | Simulated genetic effect | $a$ | $b$ |
|---:|---|---|---|---:|---:|
| 2 | rs10490391 | C | Positive additive | 3 | 0 |
| 6 | rs3130743 | A | Negative additive | -3 | 0 |
| 10 | rs10761756 | T | U-shaped nonlinear | 0 | 6 |
| 15 | rs1051730 | A | Inverted U-shaped nonlinear | 0 | -6 |
| 20 | rs2255255 | C | Additive and nonlinear | 3 | 6 |

The simulated causal variants and their effect sizes are documented in [toy_data/simulated_causal_snps.tsv](toy_data/simulated_causal_snps.tsv).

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

The original tutorial files are not identical to the expanded demonstration inputs. Exact reproduction requires the modified inputs described above; the original dataset alone is insufficient.

### Run the demonstration

Once the expanded demonstration input files are available locally, place them at the paths above and run:

```bash
bash run_nonlinear_gwas.sh prepare \
    --bfile "$(pwd)/toy_data/toy.geno" \
    --pheno "$(pwd)/toy_data/toy.pheno.txt" \
    --fid-column FID \
    --iid-column IID \
    --outcome Simulated_trait \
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

All five simulated causal variants were recovered under their intended association models at the genome-wide significance threshold of 5e-8. Both models were evaluated on the same 12,497 eligible SNPs, adjusting for sex and ten genetic principal components.

| Causal SNP | Additive P-value | Nonlinear P-value | ΔR² |
|---|---:|---:|---:|
| rs10490391 | **9.90e-22** | 0.515 | 0.000726 |
| rs3130743 | **2.99e-9** | 0.0688 | 0.006380 |
| rs10761756 | 0.789 | **3.61e-28** | 0.222181 |
| rs1051730 | 8.99e-4 | **1.18e-27** | 0.213282 |
| rs2255255 | **1.03e-10** | **4.59e-34** | 0.241344 |

Bold P-values indicate genome-wide significance. ΔR² denotes the additional phenotypic variance explained by the quadratic term relative to the additive model.

#### Additive GWAS

![Additive GWAS Manhattan plot](figures/additive_manhattan.png)

The additive model detected significant associations on chromosomes 2, 6, and 20, corresponding to the simulated additive and mixed-effect loci.

#### Nonlinear GWAS

![Nonlinear GWAS Manhattan plot](figures/nonlinear_manhattan.png)

The quadratic-term test detected significant associations on chromosomes 10, 15, and 20. Neither purely nonlinear causal variant reached genome-wide significance in the additive scan.

| Chromosome | Additive significant SNPs | Nonlinear significant SNPs |
|---:|---:|---:|
| 2 | 11 | 0 |
| 6 | 11 | 0 |
| 10 | 0 | 11 |
| 15 | 0 | 13 |
| 20 | 8 | 8 |
| **Total** | **30** | **32** |

Significant associations were confined to the expected chromosomes. These counts include correlated variants and do not represent independent causal signals. Manhattan plot labels identify the most significant SNP per significant chromosome, which need not be the simulated causal SNP.

### Model calibration

<p align="center">
  <img src="figures/additive_qqplot.png" alt="Additive GWAS QQ plot" width="49%">
  <img src="figures/nonlinear_qqplot.png" alt="Nonlinear GWAS QQ plot" width="49%">
</p>

The genomic inflation factors were close to unity (1.012 for additive and 1.040 for nonlinear GWAS), suggesting limited overall inflation in this demonstration. The gray 95% pointwise null envelopes are reference bands based on independent uniform P-values; LD means they should not be interpreted as exact genome-wide confidence bands.

### Nested-model comparison

<p align="center">
  <img src="figures/model_comparison_qqplot.png" alt="Nested-model comparison QQ plot" width="65%">
</p>

The nested-model F-test evaluates whether adding the quadratic genotype term improves model fit. For ordinary least squares models fitted to the same observations with one additional parameter, the F-statistic equals the squared t-statistic for that parameter. Consequently, the nonlinear and model-comparison QQ plots are expected to agree up to numerical precision.

### Execution summary

| Parameter | Result |
|---|---:|
| Individuals analyzed | 475 |
| Input variants | 44,000 |
| Successfully tested variants | 12,497 |
| Chromosomes completed | 22/22 |
| Simulated causal variants recovered | 5/5 |
| Additive significant SNPs | 30 |
| Nonlinear significant SNPs | 32 |
| Additive genomic inflation factor | 1.012 |
| Nonlinear genomic inflation factor | 1.040 |
| Chromosome scans (sequential) | 10 min 21 sec |
| Finalization | 19 sec |

Runtime was measured on a Linux HPC environment with sequential chromosome execution and the default thread configuration. The reported timings exclude data preparation.

The demonstration is intended to verify software functionality and illustrate the complementary behavior of additive and nonlinear association tests. The simulated effects are deliberately strong, and the selected LD proxies enrich the expected association regions. This example is not a comprehensive assessment of statistical power or type I error.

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
