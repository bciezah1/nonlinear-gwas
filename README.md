# Nonlinear-GWAS

**A scalable, reproducible pipeline for genome-wide association studies with additive and nonlinear genetic effects.**

![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)
![PLINK](https://img.shields.io/badge/PLINK-1.9-green.svg)
![License](https://img.shields.io/badge/License-MIT-yellow.svg)

---

## Overview

Genome-wide association studies (GWAS) traditionally model the relationship between genotype dosage and phenotype using a linear additive effect. While this assumption has been highly successful, many genetic effects may deviate from strict linearity due to dominance, recessive effects, heterozygote advantage, dosage saturation, or other nonlinear biological mechanisms.

Nonlinear-GWAS extends the conventional GWAS framework by fitting **both additive and quadratic genetic effects** for every genetic variant while adjusting for standard covariates and population structure.

For each SNP, the pipeline estimates:

- additive effect (G)
- nonlinear (quadratic) effect (G²)

allowing users to identify loci whose genetic architecture cannot be explained by an additive model alone.

The pipeline performs all preprocessing, quality control, principal component analysis (PCA), genome-wide association testing, visualization, and result aggregation in a reproducible workflow.

---

# Features

- End-to-end GWAS pipeline
- Supports quantitative phenotypes
- Automatic sample matching
- Genotype quality control
- PCA computation
- Population structure correction
- Additive GWAS
- Polynomial (additive + quadratic) GWAS
- Manhattan plots
- QQ plots
- Combined summary statistics
- Restart-safe execution
- Chromosome-level parallelization
- Toy dataset for testing

---

# Pipeline overview

```
Input genotype (PLINK)/Phenotype (text)
                    │
                    ▼
           Sample matching
                    │
                    ▼
              Quality control
                    │
                    ▼
                   PCA
                    │
                    ▼
           Chromosome scans
           (Additive + Polynomial)
                    │
                    ▼
           Merge results
                    │
                    ▼
           Manhattan plots
           QQ plots
           Summary statistics
```

---

# Repository structure

```
nonlinear-gwas/

README.md
LICENSE
environment.yml

run_nonlinear_gwas.sh

run_step1_prepare.sh
run_step2_chr.sh
run_step3_finalize.sh

scripts/
slurm/
examples/
toy_data/
docs/
```

---

# Requirements

## Software

- Python ≥ 3.10
- PLINK 1.9

## Python packages

- numpy
- pandas
- scipy
- statsmodels
- patsy
- matplotlib

---

# Installation

Clone the repository

```bash
git clone https://github.com/<username>/nonlinear-gwas.git

cd nonlinear-gwas
```

Create the conda environment

```bash
conda env create -f environment.yml

conda activate nonlinearGWAS
```

---

# Quick Start

The repository contains a toy dataset allowing users to verify that the pipeline is installed correctly.

## Step 1

```bash
bash run_nonlinear_gwas.sh prepare \
    --bfile toy_data/toy_genotypes \
    --pheno toy_data/toy_phenotype.tsv \
    --fid-column FID \
    --iid-column IID \
    --outcome BRAAK \
    --quantitative-covariates Age \
    --categorical-covariates Gender,Diagnosis,myethnicity \
    --outdir toy_run01
```

---

## Step 2

Run one chromosome

```bash
bash run_nonlinear_gwas.sh chromosome \
    --outdir toy_run01 \
    --chr 1
```

Run all chromosomes

```bash
for chr in $(seq 1 22); do

    bash run_nonlinear_gwas.sh chromosome \
        --outdir toy_run01 \
        --chr ${chr}

done
```

---

## Step 3

```bash
bash run_nonlinear_gwas.sh finalize \
    --outdir toy_run01
```

---

# Output

The final results are written to

```
toy_run01/

sumstats/

    additive_gwas.tsv.gz

    nonlinear_gwas.tsv.gz

    combined_gwas.tsv.gz
```

Additional outputs include

- Manhattan plots
- QQ plots
- PCA
- sample matching reports
- QC reports
- reproducibility metadata

---

# Input files

The pipeline requires

### Genotypes

PLINK binary files

```
dataset.bed
dataset.bim
dataset.fam
```

### Phenotype

Tab-delimited text file

Required columns

- FID
- IID
- phenotype
- covariates

---

# Statistical models

For each SNP the pipeline fits two regression models.

### Additive model

```
Outcome ~ Covariates + PCs + G
```

### Polynomial model

```
Outcome ~ Covariates + PCs + G + G²
```

where

- G is the genotype dosage
- G² captures nonlinear deviations from additivity.

---

# Reproducibility

Each analysis stores

- software versions
- command line
- configuration
- input manifest
- model formulas

allowing every run to be reproduced exactly.

---

# Restart-safe execution

Completed steps create ".done" files.

If the pipeline is interrupted, rerunning the same command automatically skips completed work.

---

# Parallel execution

Each chromosome is processed independently.

This enables straightforward execution on HPC clusters using SLURM job arrays.

---

# Toy dataset

A toy dataset is included for software testing.

It contains

- 295 samples
- 44,000 variants
- de-identified participant IDs

The toy dataset is intended solely for testing pipeline installation and functionality.

---

# Citation

If you use Nonlinear-GWAS in your research, please cite

> *Citation to be added after publication.*

---

# License

MIT License

---

# Contact

Basilio Cieza

Columbia University

Please use the GitHub Issues page to report bugs or request new features.
