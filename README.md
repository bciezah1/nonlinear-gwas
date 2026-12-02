# Nonlinear-GWAS

## 1. Summary

**Nonlinear-GWAS** is a user-friendly pipeline for genome-wide association studies of quantitative traits. It detects both conventional additive genetic effects and nonlinear deviations from additivity using quadratic regression. The pipeline automates genotype quality control, population structure adjustment, association testing, and visualization.

---

## 2. Background

Conventional GWAS generally assumes that each additional copy of an allele produces the same change in the expected phenotype. However, some variants may exhibit non-additive effects, such as dominance, recessive effects, or heterozygote advantage.

Nonlinear-GWAS evaluates two models for each eligible SNP:

- **Additive model:** `Phenotype ~ Covariates + PCs + G`
- **Quadratic model:** `Phenotype ~ Covariates + PCs + G + G²`

Here, `G` is the genotype coded as 0, 1, or 2. The additive GWAS tests the genotype coefficient in the additive model, while the nonlinear GWAS tests the quadratic coefficient in the second model. The pipeline also reports the additional variance explained by the quadratic term (ΔR²).

Users provide genotype and phenotype files; Nonlinear-GWAS handles the remaining analysis steps.

---

## 3. Features

- **Automated preprocessing:** sample matching, genotype QC, LD pruning, and PCA.
- **Two association models:** additive and quadratic regression for quantitative traits.
- **Chromosome-level analysis:** run chromosomes sequentially or in parallel.
- **Restart-safe execution:** completed steps are skipped when the same analysis is resumed.
- **Standardized outputs:** summary statistics, significant SNP tables, Manhattan plots, QQ plots, and reproducibility metadata.
- **No mandatory HPC or SLURM dependency:** Bash commands can be executed directly in a compatible Linux environment.

---

## 4. Dependencies

- Linux or compatible Bash environment
- Python (tested with 3.11.14)
- [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) (tested with v1.90b6.26)
- Python packages: `numpy`, `pandas`, `scipy`, `statsmodels`, `patsy`, `matplotlib`

---

## 5. Installation

Clone the repository:

```bash
git clone https://github.com/bciezah1/nonlinear-gwas.git
cd nonlinear-gwas
```

Create a Python environment using Conda:

```bash
conda create -n nonlinearGWAS python=3.11 \
    numpy pandas scipy statsmodels patsy matplotlib
conda activate nonlinearGWAS
```

Install PLINK 1.9 separately and ensure that `plink` is available in your PATH.

```bash
python --version
plink --version
bash run_nonlinear_gwas.sh version
```

---

## 6. Repository Structure

```text
nonlinear-gwas/
├── run_nonlinear_gwas.sh    # Main pipeline interface
├── run_step1_prepare.sh     # Data preparation
├── run_step2_chr.sh         # Chromosome association analysis
├── run_step3_finalize.sh    # Result aggregation and visualization
├── scripts/                 # Supporting scripts
├── figures/                 # Example results
├── toy_data/                # Demonstration dataset instructions
├── README.md
└── LICENSE
```

---

## 7. How to Run It

We recommend running the demonstration dataset first. All commands below are executed from the main repository directory.

### 7.1. Download the demonstration dataset

The dataset contains 44,000 SNPs across 22 autosomes, 503 genotyped individuals, and 475 individuals with a simulated quantitative phenotype.

**Dataset:** [Zenodo — Nonlinear-GWAS Demonstration Dataset](https://doi.org/10.5281/zenodo.24759738)

```bash
(
    set -e
    cd toy_data
    wget -O nonlinear_gwas_toy_data.tar.gz \
        "https://zenodo.org/records/24759738/files/nonlinear_gwas_toy_data.tar.gz?download=1"
    echo "55677d575f647824fc0919636ea43751  nonlinear_gwas_toy_data.tar.gz" | md5sum -c -
    tar -xzf nonlinear_gwas_toy_data.tar.gz
    rm nonlinear_gwas_toy_data.tar.gz
)
```

### 7.2. Step 1 — Data preparation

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

| Argument | Description |
|---|---|
| `--bfile` | PLINK genotype file prefix (without extension) |
| `--pheno` | Phenotype file |
| `--fid-column`, `--iid-column` | Sample identifier column names |
| `--outcome` | Quantitative phenotype column |
| `--quantitative-covariates` | Continuous covariates, e.g. `Age` |
| `--categorical-covariates` | Categorical covariates, e.g. `Sex,Cohort` |
| `--outdir` | Output directory |

Use comma-separated names for multiple covariates and `none` when a covariate type is absent. Genetic PCs are calculated automatically.

### 7.3. Step 2 — Association analysis

Run all 22 autosomes sequentially:

```bash
(
    for chr in $(seq 1 22); do
        bash run_nonlinear_gwas.sh chromosome \
            --outdir "$(pwd)/toy_run" \
            --chr "${chr}" || exit 1
    done
)
```

Alternatively, run individual chromosomes separately (e.g. `--chr 1`) to enable parallel execution.

Check progress:

```bash
bash run_nonlinear_gwas.sh status --outdir "$(pwd)/toy_run"
```

### 7.4. Step 3 — Finalize results

After all 22 chromosomes are complete, run:

```bash
bash run_nonlinear_gwas.sh finalize --outdir "$(pwd)/toy_run"
```

### 7.5. Run your own dataset

Replace the genotype prefix, phenotype path, outcome, covariate names, and output directory in Step 1. Use the same new output directory in Steps 2 and 3.

Default analysis settings:

| Setting | Default |
|---|---:|
| Genetic principal components | 10 |
| PCA MAF / variant call rate | ≥ 0.05 / ≥ 0.98 |
| PCA HWE P-value | ≥ 1e-6 |
| LD pruning (window, step, r²) | 200, 50, 0.2 |
| GWAS MAF / variant call rate | ≥ 0.01 / ≥ 0.95 |
| Minimum count in each genotype group | 20 |
| Genome-wide significance | 5e-8 |

The minimum genotype-group count helps avoid unstable quadratic estimates when a genotype class is sparsely represented. PCA sample missingness filtering is disabled by default. HWE filtering is applied to the PCA branch, not the GWAS branch.

For additional options:

```bash
bash run_nonlinear_gwas.sh prepare --help
```

---

## 8. Input Formats

### 8.1. Genetic data

The pipeline requires genotype data in PLINK binary format. The demonstration dataset contains the following files:

```text
toy_data/toy.geno.bed
toy_data/toy.geno.bim
toy_data/toy.geno.fam
```

Example of `toy.geno.fam`:

```text
FAM0001 IND0001 0 0 1 -9
FAM0002 IND0002 0 0 2 -9
FAM0003 IND0003 0 0 2 -9
FAM0004 IND0004 0 0 2 -9
FAM0005 IND0005 0 0 1 -9
```

Provide the common prefix `toy_data/toy.geno` using the `--bfile` argument.

### 8.2. Phenotype file

The phenotype file must be a tab-delimited text file containing sample identifiers, a quantitative phenotype, and optional covariates.

Example of `toy_data/toy.pheno.txt`:

```text
FID	IID	Simulated_trait	Sex
FAM0001	IND0001	166.26480034649438	1
FAM0002	IND0002	171.38889020922636	2
FAM0003	IND0003	168.66701151753537	2
FAM0005	IND0005	175.98280804949837	1
```

For this demonstration:

- `FID`: Family identifier.
- `IID`: Individual identifier.
- `Simulated_trait`: Quantitative phenotype.
- `Sex`: Categorical covariate.

Nonlinear-GWAS automatically matches samples by FID and IID and verifies their order before association testing. Users can specify their own phenotype and covariate column names.

**Important:** This version uses ordinary least-squares regression for quantitative traits and hard-called genotypes. It does not model genetic relatedness or perform genotype imputation. Each SNP is analyzed using complete cases for that SNP.

---

## 9. Output Examples

Results are saved in the selected output directory:

```text
toy_run/
├── sumstats/    # Additive, nonlinear and combined summary statistics
├── plots/       # Manhattan, QQ, PCA and model comparison plots
├── tables/      # Significant SNPs and QC reports
├── pca/         # Principal components
├── reproduce/   # Configuration and software versions
├── logs/        # Execution logs
└── work/        # Intermediate files
```

### 9.1. GWAS summary statistics

The main output is `sumstats/combined_gwas.tsv.gz`.

| Column | Description |
|---|---|
| `SNP_ID`, `CHR`, `BP`, `A1`, `A2` | Variant information and alleles |
| `N`, `MAF` | Analyzed sample count and minor allele frequency |
| `beta_g_linear`, `p_g_linear` | Additive effect and P-value |
| `beta_g2_poly`, `p_g2_poly` | Quadratic effect and P-value |
| `p_model_compare` | Nested-model F-test P-value |
| `delta_r2` | Additional R² from the quadratic term |

### 9.2. Manhattan plots

**Additive GWAS**

<img src="figures/additive_manhattan.png" width="100%" alt="Additive Manhattan plot">

**Nonlinear GWAS**

<img src="figures/nonlinear_manhattan.png" width="100%" alt="Nonlinear Manhattan plot">

### 9.3. QQ plots

<p align="center">
  <img src="figures/additive_qqplot.png" width="48%" alt="Additive QQ plot">
  <img src="figures/nonlinear_qqplot.png" width="48%" alt="Nonlinear QQ plot">
</p>

### 9.4. Additive versus nonlinear association

This plot compares the additive and quadratic association P-values for each tested SNP. At the genome-wide significance threshold of 5e-8, 22 SNPs are significant only in the additive model, 24 only for the quadratic term, and 8 in both tests. The remaining 12,443 SNPs are not genome-wide significant in either test.

<p align="center">
  <img src="figures/additive_vs_nonlinear.png" width="70%" alt="Additive versus nonlinear association">
</p>

### 9.5. Demonstration results

The simulated phenotype contains five variants with introduced additive, nonlinear, or combined effects. All five were recovered under their intended models at the genome-wide significance threshold of 5e-8.

| Simulated causal SNP | Introduced effect | Additive P-value | Nonlinear P-value |
|---|---|---:|---:|
| rs10490391 | Positive additive | **9.90e-22** | 0.515 |
| rs3130743 | Negative additive | **2.99e-9** | 0.0688 |
| rs10761756 | U-shaped | 0.789 | **3.61e-28** |
| rs1051730 | Inverted U-shaped | 8.99e-4 | **1.18e-27** |
| rs2255255 | Additive and nonlinear | **1.03e-10** | **4.59e-34** |

The analysis tested 12,497 SNPs in 475 individuals, identifying 30 significant additive SNPs and 32 significant nonlinear SNPs (including linked variants).

**Reproducibility:** A fresh public GitHub clone and the Zenodo dataset reproduced identical decompressed summary statistics in the original software environment. The complete run took approximately 8 minutes and 9 seconds with chromosomes processed sequentially. This demonstration is a functional test, not a comprehensive statistical validation.

---

## 10. Citation

A manuscript citation will be provided when available. In the meantime, please reference the [Nonlinear-GWAS repository](https://github.com/bciezah1/nonlinear-gwas).

**Demonstration dataset:**

Cieza, B. (2026). *Nonlinear-GWAS: Demonstration Dataset* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24759738

**Original data source:**

The demonstration dataset is a modified version of the [PRS Tutorial](https://choishingwan.github.io/PRS-Tutorial/) target dataset based on European samples from the 1000 Genomes Project. The variant subset, sample identifiers, and simulated phenotype were modified for this demonstration.

Choi, S. W., Mak, T. S. & O'Reilly, P. F. Tutorial: a guide to performing polygenic risk score analyses. *Nature Protocols* 15, 2759–2772 (2020). https://doi.org/10.1038/s41596-020-0353-1

---

**License:** The software is distributed under the [MIT License](LICENSE).

**Contact:** Please use [GitHub Issues](https://github.com/bciezah1/nonlinear-gwas/issues) to report bugs or request features.
