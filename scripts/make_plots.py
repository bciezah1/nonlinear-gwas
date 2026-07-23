#!/usr/bin/env python3
# -*- coding: ascii -*-

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2


BLUE = "#1f77b4"
GRAY = "#8c8c8c"
GENOME_LINE = "#d62728"
SUGGESTIVE_LINE = "#ff7f0e"


def genomic_inflation_lambda(p_values):
    p = np.asarray(
        pd.to_numeric(p_values, errors="coerce"),
        dtype=float
    )
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]

    if p.size == 0:
        return np.nan

    chi_square = chi2.isf(p, df=1)
    expected_median = chi2.ppf(0.5, df=1)
    return float(np.median(chi_square) / expected_median)


def prepare_manhattan_data(df, p_col):
    plot_df = df.dropna(subset=["CHR", "BP", p_col]).copy()
    plot_df["CHR"] = pd.to_numeric(plot_df["CHR"], errors="coerce")
    plot_df["BP"] = pd.to_numeric(plot_df["BP"], errors="coerce")
    plot_df[p_col] = pd.to_numeric(plot_df[p_col], errors="coerce")

    plot_df = plot_df[
        plot_df["CHR"].between(1, 22) &
        plot_df["BP"].notna() &
        plot_df[p_col].between(0, 1, inclusive="right") &
        (plot_df[p_col] > 0)
    ].copy()

    plot_df["CHR"] = plot_df["CHR"].astype(int)
    plot_df = plot_df.sort_values(["CHR", "BP"])

    offsets = {}
    ticks = []
    labels = []
    current = 0.0

    for chrom in sorted(plot_df["CHR"].unique()):
        sub = plot_df[plot_df["CHR"] == chrom]
        offsets[chrom] = current
        ticks.append(current + sub["BP"].max() / 2.0)
        labels.append(str(chrom))
        current += sub["BP"].max()

    plot_df["BP_CUM"] = plot_df.apply(
        lambda row: row["BP"] + offsets[int(row["CHR"])],
        axis=1
    )
    plot_df["LOGP"] = -np.log10(
        plot_df[p_col].clip(lower=np.nextafter(0, 1))
    )

    return plot_df, ticks, labels


def manhattan(
    df,
    p_col,
    out_path,
    title,
    genomewide_threshold,
    suggestive_threshold
):
    plot_df, ticks, labels = prepare_manhattan_data(df, p_col)
    lambda_gc = genomic_inflation_lambda(plot_df[p_col])

    figure, axis = plt.subplots(figsize=(16, 6))

    for chrom in sorted(plot_df["CHR"].unique()):
        sub = plot_df[plot_df["CHR"] == chrom]
        point_color = BLUE if chrom % 2 == 1 else GRAY
        axis.scatter(
            sub["BP_CUM"],
            sub["LOGP"],
            s=4,
            alpha=0.65,
            color=point_color,
            linewidths=0,
            rasterized=True
        )

    axis.axhline(
        -np.log10(genomewide_threshold),
        color=GENOME_LINE,
        linestyle="--",
        linewidth=1.2,
        label=f"Genome-wide p={genomewide_threshold:g}"
    )
    axis.axhline(
        -np.log10(suggestive_threshold),
        color=SUGGESTIVE_LINE,
        linestyle="--",
        linewidth=1.2,
        label=f"Suggestive p={suggestive_threshold:g}"
    )

    axis.set_xticks(ticks)
    axis.set_xticklabels(labels)
    axis.set_xlabel("Chromosome")
    axis.set_ylabel("-log10(p)")
    axis.set_title(title)

    lambda_text = (
        f"lambda GC = {lambda_gc:.3f}"
        if np.isfinite(lambda_gc)
        else "lambda GC = NA"
    )
    axis.text(
        0.99,
        0.98,
        lambda_text,
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=10,
        bbox={
            "boxstyle": "round,pad=0.3",
            "facecolor": "white",
            "edgecolor": "gray",
            "alpha": 0.9
        }
    )

    axis.legend(loc="upper left", frameon=False)
    figure.tight_layout()
    figure.savefig(out_path, dpi=300)
    plt.close(figure)

    return lambda_gc


def qqplot(df, p_col, out_path, title):
    p_values = pd.to_numeric(df[p_col], errors="coerce")
    p_values = p_values[(p_values > 0) & (p_values <= 1)].dropna()
    observed_p = np.sort(p_values.to_numpy())

    n = observed_p.size
    if n == 0:
        raise ValueError(f"No valid p-values available for {p_col}")

    expected_p = (np.arange(1, n + 1) - 0.5) / n
    expected = -np.log10(expected_p)
    observed = -np.log10(observed_p)
    lambda_gc = genomic_inflation_lambda(observed_p)

    figure, axis = plt.subplots(figsize=(7, 7))
    axis.scatter(
        expected,
        observed,
        s=8,
        alpha=0.65,
        color=BLUE,
        linewidths=0,
        rasterized=True
    )

    expected_max = float(expected.max())
    axis.plot(
        [0, expected_max],
        [0, expected_max],
        color=GRAY,
        linestyle="--",
        linewidth=1.2
    )

    axis.set_xlim(0, expected_max * 1.05)
    axis.set_ylim(0, max(expected_max, float(observed.max())) * 1.05)
    axis.set_xlabel("Expected -log10(p)")
    axis.set_ylabel("Observed -log10(p)")
    axis.set_title(title)

    lambda_text = (
        f"lambda GC = {lambda_gc:.3f}"
        if np.isfinite(lambda_gc)
        else "lambda GC = NA"
    )
    axis.text(
        0.97,
        0.97,
        lambda_text,
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=10,
        bbox={
            "boxstyle": "round,pad=0.3",
            "facecolor": "white",
            "edgecolor": "gray",
            "alpha": 0.9
        }
    )

    figure.tight_layout()
    figure.savefig(out_path, dpi=300)
    plt.close(figure)

    return lambda_gc


parser = argparse.ArgumentParser()
parser.add_argument("--config", required=True)
args = parser.parse_args()

config = json.load(open(args.config))
outdir = Path(config["outdir"])

results = pd.read_csv(
    outdir / "sumstats/combined_gwas.tsv.gz",
    sep="\t"
)

lambda_additive = manhattan(
    results,
    "p_g_linear",
    outdir / "plots/additive_manhattan.png",
    "Additive GWAS",
    config["genomewide_threshold"],
    config["suggestive_threshold"]
)

lambda_nonlinear = manhattan(
    results,
    "p_g2_poly",
    outdir / "plots/nonlinear_manhattan.png",
    "Nonlinear GWAS: quadratic term",
    config["genomewide_threshold"],
    config["suggestive_threshold"]
)

lambda_additive_qq = qqplot(
    results,
    "p_g_linear",
    outdir / "plots/additive_qqplot.png",
    "Additive QQ plot"
)

lambda_nonlinear_qq = qqplot(
    results,
    "p_g2_poly",
    outdir / "plots/nonlinear_qqplot.png",
    "Nonlinear QQ plot"
)

lambda_compare = qqplot(
    results,
    "p_model_compare",
    outdir / "plots/model_comparison_qqplot.png",
    "Additive versus polynomial model comparison"
)

scatter = results.dropna(
    subset=["p_g_linear", "p_g2_poly"]
).copy()
scatter = scatter[
    (scatter["p_g_linear"] > 0) &
    (scatter["p_g2_poly"] > 0)
]

figure, axis = plt.subplots(figsize=(7, 6))
axis.scatter(
    -np.log10(scatter["p_g_linear"]),
    -np.log10(scatter["p_g2_poly"]),
    s=5,
    alpha=0.20,
    color=BLUE,
    linewidths=0,
    rasterized=True
)

genome_line = -np.log10(config["genomewide_threshold"])
suggestive_line = -np.log10(config["suggestive_threshold"])

axis.axvline(
    genome_line,
    color=GENOME_LINE,
    linestyle="--",
    linewidth=1.2
)
axis.axhline(
    genome_line,
    color=GENOME_LINE,
    linestyle="--",
    linewidth=1.2
)
axis.axvline(
    suggestive_line,
    color=SUGGESTIVE_LINE,
    linestyle="--",
    linewidth=1.0
)
axis.axhline(
    suggestive_line,
    color=SUGGESTIVE_LINE,
    linestyle="--",
    linewidth=1.0
)

axis.set_xlabel("-log10(p) additive")
axis.set_ylabel("-log10(p) quadratic")
axis.set_title("Additive versus nonlinear association")
figure.tight_layout()
figure.savefig(
    outdir / "plots/additive_vs_nonlinear.png",
    dpi=300
)
plt.close(figure)

pca = pd.read_csv(
    outdir / "pca/phenotype_covariates_pcs.tsv",
    sep="\t"
)

if {"PC1", "PC2"}.issubset(pca.columns):
    figure, axis = plt.subplots(figsize=(7, 6))
    axis.scatter(
        pca["PC1"],
        pca["PC2"],
        s=8,
        alpha=0.50,
        color=BLUE,
        linewidths=0
    )
    axis.set_xlabel("PC1")
    axis.set_ylabel("PC2")
    axis.set_title("PCA: PC1 versus PC2")
    figure.tight_layout()
    figure.savefig(
        outdir / "plots/pca_pc1_pc2.png",
        dpi=300
    )
    plt.close(figure)

lambda_table = pd.DataFrame([
    {
        "test": "additive",
        "p_value_column": "p_g_linear",
        "lambda_gc": lambda_additive
    },
    {
        "test": "nonlinear_quadratic",
        "p_value_column": "p_g2_poly",
        "lambda_gc": lambda_nonlinear
    },
    {
        "test": "additive_vs_polynomial",
        "p_value_column": "p_model_compare",
        "lambda_gc": lambda_compare
    }
])

lambda_table.to_csv(
    outdir / "tables/genomic_inflation_factors.tsv",
    sep="\t",
    index=False
)
