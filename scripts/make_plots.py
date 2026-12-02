#!/usr/bin/env python3
# -*- coding: ascii -*-

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2, beta

BLUE = "#1f77b4"
GRAY = "#8c8c8c"
GENOME_LINE = "#d62728"
SUGGESTIVE_LINE = "#ff7f0e"


def genomic_inflation_lambda(p_values):
    p = np.asarray(pd.to_numeric(p_values, errors="coerce"), dtype=float)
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
        lambda row: row["BP"] + offsets[int(row["CHR"])], axis=1
    )
    plot_df["LOGP"] = -np.log10(plot_df[p_col].clip(lower=np.nextafter(0, 1)))
    return plot_df, ticks, labels


def manhattan(df, p_col, out_path, title, genomewide_threshold, suggestive_threshold):
    plot_df, ticks, labels = prepare_manhattan_data(df, p_col)
    lambda_gc = genomic_inflation_lambda(plot_df[p_col])
    figure, axis = plt.subplots(figsize=(16, 6))
    significant = plot_df[plot_df[p_col] <= genomewide_threshold]
    suggestive = plot_df[(plot_df[p_col] > genomewide_threshold) &
                         (plot_df[p_col] <= suggestive_threshold)]
    nonsignificant = plot_df[plot_df[p_col] > suggestive_threshold]
    for chrom in sorted(nonsignificant["CHR"].unique()):
        sub = nonsignificant[nonsignificant["CHR"] == chrom]
        axis.scatter(sub["BP_CUM"], sub["LOGP"], s=4, alpha=0.50,
                     color=BLUE if chrom % 2 == 1 else GRAY,
                     linewidths=0, rasterized=True, zorder=1)
    axis.axhline(-np.log10(genomewide_threshold), color=GENOME_LINE,
                 linestyle="--", linewidth=1.2,
                 label=f"Genome-wide p={genomewide_threshold:g}", zorder=2)
    axis.axhline(-np.log10(suggestive_threshold), color=SUGGESTIVE_LINE,
                 linestyle="--", linewidth=1.2,
                 label=f"Suggestive p={suggestive_threshold:g}", zorder=2)
    axis.scatter(suggestive["BP_CUM"], suggestive["LOGP"], s=16,
                 alpha=0.90, color=SUGGESTIVE_LINE, linewidths=0, zorder=3)
    axis.scatter(significant["BP_CUM"], significant["LOGP"], s=36,
                 alpha=1.0, color=GENOME_LINE, edgecolors="#8b1717",
                 linewidths=0.5, zorder=4)
    if not significant.empty and "SNP_ID" in significant.columns:
        lead_snps = significant.sort_values(p_col).drop_duplicates(subset="CHR")
        for _, row in lead_snps.iterrows():
            axis.annotate(str(row["SNP_ID"]), xy=(row["BP_CUM"], row["LOGP"]),
                          xytext=(0, 8), textcoords="offset points", ha="center",
                          va="bottom", fontsize=9, fontweight="bold",
                          color="#333333", zorder=5)
    axis.set_xticks(ticks)
    axis.set_xticklabels(labels)
    axis.set_xlabel("Chromosome")
    axis.set_ylabel("-log10(p)")
    max_logp = max(float(plot_df["LOGP"].max()) if not plot_df.empty else 0,
                   -np.log10(genomewide_threshold), -np.log10(suggestive_threshold))
    axis.set_ylim(-0.25, max_logp + max(1.0, max_logp * 0.12))
    lambda_text = f"lambda GC = {lambda_gc:.3f}" if np.isfinite(lambda_gc) else "lambda GC = NA"
    axis.set_title(title, fontsize=13, pad=38)
    axis.text(1.0, 1.025, lambda_text, transform=axis.transAxes,
              ha="right", va="bottom", fontsize=10)
    axis.legend(loc="lower left", bbox_to_anchor=(0.0, 1.015),
                frameon=False, ncol=2, fontsize=9, borderaxespad=0)
    figure.tight_layout()
    save_figure(figure, out_path)
    plt.close(figure)
    return lambda_gc


# Publication styling is local to the redesigned figures.
STYLE = {"font.family": "DejaVu Sans", "font.size": 10,
         "axes.titlesize": 13, "axes.labelsize": 11,
         "axes.linewidth": 0.8, "pdf.fonttype": 42, "svg.fonttype": "none"}
ADDITIVE = "#0072B2"
NONLINEAR = "#D55E00"
BOTH = "#009E73"


def save_figure(fig, path):
    path = Path(path)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(path.with_suffix("." + ext), dpi=600, facecolor="white")


def clean_axes(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=4, width=0.8)
    ax.set_axisbelow(True)
    ax.grid(alpha=0.12, linewidth=0.6)


def qq_panel(ax, df, p_col, title, threshold):
    p = pd.to_numeric(df[p_col], errors="coerce")
    p = np.sort(p[(p > 0) & (p <= 1)].dropna().to_numpy())
    n = len(p)
    if not n:
        raise ValueError(f"No valid p-values available for {p_col}")
    rank = np.arange(1, n + 1)
    x = -np.log10((rank - 0.5) / n)
    y = -np.log10(p)
    # Pointwise order-statistic envelope under independent uniform null P-values.
    lo = -np.log10(beta.ppf(0.975, rank, n + 1 - rank))
    hi = -np.log10(beta.ppf(0.025, rank, n + 1 - rank))
    color = ADDITIVE if p_col == "p_g_linear" else NONLINEAR
    ax.fill_between(x, lo, hi, color="#B8BEC5", alpha=0.45,
                    linewidth=0, label="95% pointwise null envelope")
    ax.plot([0, x.max()], [0, x.max()], "--", color="#777777", lw=1)
    sig = p <= threshold
    ax.scatter(x[~sig], y[~sig], s=7, color=color, alpha=0.55,
               linewidths=0, rasterized=True)
    ax.scatter(x[sig], y[sig], s=22, color=color, edgecolors="white",
               linewidths=0.35, zorder=3)
    lam = genomic_inflation_lambda(p)
    ax.set(xlim=(0, x.max()*1.06), ylim=(0, max(y.max(), hi.max())*1.08),
           xlabel=r"Expected $-\log_{10}(P)$", ylabel=r"Observed $-\log_{10}(P)$",
           title=title)
    ax.text(0.04, 0.96, f"$\\lambda_{{GC}}$ = {lam:.3f}\nN = {n:,} SNPs",
            transform=ax.transAxes, va="top", fontsize=10)
    ax.legend(loc="upper left", bbox_to_anchor=(0, 0.83), frameon=False, fontsize=8)
    clean_axes(ax)
    return lam


def qqplot(df, p_col, out_path, title, threshold):
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(6, 5.5))
        lam = qq_panel(ax, df, p_col, title, threshold)
        fig.tight_layout()
        save_figure(fig, out_path)
        plt.close(fig)
    return lam


def association_scatter(results, out_path, threshold, suggestive):
    df = results.copy()
    for col in ("p_g_linear", "p_g2_poly"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
        df = df[df[col].gt(0) & df[col].le(1)]
    x = -np.log10(df["p_g_linear"])
    y = -np.log10(df["p_g2_poly"])
    a = df["p_g_linear"] <= threshold
    b = df["p_g2_poly"] <= threshold
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(8, 6.5))
        g, s = -np.log10(threshold), -np.log10(suggestive)
        for v, color, lw in [(s, SUGGESTIVE_LINE, 0.8), (g, GENOME_LINE, 1.1)]:
            ax.axvline(v, color=color, ls="--", lw=lw, alpha=0.75)
            ax.axhline(v, color=color, ls="--", lw=lw, alpha=0.75)
        for mask, color, label in [(~a & ~b, "#A5A5A5", "Neither"),
                                   (a & ~b, ADDITIVE, "Additive only"),
                                   (~a & b, NONLINEAR, "Nonlinear only"),
                                   (a & b, BOTH, "Both")]:
            bg = label == "Neither"
            ax.scatter(x[mask], y[mask], s=6 if bg else 30, color=color,
                       alpha=0.3 if bg else 0.95, linewidths=0 if bg else 0.4,
                       edgecolors="none" if bg else "white", rasterized=bg,
                       label=f"{label} ({mask.sum():,})", zorder=2 if bg else 4)
        # Label the strongest SNP per chromosome and significance category.
        # Cap labels for large real-data scans to keep the figure legible.
        if {"CHR", "SNP_ID"}.issubset(df.columns):
            leads = []
            for mask in (a & ~b, ~a & b, a & b):
                sub = df.loc[mask].copy()
                sub["score"] = np.maximum(x[mask], y[mask])
                leads.extend(sub.sort_values("score", ascending=False).drop_duplicates("CHR").head(4).index)
            for i, idx in enumerate(leads):
                ax.annotate(str(df.loc[idx, "SNP_ID"]), (x.loc[idx], y.loc[idx]),
                            xytext=(6 if x.loc[idx] < max(x.max(), g)*0.8 else -6, 7 + 8*(i%2)),
                            textcoords="offset points", fontsize=8,
                            ha="left" if x.loc[idx] < max(x.max(), g)*0.8 else "right",
                            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6))
        ax.set(xlim=(-0.2, max(x.max(), g, s)*1.12),
               ylim=(-0.2, max(y.max(), g, s)*1.12),
               xlabel=r"Additive association: $-\log_{10}(P)$",
               ylabel=r"Quadratic association: $-\log_{10}(P)$")
        ax.set_title("Additive versus nonlinear association", pad=48)
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2,
                  frameon=False, fontsize=9)
        clean_axes(ax)
        fig.tight_layout()
        save_figure(fig, out_path)
        plt.close(fig)


def pca_plot(pca, out_path):
    pcs = pca[["PC1", "PC2"]].apply(pd.to_numeric, errors="coerce")
    pcs = pcs[np.isfinite(pcs).all(axis=1)]
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(6.5, 5.5))
        ax.scatter(pcs.PC1, pcs.PC2, s=26, color=ADDITIVE, alpha=0.75,
                   edgecolors="white", linewidths=0.35)
        ax.set(xlabel="PC1", ylabel="PC2", title="Genetic population structure")
        ax.text(0.98, 0.98, f"N = {len(pcs):,} individuals", transform=ax.transAxes,
                ha="right", va="top", fontsize=10)
        clean_axes(ax)
        fig.tight_layout()
        save_figure(fig, out_path)
        plt.close(fig)


parser = argparse.ArgumentParser()
parser.add_argument("--config", required=True)
args = parser.parse_args()
config = json.load(open(args.config))
outdir = Path(config["outdir"])
(outdir / "plots").mkdir(parents=True, exist_ok=True)
results = pd.read_csv(outdir / "sumstats/combined_gwas.tsv.gz", sep="\t")
lambda_additive = manhattan(results, "p_g_linear", outdir / "plots/additive_manhattan.png",
                            "Additive GWAS", config["genomewide_threshold"], config["suggestive_threshold"])
lambda_nonlinear = manhattan(results, "p_g2_poly", outdir / "plots/nonlinear_manhattan.png",
                             "Nonlinear GWAS: quadratic term", config["genomewide_threshold"], config["suggestive_threshold"])
threshold = config["genomewide_threshold"]
lambda_additive_qq = qqplot(results, "p_g_linear", outdir / "plots/additive_qqplot.png", "Additive GWAS", threshold)
lambda_nonlinear_qq = qqplot(results, "p_g2_poly", outdir / "plots/nonlinear_qqplot.png", "Nonlinear GWAS", threshold)
lambda_compare = qqplot(results, "p_model_compare", outdir / "plots/model_comparison_qqplot.png", "Additive versus polynomial model comparison", threshold)
with plt.rc_context(STYLE):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5))
    qq_panel(axes[0], results, "p_g_linear", "A   Additive GWAS", threshold)
    qq_panel(axes[1], results, "p_g2_poly", "B   Nonlinear GWAS", threshold)
    fig.tight_layout()
    save_figure(fig, outdir / "plots/combined_qqplot.png")
    plt.close(fig)
association_scatter(results, outdir / "plots/additive_vs_nonlinear.png", threshold, config["suggestive_threshold"])
pca = pd.read_csv(outdir / "pca/phenotype_covariates_pcs.tsv", sep="\t")
if {"PC1", "PC2"}.issubset(pca.columns):
    pca_plot(pca, outdir / "plots/pca_pc1_pc2.png")
lambda_table = pd.DataFrame([
    {"test": "additive", "p_value_column": "p_g_linear", "lambda_gc": lambda_additive},
    {"test": "nonlinear_quadratic", "p_value_column": "p_g2_poly", "lambda_gc": lambda_nonlinear},
    {"test": "additive_vs_polynomial", "p_value_column": "p_model_compare", "lambda_gc": lambda_compare}
])
lambda_table.to_csv(outdir / "tables/genomic_inflation_factors.tsv", sep="\t", index=False)
