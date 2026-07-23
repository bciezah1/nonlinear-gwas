#!/usr/bin/env python3
# -*- coding: ascii -*-

import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--chr", required=True)
    parser.add_argument("--raw", required=True)
    parser.add_argument("--bim", required=True)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def build_base_design(pheno, config):
    outcome = config["outcome"]
    qcov = config["quantitative_covariates"]
    ccov = config["categorical_covariates"]
    pc_cols = [f"PC{i}" for i in range(1, config["n_pcs"] + 1)]

    needed = [outcome] + qcov + ccov + pc_cols
    base = pheno[needed].copy()

    for col in [outcome] + qcov + pc_cols:
        base[col] = pd.to_numeric(base[col], errors="coerce")

    parts = []
    numeric_cols = qcov + pc_cols
    if numeric_cols:
        parts.append(base[numeric_cols].astype(float))

    if ccov:
        cat = pd.get_dummies(
            base[ccov].astype(str),
            prefix=ccov,
            drop_first=True,
            dtype=float
        )
        parts.append(cat)

    if parts:
        x_base = pd.concat(parts, axis=1)
    else:
        x_base = pd.DataFrame(index=base.index)

    y = base[outcome].astype(float)
    return y, x_base


def fit_one_snp(y, x_base, genotype):
    model_df = pd.concat(
        [
            y.rename("Y"),
            x_base,
            genotype.rename("G")
        ],
        axis=1
    ).dropna()

    model_df["G2"] = model_df["G"] ** 2

    x0 = sm.add_constant(
        model_df[list(x_base.columns)],
        has_constant="add"
    )
    x1 = sm.add_constant(
        model_df[list(x_base.columns) + ["G"]],
        has_constant="add"
    )
    x2 = sm.add_constant(
        model_df[list(x_base.columns) + ["G", "G2"]],
        has_constant="add"
    )

    m0 = sm.OLS(model_df["Y"], x0).fit()
    m1 = sm.OLS(model_df["Y"], x1).fit()
    m2 = sm.OLS(model_df["Y"], x2).fit()

    if m2.ssr > 0 and m1.ssr >= m2.ssr:
        f_stat = ((m1.ssr - m2.ssr) / 1.0) / (m2.ssr / m2.df_resid)
        p_compare = stats.f.sf(f_stat, 1, m2.df_resid)
    else:
        p_compare = np.nan

    return model_df.shape[0], m0, m1, m2, p_compare


def main():
    args = parse_args()
    config = json.load(open(args.config))
    outdir = Path(config["outdir"])

    pheno = pd.read_csv(
        outdir / "work/06_verify_order/analysis_table_ordered.tsv",
        sep="\t",
        dtype={"FID": str, "IID": str}
    )

    y, x_base = build_base_design(pheno, config)
    ids = pheno[["FID", "IID"]].copy()

    bim = pd.read_csv(
        args.bim,
        sep=r"\s+",
        header=None,
        names=["CHR", "SNP_ID", "CM", "BP", "A1", "A2"],
        dtype={"SNP_ID": str}
    )
    bim_map = bim.set_index("SNP_ID")[["CHR", "BP", "A1", "A2"]].to_dict("index")

    raw_header = pd.read_csv(
        args.raw,
        sep=r"\s+",
        nrows=0
    )
    base_raw_cols = {"FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"}
    snp_cols = [col for col in raw_header.columns if col not in base_raw_cols]

    batch_size = int(config.get("scan_batch_size", 2000))
    min_genotype_count = int(config["gwas"]["min_genotype_count"])
    min_maf = float(config["gwas"]["maf"])
    min_call_rate = 1.0 - float(config["gwas"]["geno"])

    rows = []
    flow = {
        "CHR": args.chr,
        "input": len(snp_cols),
        "failed_call_rate": 0,
        "failed_maf": 0,
        "failed_genotype_count": 0,
        "failed_model": 0,
        "tested": 0
    }

    for start in range(0, len(snp_cols), batch_size):
        stop = min(start + batch_size, len(snp_cols))
        batch_snps = snp_cols[start:stop]

        print(
            f"[chr{args.chr}] Processing SNP columns "
            f"{start + 1}-{stop} / {len(snp_cols)}",
            flush=True
        )

        raw_batch = pd.read_csv(
            args.raw,
            sep=r"\s+",
            usecols=["FID", "IID"] + batch_snps,
            dtype={"FID": str, "IID": str}
        )

        batch = ids.merge(
            raw_batch,
            on=["FID", "IID"],
            how="left",
            sort=False
        )

        for raw_col in batch_snps:
            g = pd.to_numeric(batch[raw_col], errors="coerce")

            n_eligible = len(g)
            n_nonmissing = int(g.notna().sum())
            call_rate = (
                n_nonmissing / n_eligible
                if n_eligible > 0
                else np.nan
            )

            if pd.isna(call_rate) or call_rate < min_call_rate:
                flow["failed_call_rate"] += 1
                continue

            observed = g.dropna()
            allele_frequency = observed.mean() / 2.0
            maf = min(allele_frequency, 1.0 - allele_frequency)

            if pd.isna(maf) or maf < min_maf:
                flow["failed_maf"] += 1
                continue

            counts = observed.round().value_counts().to_dict()
            geno0 = int(counts.get(0, 0))
            geno1 = int(counts.get(1, 0))
            geno2 = int(counts.get(2, 0))
            min_count = min(geno0, geno1, geno2)

            if min_count < min_genotype_count:
                flow["failed_genotype_count"] += 1
                continue

            try:
                n_model, m0, m1, m2, p_compare = fit_one_snp(
                    y=y,
                    x_base=x_base,
                    genotype=g
                )
            except Exception:
                flow["failed_model"] += 1
                continue

            snp_id = raw_col.rsplit("_", 1)[0] if "_" in raw_col else raw_col
            meta = bim_map.get(
                snp_id,
                {
                    "CHR": args.chr,
                    "BP": np.nan,
                    "A1": np.nan,
                    "A2": np.nan
                }
            )

            rows.append({
                "CHR": meta["CHR"],
                "BP": meta["BP"],
                "SNP_ID": snp_id,
                "SNP_RAW": raw_col,
                "A1": meta["A1"],
                "A2": meta["A2"],
                "N_eligible": n_eligible,
                "N": n_model,
                "call_rate": call_rate,
                "MAF": maf,
                "geno0": geno0,
                "geno1": geno1,
                "geno2": geno2,
                "min_genotype_count": min_count,
                "beta_g_linear": m1.params.get("G", np.nan),
                "se_g_linear": m1.bse.get("G", np.nan),
                "p_g_linear": m1.pvalues.get("G", np.nan),
                "beta_g_poly": m2.params.get("G", np.nan),
                "se_g_poly": m2.bse.get("G", np.nan),
                "p_g_poly": m2.pvalues.get("G", np.nan),
                "beta_g2_poly": m2.params.get("G2", np.nan),
                "se_g2_poly": m2.bse.get("G2", np.nan),
                "p_g2_poly": m2.pvalues.get("G2", np.nan),
                "p_model_compare": p_compare,
                "r2_null": m0.rsquared,
                "r2_linear": m1.rsquared,
                "r2_poly": m2.rsquared,
                "adjr2_linear": m1.rsquared_adj,
                "adjr2_poly": m2.rsquared_adj,
                "delta_r2": m2.rsquared - m1.rsquared
            })
            flow["tested"] += 1

        del raw_batch
        del batch

    result = pd.DataFrame(rows)

    temporary_output = args.out + ".tmp"
    result.to_csv(
        temporary_output,
        sep="\t",
        index=False,
        compression="gzip"
    )
    os.replace(temporary_output, args.out)

    flow_path = (
        outdir /
        f"work/07_chr_scans/chr{args.chr}/variant_flow.tsv"
    )
    pd.DataFrame([flow]).to_csv(
        flow_path,
        sep="\t",
        index=False
    )


if __name__ == "__main__":
    main()
