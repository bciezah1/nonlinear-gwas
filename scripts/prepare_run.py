#!/usr/bin/env python3
import argparse, json, hashlib, os, platform, subprocess
from pathlib import Path
from datetime import datetime

def csv_list(x):
    if x is None or x.strip().lower() in {"", "none"}:
        return []
    return [i.strip() for i in x.split(",") if i.strip()]

p = argparse.ArgumentParser()
for arg in ["bfile","pheno","fid-column","iid-column","outcome","quantitative-covariates",
            "categorical-covariates","outdir","n-pcs","pca-maf","pca-geno","pca-mind",
            "pca-hwe","pca-ld-window","pca-ld-step","pca-ld-r2","gwas-maf","gwas-geno",
            "min-genotype-count","genomewide-threshold","suggestive-threshold","threads","scan-batch-size",
            "chromosomes","pipeline-version","command-line"]:
    p.add_argument("--"+arg, required=True)
a = p.parse_args()

outdir = Path(a.outdir).resolve()
cfg = {
    "pipeline_version": a.pipeline_version,
    "created_at": datetime.now().isoformat(),
    "bfile": str(Path(a.bfile).resolve()),
    "pheno": str(Path(a.pheno).resolve()),
    "fid_column": a.fid_column,
    "iid_column": a.iid_column,
    "outcome": a.outcome,
    "quantitative_covariates": csv_list(a.quantitative_covariates),
    "categorical_covariates": csv_list(a.categorical_covariates),
    "outdir": str(outdir),
    "n_pcs": int(a.n_pcs),
    "pca": {
        "maf": float(a.pca_maf), "geno": float(a.pca_geno), "mind": None if a.pca_mind.strip().lower() == "none" else float(a.pca_mind),
        "hwe": float(a.pca_hwe), "ld_window": int(a.pca_ld_window),
        "ld_step": int(a.pca_ld_step), "ld_r2": float(a.pca_ld_r2)
    },
    "gwas": {
        "maf": float(a.gwas_maf), "geno": float(a.gwas_geno),
        "min_genotype_count": int(a.min_genotype_count)
    },
    "genomewide_threshold": float(a.genomewide_threshold),
    "suggestive_threshold": float(a.suggestive_threshold),
    "threads": int(a.threads),
    "scan_batch_size": int(a.scan_batch_size),
    "chromosomes": a.chromosomes,
    "missing_value": "NA",
    "relatedness_modeled": False,
    "genotype_imputation": False,
    "primary_nonlinear_statistic": "p_g2_poly",
    "genotype_parameterization": "G2 = G ** 2"
}
stable = dict(cfg)
stable.pop("created_at", None)
config_hash = hashlib.sha256(json.dumps(stable, sort_keys=True).encode()).hexdigest()

rep = outdir / "reproduce"
rep.mkdir(parents=True, exist_ok=True)
config_path = rep / "config_resolved.json"
hash_path = rep / "config_hash.txt"

if config_path.exists() and hash_path.exists():
    old_hash = hash_path.read_text().strip()
    if old_hash != config_hash:
        raise SystemExit(
            "ERROR: Existing output directory was created with a different configuration.\n"
            "Choose a new --outdir to protect reproducibility."
        )
else:
    config_path.write_text(json.dumps(cfg, indent=2) + "\n")
    hash_path.write_text(config_hash + "\n")
    (rep / "command_used.txt").write_text(a.command_line + "\n")
    (rep / "pipeline_version.txt").write_text(a.pipeline_version + "\n")
    (rep / "model_formulas.txt").write_text(
        "Null: PHENO ~ quantitative_covariates + categorical_covariates + PCs\n"
        "Additive: PHENO ~ quantitative_covariates + categorical_covariates + PCs + G\n"
        "Polynomial: PHENO ~ quantitative_covariates + categorical_covariates + PCs + G + G2\n"
    )
    versions = [
        f"Python\t{platform.python_version()}",
        f"Platform\t{platform.platform()}",
    ]
    try:
        versions.append("PLINK\t" + subprocess.check_output(["plink","--version"], text=True, stderr=subprocess.STDOUT).splitlines()[0])
    except Exception:
        versions.append("PLINK\tunavailable")
    (rep / "software_versions.txt").write_text("\n".join(versions) + "\n")
