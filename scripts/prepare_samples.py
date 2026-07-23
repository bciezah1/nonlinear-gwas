#!/usr/bin/env python3
import argparse, json
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser(); p.add_argument("--config",required=True); a=p.parse_args()
cfg=json.load(open(a.config)); out=Path(cfg["outdir"]); step=out/"work/02_prepare_samples"; step.mkdir(parents=True,exist_ok=True)

ph=pd.read_csv(cfg["pheno"],sep="\t",dtype=str,na_values=["NA"])
fid,iid=cfg["fid_column"],cfg["iid_column"]
needed=[fid,iid,cfg["outcome"]]+cfg["quantitative_covariates"]+cfg["categorical_covariates"]
ph=ph[needed].copy()
ph=ph.rename(columns={fid:"FID",iid:"IID"})
ph["FID"]=ph["FID"].astype(str).str.strip(); ph["IID"]=ph["IID"].astype(str).str.strip()

for c in [cfg["outcome"]]+cfg["quantitative_covariates"]:
    ph[c]=pd.to_numeric(ph[c],errors="coerce")

before=len(ph)
missing_trait=ph[cfg["outcome"]].isna()
missing_cov=ph[cfg["quantitative_covariates"]+cfg["categorical_covariates"]].isna().any(axis=1) if (cfg["quantitative_covariates"]+cfg["categorical_covariates"]) else pd.Series(False,index=ph.index)
ph_clean=ph.loc[~missing_trait & ~missing_cov].copy()

fam=pd.read_csv(cfg["bfile"]+".fam",sep=r"\s+",header=None,names=["FID","IID","PID","MID","SEX","PHENO"],dtype=str)
fam["FID"]=fam["FID"].str.strip(); fam["IID"]=fam["IID"].str.strip()

merged=ph_clean.merge(fam[["FID","IID"]],on=["FID","IID"],how="inner")
merged.to_csv(step/"phenotype_clean.tsv",sep="\t",index=False,na_rep="NA")
merged[["FID","IID"]].to_csv(step/"keep_samples.txt",sep="\t",index=False,header=False)

summary=pd.DataFrame([{
    "n_pheno_input":before,
    "n_removed_missing_trait":int(missing_trait.sum()),
    "n_removed_missing_covariates":int((~missing_trait & missing_cov).sum()),
    "n_pheno_complete":len(ph_clean),
    "n_genotype_fam":len(fam),
    "n_common_samples":len(merged)
}])
summary.to_csv(out/"tables/sample_matching_summary.tsv",sep="\t",index=False)
