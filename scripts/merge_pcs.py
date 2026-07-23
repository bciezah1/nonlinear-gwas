#!/usr/bin/env python3
import argparse,json
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(); p.add_argument("--config",required=True); a=p.parse_args()
c=json.load(open(a.config)); out=Path(c["outdir"]); step=out/"work/04_merge_pcs"; step.mkdir(parents=True,exist_ok=True)
ph=pd.read_csv(out/"work/02_prepare_samples/phenotype_clean.tsv",sep="\t",dtype={"FID":str,"IID":str})
pcs=pd.read_csv(out/"pca/pca.eigenvec",sep=r"\s+",dtype={"FID":str,"IID":str})
m=ph.merge(pcs,on=["FID","IID"],how="inner")
pc_cols=[f"PC{i}" for i in range(1,c["n_pcs"]+1)]
if any(x not in m.columns for x in pc_cols): raise ValueError("Missing expected PCs")
m.to_csv(step/"analysis_table.tsv",sep="\t",index=False,na_rep="NA")
m.to_csv(out/"pca/phenotype_covariates_pcs.tsv",sep="\t",index=False,na_rep="NA")
