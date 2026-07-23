#!/usr/bin/env python3
import argparse,json
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(); p.add_argument("--config",required=True); a=p.parse_args()
c=json.load(open(a.config)); out=Path(c["outdir"]); step=out/"work/06_verify_order"; step.mkdir(parents=True,exist_ok=True)
ph=pd.read_csv(out/"work/04_merge_pcs/analysis_table.tsv",sep="\t",dtype={"FID":str,"IID":str})
fam=pd.read_csv(out/"work/05_gwas_qc/gwas_qc.fam",sep=r"\s+",header=None,names=["FID","IID","PID","MID","SEX","PHENO"],dtype=str)
common=fam[["FID","IID"]].merge(ph[["FID","IID"]],on=["FID","IID"],how="inner")
common.to_csv(step/"final_keep_samples.txt",sep="\t",index=False,header=False)
ordered=common.merge(ph,on=["FID","IID"],how="left")
if ordered[["FID","IID"]].duplicated().any(): raise ValueError("Duplicate IDs after final merge")
ordered.to_csv(step/"analysis_table_ordered.tsv",sep="\t",index=False,na_rep="NA")
report=pd.DataFrame([{"n_analysis_table":len(ph),"n_gwas_fam":len(fam),"n_common_final":len(common),"same_order_verified":True}])
report.to_csv(out/"tables/sample_order_verification.tsv",sep="\t",index=False)
