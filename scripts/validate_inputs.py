#!/usr/bin/env python3
import argparse, json, hashlib
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("--config", required=True)
a=p.parse_args()
cfg=json.load(open(a.config))
out=Path(cfg["outdir"])
rows=[]

def sha256(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

for suffix in [".bed",".bim",".fam"]:
    path=Path(cfg["bfile"]+suffix)
    if not path.exists():
        raise FileNotFoundError(path)
    rows.append({"type":"genotype","path":str(path),"size_bytes":path.stat().st_size,"sha256":sha256(path)})
pheno=Path(cfg["pheno"])
if not pheno.exists():
    raise FileNotFoundError(pheno)
rows.append({"type":"phenotype","path":str(pheno),"size_bytes":pheno.stat().st_size,"sha256":sha256(pheno)})

df=pd.read_csv(pheno, sep="\t", dtype=str, na_values=["NA"])
required=[cfg["fid_column"],cfg["iid_column"],cfg["outcome"]] + cfg["quantitative_covariates"] + cfg["categorical_covariates"]
missing=[c for c in required if c not in df.columns]
if missing:
    raise ValueError("Missing phenotype columns: "+", ".join(missing))
if df[[cfg["fid_column"],cfg["iid_column"]]].duplicated().any():
    raise ValueError("Duplicate phenotype FID/IID pairs detected")
pd.DataFrame(rows).to_csv(out/"reproduce/input_manifest.tsv", sep="\t", index=False)
