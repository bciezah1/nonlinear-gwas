#!/usr/bin/env bash
set -euo pipefail
CONFIG="$1"
readarray -t V < <(python - "$CONFIG" <<'PY'
import json,sys
c=json.load(open(sys.argv[1]))
print(c["bfile"]); print(c["outdir"]); print(c["threads"]); print(c["gwas"]["maf"]); print(c["gwas"]["geno"])
PY
)
BFILE="${V[0]}"; OUT="${V[1]}"; THREADS="${V[2]}"; MAF="${V[3]}"; GENO="${V[4]}"
STEP="${OUT}/work/05_gwas_qc"; mkdir -p "$STEP"
KEEP="${OUT}/work/02_prepare_samples/keep_samples.txt"
plink --bfile "$BFILE" --keep "$KEEP" --autosome --maf "$MAF" --geno "$GENO" --make-bed --threads "$THREADS" --out "$STEP/gwas_qc"
