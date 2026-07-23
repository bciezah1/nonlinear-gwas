#!/usr/bin/env bash
set -euo pipefail

CONFIG="$1"

readarray -t V < <(python - "$CONFIG" <<'PY'
import json
import sys

c = json.load(open(sys.argv[1]))
print(c["bfile"])
print(c["outdir"])
print(c["threads"])
print(c["n_pcs"])
print(c["pca"]["maf"])
print(c["pca"]["geno"])
print("none" if c["pca"]["mind"] is None else c["pca"]["mind"])
print(c["pca"]["hwe"])
print(c["pca"]["ld_window"])
print(c["pca"]["ld_step"])
print(c["pca"]["ld_r2"])
PY
)

BFILE="${V[0]}"
OUT="${V[1]}"
THREADS="${V[2]}"
NPCS="${V[3]}"
PMAF="${V[4]}"
PGENO="${V[5]}"
PMIND="${V[6]}"
PHWE="${V[7]}"
LDW="${V[8]}"
LDS="${V[9]}"
LDR2="${V[10]}"

STEP="${OUT}/work/03_pca_qc_prune"
KEEP="${OUT}/work/02_prepare_samples/keep_samples.txt"

mkdir -p "${STEP}" "${OUT}/pca" "${OUT}/tables"

echo "[INFO] Calculating pre-PCA sample and variant missingness."
plink \
  --bfile "${BFILE}" \
  --keep "${KEEP}" \
  --autosome \
  --missing \
  --threads "${THREADS}" \
  --out "${STEP}/pre_pca_missingness"

python - "${STEP}/pre_pca_missingness.imiss" "${OUT}/tables/pca_sample_missingness_summary.tsv" <<'PY'
import sys
import pandas as pd

imiss_path = sys.argv[1]
out_path = sys.argv[2]

df = pd.read_csv(imiss_path, sep=r"\s+")
summary = pd.DataFrame([{
    "n_samples": int(df.shape[0]),
    "min_F_MISS": float(df["F_MISS"].min()),
    "median_F_MISS": float(df["F_MISS"].median()),
    "mean_F_MISS": float(df["F_MISS"].mean()),
    "max_F_MISS": float(df["F_MISS"].max()),
    "n_F_MISS_gt_0.02": int((df["F_MISS"] > 0.02).sum()),
    "n_F_MISS_gt_0.05": int((df["F_MISS"] > 0.05).sum()),
    "n_F_MISS_gt_0.10": int((df["F_MISS"] > 0.10).sum())
}])
summary.to_csv(out_path, sep="\t", index=False)
print(summary.to_string(index=False))
PY

MIND_ARGS=()
if [[ "${PMIND}" != "none" ]]; then
  MIND_ARGS=(--mind "${PMIND}")
  echo "[INFO] Applying PCA sample missingness filter: --mind ${PMIND}"
else
  echo "[WARN] PCA sample missingness filtering is disabled."
fi

set +e
plink \
  --bfile "${BFILE}" \
  --keep "${KEEP}" \
  --autosome \
  --maf "${PMAF}" \
  --geno "${PGENO}" \
  "${MIND_ARGS[@]}" \
  --hwe "${PHWE}" \
  --make-bed \
  --threads "${THREADS}" \
  --out "${STEP}/pca_qc"
PLINK_STATUS=$?
set -e

if [[ ${PLINK_STATUS} -ne 0 ]]; then
  if [[ -s "${STEP}/pca_qc.irem" ]]; then
    N_REMOVED=$(wc -l < "${STEP}/pca_qc.irem")
    N_KEEP=$(wc -l < "${KEEP}")
    if [[ "${N_REMOVED}" -ge "${N_KEEP}" ]]; then
      cat >&2 <<EOF
ERROR: PCA QC removed all ${N_KEEP} matched participants.

The most likely cause is the PCA sample missingness threshold:
  --pca-mind ${PMIND}

Review:
  ${OUT}/tables/pca_sample_missingness_summary.tsv
  ${STEP}/pre_pca_missingness.imiss

For genotype datasets created by merging cohorts or batches, per-sample
missingness can exceed 2 percent even when the data are usable.

Run the pipeline with a NEW output directory and:
  --pca-mind none

The pipeline does not automatically relax this threshold.
EOF
    fi
  fi
  exit "${PLINK_STATUS}"
fi

plink \
  --bfile "${STEP}/pca_qc" \
  --indep-pairwise "${LDW}" "${LDS}" "${LDR2}" \
  --threads "${THREADS}" \
  --out "${STEP}/pca_prune"

plink \
  --bfile "${STEP}/pca_qc" \
  --extract "${STEP}/pca_prune.prune.in" \
  --pca "${NPCS}" header tabs \
  --threads "${THREADS}" \
  --out "${OUT}/pca/pca"
