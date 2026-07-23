#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  bash run_step2_chr.sh \
    --outdir /path/to/braak_run01 \
    --chr 1
EOF
}

OUTDIR=""
CHR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir) OUTDIR="$2"; shift 2 ;;
    --chr) CHR="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown argument: $1" >&2; usage; exit 1 ;;
  esac
done

if [[ -z "${OUTDIR}" || -z "${CHR}" ]]; then
  echo "ERROR: --outdir and --chr are required." >&2
  usage
  exit 1
fi

if ! [[ "${CHR}" =~ ^([1-9]|1[0-9]|2[0-2])$ ]]; then
  echo "ERROR: --chr must be an integer from 1 to 22." >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYDIR="${SCRIPT_DIR}/scripts"
OUTDIR="$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "${OUTDIR}")"

if [[ ! -e "${OUTDIR}/step1_prepare.done" ]]; then
  echo "ERROR: Step 1 is not complete: ${OUTDIR}/step1_prepare.done is missing." >&2
  exit 1
fi

CONFIG="${OUTDIR}/reproduce/config_resolved.json"
if [[ ! -s "${CONFIG}" ]]; then
  echo "ERROR: Missing configuration: ${CONFIG}" >&2
  exit 1
fi

THREADS=$(python - "${CONFIG}" <<'PY'
import json
import sys
config = json.load(open(sys.argv[1]))
print(config["threads"])
PY
)

SHARED="${OUTDIR}/shared"
mkdir -p "${SHARED}" "${OUTDIR}/logs" "${OUTDIR}/work/07_chr_scans"

ln -sfn "${OUTDIR}/work/05_gwas_qc/gwas_qc.bed" "${SHARED}/gwas_qc.bed"
ln -sfn "${OUTDIR}/work/05_gwas_qc/gwas_qc.bim" "${SHARED}/gwas_qc.bim"
ln -sfn "${OUTDIR}/work/05_gwas_qc/gwas_qc.fam" "${SHARED}/gwas_qc.fam"
ln -sfn "${OUTDIR}/work/06_verify_order/analysis_table_ordered.tsv" "${SHARED}/analysis_table_ordered.tsv"
ln -sfn "${OUTDIR}/work/06_verify_order/final_keep_samples.txt" "${SHARED}/final_keep_samples.txt"
ln -sfn "${CONFIG}" "${SHARED}/config_resolved.json"

for required in \
  "${SHARED}/gwas_qc.bed" \
  "${SHARED}/gwas_qc.bim" \
  "${SHARED}/gwas_qc.fam" \
  "${SHARED}/analysis_table_ordered.tsv" \
  "${SHARED}/final_keep_samples.txt" \
  "${SHARED}/config_resolved.json"
do
  if [[ ! -e "${required}" ]]; then
    echo "ERROR: Required shared input is unavailable: ${required}" >&2
    exit 1
  fi
done

CHR_DIR="${OUTDIR}/work/07_chr_scans/chr${CHR}"
DONE_FILE="${CHR_DIR}/.done"
mkdir -p "${CHR_DIR}"

if [[ -e "${DONE_FILE}" ]]; then
  echo "[SKIP] Chromosome ${CHR} already completed."
  exit 0
fi

rm -f \
  "${CHR_DIR}/chr${CHR}.raw" \
  "${CHR_DIR}/chr${CHR}_gwas.tsv.gz.tmp"

echo "[RUN ] chr${CHR} PLINK subset"
plink \
  --bfile "${SHARED}/gwas_qc" \
  --chr "${CHR}" \
  --keep "${SHARED}/final_keep_samples.txt" \
  --make-bed \
  --threads "${THREADS}" \
  --out "${CHR_DIR}/chr${CHR}" \
  > "${OUTDIR}/logs/chr${CHR}_subset.log" 2>&1

for suffix in bed bim fam; do
  if [[ ! -s "${CHR_DIR}/chr${CHR}.${suffix}" ]]; then
    echo "ERROR: Missing chromosome subset file: chr${CHR}.${suffix}" >&2
    exit 1
  fi
done

echo "[RUN ] chr${CHR} dosage export"
plink \
  --bfile "${CHR_DIR}/chr${CHR}" \
  --recode A \
  --threads "${THREADS}" \
  --out "${CHR_DIR}/chr${CHR}" \
  > "${OUTDIR}/logs/chr${CHR}_raw.log" 2>&1

if [[ ! -s "${CHR_DIR}/chr${CHR}.raw" ]]; then
  echo "ERROR: Chromosome RAW export failed for chr${CHR}." >&2
  exit 1
fi

echo "[RUN ] chr${CHR} association scan"
python "${PYDIR}/scan_chromosome.py" \
  --config "${CONFIG}" \
  --chr "${CHR}" \
  --raw "${CHR_DIR}/chr${CHR}.raw" \
  --bim "${CHR_DIR}/chr${CHR}.bim" \
  --out "${CHR_DIR}/chr${CHR}_gwas.tsv.gz"

if [[ ! -s "${CHR_DIR}/chr${CHR}_gwas.tsv.gz" ]]; then
  echo "ERROR: Missing chromosome GWAS result for chr${CHR}." >&2
  exit 1
fi

if [[ ! -s "${CHR_DIR}/variant_flow.tsv" ]]; then
  echo "ERROR: Missing variant flow summary for chr${CHR}." >&2
  exit 1
fi

rm -f "${CHR_DIR}/chr${CHR}.raw"
touch "${DONE_FILE}"

echo "[DONE] Chromosome ${CHR} completed successfully."
