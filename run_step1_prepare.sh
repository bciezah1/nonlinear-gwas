#!/usr/bin/env bash
set -euo pipefail

VERSION="1.0.0"

usage() {
  cat <<'EOF'
Usage:
  bash run_step1_prepare.sh \
    --bfile /path/to/geno_prefix \
    --pheno /path/to/pheno.tsv \
    --fid-column FID \
    --iid-column IID \
    --outcome TRAIT \
    --quantitative-covariates AGE \
    --categorical-covariates SEX,COHORT \
    --outdir /path/to/output
EOF
}

BFILE=""
PHENO=""
FID_COL=""
IID_COL=""
OUTCOME=""
Q_COVARS="none"
C_COVARS="none"
OUTDIR=""

N_PCS=10
PCA_MAF=0.05
PCA_GENO=0.02
PCA_MIND="none"
PCA_HWE=1e-6
PCA_LD_WINDOW=200
PCA_LD_STEP=50
PCA_LD_R2=0.2
GWAS_MAF=0.01
GWAS_GENO=0.05
MIN_GENO_COUNT=20
SCAN_BATCH_SIZE=2000
GW_THRESHOLD=5e-8
SUGGESTIVE_THRESHOLD=1e-5
THREADS=4
CHROMOSOMES="1-22"

ORIGINAL_COMMAND="$0 $*"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bfile) BFILE="$2"; shift 2 ;;
    --pheno) PHENO="$2"; shift 2 ;;
    --fid-column) FID_COL="$2"; shift 2 ;;
    --iid-column) IID_COL="$2"; shift 2 ;;
    --outcome) OUTCOME="$2"; shift 2 ;;
    --quantitative-covariates) Q_COVARS="$2"; shift 2 ;;
    --categorical-covariates) C_COVARS="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --n-pcs) N_PCS="$2"; shift 2 ;;
    --pca-maf) PCA_MAF="$2"; shift 2 ;;
    --pca-geno) PCA_GENO="$2"; shift 2 ;;
    --pca-mind) PCA_MIND="$2"; shift 2 ;;
    --pca-hwe) PCA_HWE="$2"; shift 2 ;;
    --pca-ld-window) PCA_LD_WINDOW="$2"; shift 2 ;;
    --pca-ld-step) PCA_LD_STEP="$2"; shift 2 ;;
    --pca-ld-r2) PCA_LD_R2="$2"; shift 2 ;;
    --gwas-maf) GWAS_MAF="$2"; shift 2 ;;
    --gwas-geno) GWAS_GENO="$2"; shift 2 ;;
    --min-genotype-count) MIN_GENO_COUNT="$2"; shift 2 ;;
    --scan-batch-size) SCAN_BATCH_SIZE="$2"; shift 2 ;;
    --genomewide-threshold) GW_THRESHOLD="$2"; shift 2 ;;
    --suggestive-threshold) SUGGESTIVE_THRESHOLD="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --chromosomes) CHROMOSOMES="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown argument: $1" >&2; usage; exit 1 ;;
  esac
done

for var in BFILE PHENO FID_COL IID_COL OUTCOME OUTDIR; do
  if [[ -z "${!var}" ]]; then
    echo "ERROR: Missing required argument: ${var}" >&2
    usage
    exit 1
  fi
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYDIR="${SCRIPT_DIR}/scripts"
OUTDIR="$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "${OUTDIR}")"

mkdir -p "${OUTDIR}"/{tables,plots,sumstats,pca,logs,reproduce,work}
LOG="${OUTDIR}/logs/step1_prepare.log"
exec > >(tee -a "${LOG}") 2>&1

echo "Nonlinear GWAS preprocessing ${VERSION}"
echo "Started: $(date '+%Y-%m-%d %H:%M:%S')"

python "${PYDIR}/prepare_run.py" \
  --bfile "${BFILE}" \
  --pheno "${PHENO}" \
  --fid-column "${FID_COL}" \
  --iid-column "${IID_COL}" \
  --outcome "${OUTCOME}" \
  --quantitative-covariates "${Q_COVARS}" \
  --categorical-covariates "${C_COVARS}" \
  --outdir "${OUTDIR}" \
  --n-pcs "${N_PCS}" \
  --pca-maf "${PCA_MAF}" \
  --pca-geno "${PCA_GENO}" \
  --pca-mind "${PCA_MIND}" \
  --pca-hwe "${PCA_HWE}" \
  --pca-ld-window "${PCA_LD_WINDOW}" \
  --pca-ld-step "${PCA_LD_STEP}" \
  --pca-ld-r2 "${PCA_LD_R2}" \
  --gwas-maf "${GWAS_MAF}" \
  --gwas-geno "${GWAS_GENO}" \
  --min-genotype-count "${MIN_GENO_COUNT}" \
  --scan-batch-size "${SCAN_BATCH_SIZE}" \
  --genomewide-threshold "${GW_THRESHOLD}" \
  --suggestive-threshold "${SUGGESTIVE_THRESHOLD}" \
  --threads "${THREADS}" \
  --chromosomes "${CHROMOSOMES}" \
  --pipeline-version "${VERSION}" \
  --command-line "${ORIGINAL_COMMAND}"

CONFIG="${OUTDIR}/reproduce/config_resolved.json"

run_step() {
  local step_name="$1"
  shift
  local step_dir="${OUTDIR}/work/${step_name}"
  local done_file="${step_dir}/.done"
  mkdir -p "${step_dir}"
  if [[ -e "${done_file}" ]]; then
    echo "[SKIP] ${step_name}"
    return
  fi
  echo "[RUN ] ${step_name}"
  "$@"
  touch "${done_file}"
}

run_step "01_validate_inputs" \
  python "${PYDIR}/validate_inputs.py" --config "${CONFIG}"

run_step "02_prepare_samples" \
  python "${PYDIR}/prepare_samples.py" --config "${CONFIG}"

run_step "03_pca_qc_prune" \
  bash "${PYDIR}/run_pca.sh" "${CONFIG}"

run_step "04_merge_pcs" \
  python "${PYDIR}/merge_pcs.py" --config "${CONFIG}"

run_step "05_gwas_qc" \
  bash "${PYDIR}/run_gwas_qc.sh" "${CONFIG}"

run_step "06_verify_order" \
  python "${PYDIR}/verify_sample_order.py" --config "${CONFIG}"

touch "${OUTDIR}/step1_prepare.done"

echo "Step 1 completed: $(date '+%Y-%m-%d %H:%M:%S')"
echo "Output directory: ${OUTDIR}"
echo "Ready for chromosome-parallel Step 2."
