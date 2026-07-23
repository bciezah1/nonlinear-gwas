#!/usr/bin/env bash
set -euo pipefail

VERSION="1.0.0"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'USAGE'
Nonlinear GWAS pipeline

Usage:
  bash run_nonlinear_gwas.sh prepare [arguments]
  bash run_nonlinear_gwas.sh chromosome --outdir RUN_DIR --chr CHR
  bash run_nonlinear_gwas.sh finalize --outdir RUN_DIR
  bash run_nonlinear_gwas.sh status --outdir RUN_DIR

Prepare required arguments:
  --bfile PATH_PREFIX
  --pheno FILE.tsv
  --fid-column NAME
  --iid-column NAME
  --outcome NAME
  --outdir RUN_DIR

Prepare covariate arguments:
  --quantitative-covariates AGE,EDUCATION
  --categorical-covariates SEX,COHORT

Use "none" when a covariate group is absent.

The genetic terms are added automatically:
  Additive model:   outcome ~ covariates + PCs + G
  Polynomial model: outcome ~ covariates + PCs + G + G2
USAGE
}

if [[ $# -lt 1 ]]; then
  usage
  exit 1
fi

COMMAND="$1"
shift

case "${COMMAND}" in
  prepare)
    exec bash "${SCRIPT_DIR}/run_step1_prepare.sh" "$@"
    ;;
  chromosome)
    exec bash "${SCRIPT_DIR}/run_step2_chr.sh" "$@"
    ;;
  finalize)
    exec bash "${SCRIPT_DIR}/run_step3_finalize.sh" "$@"
    ;;
  status)
    exec bash "${SCRIPT_DIR}/scripts/check_status.sh" "$@"
    ;;
  --version|-V)
    echo "Nonlinear GWAS pipeline v${VERSION}"
    ;;
  -h|--help)
    usage
    ;;
  *)
    echo "ERROR: Unknown command: ${COMMAND}" >&2
    usage
    exit 1
    ;;
esac
