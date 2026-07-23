#!/usr/bin/env bash
set -euo pipefail

OUTDIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir) OUTDIR="$2"; shift 2 ;;
    -h|--help) echo "Usage: bash check_status.sh --outdir RUN_DIR"; exit 0 ;;
    *) echo "ERROR: Unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ -n "${OUTDIR}" ]] || { echo "ERROR: --outdir is required." >&2; exit 1; }
OUTDIR="$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "${OUTDIR}")"
CONFIG="${OUTDIR}/reproduce/config_resolved.json"

if [[ -e "${OUTDIR}/step1_prepare.done" ]]; then
  echo "Step 1: complete"
else
  echo "Step 1: incomplete"
fi

if [[ ! -s "${CONFIG}" ]]; then
  echo "Configuration: missing"
  exit 0
fi

CHROMS="$(python - "${CONFIG}" <<'PY'
import json
import sys
v = json.load(open(sys.argv[1]))["chromosomes"]
if v == "1-22":
    print(" ".join(str(i) for i in range(1, 23)))
else:
    print(" ".join(x.strip() for x in v.split(",") if x.strip()))
PY
)"

complete=0
incomplete=0
for chr in ${CHROMS}; do
  d="${OUTDIR}/work/07_chr_scans/chr${chr}"
  if [[ -e "${d}/.done" && -s "${d}/chr${chr}_gwas.tsv.gz" && -s "${d}/variant_flow.tsv" ]]; then
    echo "chr${chr}: complete"
    complete=$((complete + 1))
  else
    echo "chr${chr}: incomplete"
    incomplete=$((incomplete + 1))
  fi
done

echo "Chromosomes complete: ${complete}"
echo "Chromosomes incomplete: ${incomplete}"

if [[ -e "${OUTDIR}/step3_finalize.done" ]]; then
  echo "Step 3: complete"
else
  echo "Step 3: not finalized"
fi
