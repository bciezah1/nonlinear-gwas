#!/usr/bin/env bash
set -euo pipefail
OUTDIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir) OUTDIR="$2"; shift 2 ;;
    -h|--help) echo "Usage: bash run_step3_finalize.sh --outdir /path/to/run"; exit 0 ;;
    *) echo "ERROR: Unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ -n "$OUTDIR" ]] || { echo "ERROR: --outdir is required" >&2; exit 1; }
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTDIR="$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$OUTDIR")"
CONFIG="$OUTDIR/reproduce/config_resolved.json"
[[ -e "$OUTDIR/step1_prepare.done" ]] || { echo "ERROR: Step 1 is not complete" >&2; exit 1; }
[[ -s "$CONFIG" ]] || { echo "ERROR: Missing config: $CONFIG" >&2; exit 1; }
mkdir -p "$OUTDIR"/{tables,plots,sumstats,logs,work/08_merge_results,work/09_make_plots,work/10_finalize}
exec > >(tee -a "$OUTDIR/logs/step3_finalize.log") 2>&1
run_step(){ local s="$1"; shift; local d="$OUTDIR/work/$s/.done"; if [[ -e "$d" ]]; then echo "[SKIP] $s"; else echo "[RUN ] $s"; "$@"; touch "$d"; fi; }
run_step 08_merge_results python "$SCRIPT_DIR/scripts/merge_available_results.py" --config "$CONFIG"
run_step 09_make_plots python "$SCRIPT_DIR/scripts/make_plots.py" --config "$CONFIG"
run_step 10_finalize python "$SCRIPT_DIR/scripts/finalize_run.py" --config "$CONFIG"
touch "$OUTDIR/step3_finalize.done" "$OUTDIR/pipeline.done"
echo "Step 3 completed successfully."
