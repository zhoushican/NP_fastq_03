#!/usr/bin/env bash
# Formal v3-main5 GRN: metacell (sample×parent) → pySCENIC → downstream regulon screens
set -euo pipefail

export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MOD="${REPO}/04-grn"

export NP_EPI_VARIANT="${NP_EPI_VARIANT:-main5_v1}"
export NP_EPI_MODE="${NP_EPI_MODE:-binary}"
export CORES="${CORES:-10}"
LOG="${REPO}/scripts/grn_${NP_EPI_VARIANT}.log"

{
  echo "[$(date -Iseconds)] start GRN ${NP_EPI_VARIANT} (mode=${NP_EPI_MODE})"
  echo "input: ${REPO}/results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_${NP_EPI_VARIANT}.qs"
  cd "$MOD"
  pixi install --frozen 2>/dev/null || pixi install
  bash scripts/run_epi_main.sh "${1:-all}"
  echo "[$(date -Iseconds)] DONE GRN"
} 2>&1 | tee -a "$LOG"
