#!/usr/bin/env bash
# Local v3-main5 line: epi_integration clean → main5 snapshot → 06/05/04
# Does NOT overwrite NP_fastq-aligned v3_main5_v1 outputs.
set -euo pipefail

export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

VARIANT="v3_main5_v1_local"
SNAPSHOT="main5_v1_local"
MAIN5_REL="results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_${SNAPSHOT}.qs"
MAIN5="${REPO}/${MAIN5_REL}"
LOG="${REPO}/scripts/v3_main5_local_line.log"

STEP="${1:-all}"

run_snapshot() {
  echo "========== Build ${SNAPSHOT} from local epi_integration =========="
  (
    cd "${REPO}/epi_integration"
    export NP_MAIN5_SOURCE=local
    export NP_MAIN5_SNAPSHOT_ID="${SNAPSHOT}"
    pixi run --frozen Rscript scripts/23-subset_clean_main5_v1.R
  )
  [[ -f "$MAIN5" ]] || { echo "ERROR: missing $MAIN5"; exit 1; }
  echo "OK: $MAIN5"
}

run_da() {
  echo "========== 06-epithelial-da (${VARIANT}) =========="
  export NP_EPI_DA_VARIANT="${VARIANT}"
  export NP_EPI_DA_INPUT="../../${MAIN5_REL}"
  export NP_EPI_DA_OUT="../../results/epithelial_da_${VARIANT}"
  (cd "${REPO}/06-epithelial-da" && bash scripts/run_epi_da.sh)
}

run_program() {
  echo "========== 05-from-pathway-to-program (${VARIANT}) =========="
  export NP_EPI_PROGRAM_VARIANT="${VARIANT}"
  export NP_EPI_PROGRAM_INPUT="../../${MAIN5_REL}"
  bash "${REPO}/scripts/run_v3_main5_program.sh"
}

run_grn() {
  echo "========== 04-grn (${SNAPSHOT}) =========="
  export NP_EPI_VARIANT="${SNAPSHOT}"
  export NP_EPI_MODE=binary
  bash "${REPO}/scripts/run_v3_main5_grn.sh" all
}

{
  echo "[$(date -Iseconds)] start local v3-main5 line (step=${STEP})"
  case "$STEP" in
    snapshot) run_snapshot ;;
    da) run_snapshot; run_da ;;
    program) run_snapshot; run_program ;;
    grn) run_snapshot; run_grn ;;
    all)
      run_snapshot
      run_da
      run_program
      run_grn
      ;;
    *)
      echo "Usage: $0 [snapshot|da|program|grn|all]"
      exit 1
      ;;
  esac
  echo "[$(date -Iseconds)] DONE local v3-main5 line"
} 2>&1 | tee -a "$LOG"
