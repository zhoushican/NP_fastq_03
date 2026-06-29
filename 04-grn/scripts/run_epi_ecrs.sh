#!/usr/bin/env bash
# ECRSwNP-focused re-analysis using existing pySCENIC regulons (no re-run of step 01/02).
#
# Usage:
#   bash scripts/run_epi_ecrs.sh              # ECRSwNP vs control (default)
#   bash scripts/run_epi_ecrs.sh ecrs       # same
#   bash scripts/run_epi_ecrs.sh ecrs_vs_necrs   # ECRSwNP vs nECRSwNP
#   bash scripts/run_epi_ecrs.sh 04b          # single step

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="${HOME}/.pixi/bin:${PATH}"

run_step() {
  local n="$1"
  shift
  echo ""
  echo "========== ECRSwNP ${n} =========="
  "$@"
}

step_00() {
  run_step "00 attach endotype" pixi run Rscript scripts/00-attach_np_endotype.R
}

run_downstream() {
  local mode="$1"
  local step="${2:-all}"
  export NP_EPI_MODE="$mode"
  echo "NP_EPI_MODE=${NP_EPI_MODE}"

  case "$step" in
    all)
      run_step "04a" pixi run Rscript scripts/04-hypothesis_driven_partI_epi_main.R
      run_step "04b" pixi run Rscript scripts/04-hypothesis_driven_partII_epi_main.R
      run_step "04c" pixi run Rscript scripts/04-hypothesis_driven_partIII_epi_main.R
      run_step "04d" pixi run Rscript scripts/04-hypothesis_driven_partIV_epi_main.R
      run_step "05" pixi run Rscript scripts/05-cell_type_specific_regulon_epi_main.R
      run_step "06" pixi run Rscript scripts/06-screen_TFs_for_given_target_epi_main.R
      ;;
    04a) run_step "04a" pixi run Rscript scripts/04-hypothesis_driven_partI_epi_main.R ;;
    04b) run_step "04b" pixi run Rscript scripts/04-hypothesis_driven_partII_epi_main.R ;;
    04c) run_step "04c" pixi run Rscript scripts/04-hypothesis_driven_partIII_epi_main.R ;;
    04d) run_step "04d" pixi run Rscript scripts/04-hypothesis_driven_partIV_epi_main.R ;;
    05) run_step "05" pixi run Rscript scripts/05-cell_type_specific_regulon_epi_main.R ;;
    06) run_step "06" pixi run Rscript scripts/06-screen_TFs_for_given_target_epi_main.R ;;
    *)
      echo "Unknown step: $step" >&2
      exit 1
      ;;
  esac
}

usage() {
  cat <<'EOF'
ECRSwNP 三分组上皮 GRN 下游分析（复用已有 regulon）

  bash scripts/run_epi_ecrs.sh                 # 00 + ECRSwNP vs control 全流程
  bash scripts/run_epi_ecrs.sh ecrs_vs_necrs   # ECRSwNP vs nECRSwNP
  bash scripts/run_epi_ecrs.sh ecrs 04b        # 只跑 GSEA

输出:
  results/grn/np_epi_main_endotype_qc/
  results/grn/np_epi_main_ecrs_after_pyscenic/
  results/grn/np_epi_main_ecrs_vs_necrs_after_pyscenic/
EOF
}

ARG1="${1:-ecrs}"
ARG2="${2:-all}"

case "$ARG1" in
  -h|--help|help) usage ;;
  ecrs|ecrs_vs_necrs)
    step_00
    run_downstream "$ARG1" "$ARG2"
    ;;
  04a|04b|04c|04d|05|06)
    step_00
    run_downstream "ecrs" "$ARG1"
    ;;
  *)
    step_00
    run_downstream "ecrs" "$ARG1"
    ;;
esac

echo ""
echo "Done: run_epi_ecrs (${ARG1} ${ARG2})"
