#!/usr/bin/env bash
# NP epi_main: proportion + miloR + Augur + pseudobulk edgeR
#
# Usage:
#   bash scripts/run_epi_da.sh           # all steps
#   bash scripts/run_epi_da.sh 02          # miloR only
#   bash scripts/run_epi_da.sh 03 04     # Augur + pseudobulk

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="${HOME}/.pixi/bin:${PATH}"

run_step() {
  local n="$1"
  shift
  echo ""
  echo "========== epi_da ${n} =========="
  "$@"
}

step_01() { run_step "01 proportion" pixi run Rscript scripts/01-proportion.R; }
step_02() { run_step "02 miloR" pixi run Rscript scripts/02-miloR_DA.R; }
step_03() { run_step "03 Augur" pixi run Rscript scripts/03-Augur.R; }
step_04() { run_step "04 pseudobulk" pixi run Rscript scripts/04-pseudobulk_DE.R; }

usage() {
  cat <<'EOF'
NP 上皮三分组差异分析

  bash scripts/run_epi_da.sh              # 01-04 全流程
  bash scripts/run_epi_da.sh 02           # 仅 miloR
  bash scripts/run_epi_da.sh 03 04        # Augur + pseudobulk

输出: results/epithelial_da_v3_main5_v1/{proportion,miloR,augur,pseudobulk}/
  (override via NP_EPI_DA_OUT / NP_EPI_DA_INPUT / NP_EPI_DA_VARIANT)
EOF
}

if [[ $# -eq 0 ]]; then
  step_01
  step_02
  step_03
  step_04
  echo ""
  echo "Done: run_epi_da (all)"
  exit 0
fi

for arg in "$@"; do
  case "$arg" in
    -h|--help|help) usage; exit 0 ;;
    01|proportion) step_01 ;;
    02|milo) step_02 ;;
    03|augur) step_03 ;;
    04|pseudobulk|pb) step_04 ;;
    *)
      echo "Unknown step: $arg" >&2
      usage
      exit 1
      ;;
  esac
done

echo ""
echo "Done: run_epi_da ($*)"
