#!/usr/bin/env bash
# NP epithelial: cNMF programs + PROGENy pathway + optional metabolism (VISION)
#
# Usage:
#   bash scripts/run_np_program.sh              # all steps
#   bash scripts/run_np_program.sh 04           # PROGENy only (fast)
#   bash scripts/run_np_program.sh 00 04        # export + pathway

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="${HOME}/.pixi/bin:${PATH}"

step_00() { echo "========== 00 export =========="; pixi run Rscript scripts/00-export_for_cnmf.R; }
step_01() { echo "========== 01 cNMF =========="; pixi run -e cnmf python scripts/01-run_cNMF_np.py; }
step_02() { echo "========== 02 cNMF interpret part1 =========="; pixi run Rscript scripts/02-interpret_cNMF_part1.R; }
step_03() { echo "========== 03 cNMF interpret part2 =========="; pixi run Rscript scripts/02-interpret_cNMF_part2.R; }
step_04() { echo "========== 04 PROGENy =========="; pixi run -e decoupler Rscript scripts/03-pathway_activity_np.R; }
step_05() { echo "========== 05 metabolism =========="; pixi run Rscript scripts/04-metabolism_activity_np.R; }

usage() {
  cat <<'EOF'
NP 上皮 gene program / pathway 分析

  bash scripts/run_np_program.sh              # 00-05 全流程
  bash scripts/run_np_program.sh 04           # 仅 PROGENy（推荐先跑，快）
  bash scripts/run_np_program.sh 00 01 02       # export + cNMF + 解读 part1

步骤: 00 export | 01 cNMF | 02 interpret1 | 03 interpret2/GO | 04 PROGENy | 05 metabolism

输出: results/epithelial_program/
环境变量 (cNMF): CNMF_K, CNMF_WORKERS, CNMF_COMPONENTS
EOF
}

if ! command -v pixi >/dev/null 2>&1; then
  echo "未找到 pixi" >&2
  exit 1
fi

pixi install --all

if [[ $# -eq 0 ]]; then
  step_00
  step_01
  step_02
  step_03
  step_04
  step_05
  echo ""
  echo "Done: run_np_program (all)"
  exit 0
fi

for arg in "$@"; do
  case "$arg" in
    -h|--help|help) usage; exit 0 ;;
    00|export) step_00 ;;
    01|cnmf) step_01 ;;
    02|interpret1|cnmf1) step_02 ;;
    03|interpret2|go|cnmf2) step_03 ;;
    04|pathway|progeny) step_04 ;;
    05|metabolism) step_05 ;;
    *)
      echo "Unknown step: $arg" >&2
      usage
      exit 1
      ;;
  esac
done

echo ""
echo "Done: run_np_program ($*)"
