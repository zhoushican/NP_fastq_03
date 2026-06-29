#!/usr/bin/env bash
# 按顺序运行 scripts/ 下全部分析脚本
# 用法:
#   bash scripts/run_all.sh              # 运行全部步骤
#   bash scripts/run_all.sh --from 2     # 从第 2 步开始（跳过 cNMF）
#   bash scripts/run_all.sh --only 3     # 只运行第 3 步
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

FROM_STEP=1
ONLY_STEP=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --from)
            FROM_STEP="$2"
            shift 2
            ;;
        --only)
            ONLY_STEP="$2"
            shift 2
            ;;
        -h|--help)
            cat <<'EOF'
用法:
  bash scripts/run_all.sh [--from N] [--only N]

步骤:
  1  cNMF (Python, cnmf 环境) — 耗时最长，可跳过若已有 data/ifnb_pbmc_cNMF/*.csv
  2  解读 cNMF part1 (R, default 环境)
  3  解读 cNMF part2 / GO 富集 (R, default 环境)
  4  通路活性 PROGENy (R, decoupler 环境)
  5  代谢通路活性 VISION (R, default 环境)
EOF
            exit 0
            ;;
        *)
            echo "未知参数: $1" >&2
            exit 1
            ;;
    esac
done

should_run() {
    local step="$1"
    if [[ -n "${ONLY_STEP}" ]]; then
        [[ "${step}" -eq "${ONLY_STEP}" ]]
        return
    fi
    [[ "${step}" -ge "${FROM_STEP}" ]]
}

run_step() {
    local step="$1"
    local name="$2"
    shift 2
    if should_run "${step}"; then
        echo ""
        echo "========== Step ${step}: ${name} =========="
        "$@"
        echo "========== Step ${step} 完成 =========="
    else
        echo "跳过 Step ${step}: ${name}"
    fi
}

if ! command -v pixi >/dev/null 2>&1; then
    echo "未找到 pixi，请先安装: https://pixi.sh" >&2
    exit 1
fi

echo "项目目录: ${ROOT}"
echo "安装/更新环境..."
pixi install --all

run_step 1 "cNMF" \
    pixi run -e cnmf python scripts/01-run_cNMF.py

run_step 2 "解读 cNMF (part1)" \
    pixi run Rscript scripts/02-interpret_cNMF_results_part1.R

run_step 3 "解读 cNMF (part2, GO 富集)" \
    pixi run Rscript scripts/02-interpret_cNMF_results_part2.R

run_step 4 "通路活性 (decoupleR / PROGENy)" \
    pixi run -e decoupler Rscript scripts/03-pathway_activity.R

run_step 5 "代谢通路活性 (VISION)" \
    pixi run Rscript scripts/04-metabolisum_activity.R

echo ""
echo "全部选定步骤已运行完成。"
