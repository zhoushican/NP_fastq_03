#!/usr/bin/env bash
# 在项目根目录运行: bash scripts/run_all.sh [step]
# 不带参数时按顺序执行全部步骤；带 step 编号时只执行对应步骤。
#
# 首次使用前:
#   pixi install --all
#   pixi run init

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

CORES="${CORES:-10}"

run_step() {
  local n="$1"
  shift
  echo ""
  echo "========== Step ${n} =========="
  "$@"
}

step_01() {
  run_step "01 metacell" pixi run Rscript scripts/01-metacell.R
}

step_02a() {
  run_step "02a GRNBoost2" pixi run -e pyscenic \
    arboreto_with_multiprocessing.py \
    data/ifnb_pbmc_pyscenic/metacell_counts.csv \
    data/cistarget/hsa_hgnc_tfs.motifs-v10.txt \
    --method grnboost2 \
    --output data/ifnb_pbmc_pyscenic/01-step1_adj.tsv \
    --num_workers "$CORES" \
    --seed 777
}

step_02b() {
  run_step "02b pySCENIC ctx" pixi run -e pyscenic \
    pyscenic ctx \
    data/ifnb_pbmc_pyscenic/01-step1_adj.tsv \
    data/cistarget/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
    data/cistarget/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
    --annotations_fname data/cistarget/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
    --expression_mtx_fname data/ifnb_pbmc_pyscenic/metacell_counts.csv \
    --output data/ifnb_pbmc_pyscenic/01-step2_reg.tsv \
    --num_workers "$CORES"
}

step_02c() {
  run_step "02c regulon2gmt" pixi run -e pyscenic \
    python scripts/02-regulon2gmt.py \
    data/ifnb_pbmc_pyscenic/01-step2_reg.tsv \
    data/ifnb_pbmc_pyscenic/02-step2_regulons.gmt \
    data/ifnb_pbmc_pyscenic/02-step2_regulons.txt
}

step_02d() {
  run_step "02d AUCell" pixi run Rscript scripts/02-regulon_activity_score.R \
    data/ifnb_pbmc_pyscenic/seurat_object.qs \
    data/ifnb_pbmc_pyscenic/02-step2_regulons.txt \
    "$CORES" \
    data/ifnb_pbmc_pyscenic/
}

step_02() {
  step_02a
  step_02b
  step_02c
  step_02d
}

step_03a() {
  run_step "03.1 unsupervised part I" pixi run Rscript scripts/03-unsupervised_partI.R
}

step_03b() {
  run_step "03.2 unsupervised part II" pixi run Rscript scripts/03-unsupervised_partII.R
}

step_04a() {
  run_step "04.1 hypothesis driven part I" pixi run Rscript scripts/04-hypothesis_driven_partI.R
}

step_04b() {
  run_step "04.2 hypothesis driven part II" pixi run Rscript scripts/04-hypothesis_driven_partII.R
}

step_04c() {
  run_step "04.3 hypothesis driven part III" pixi run Rscript scripts/04-hypothesis_driven_partIII.R
}

step_04d() {
  run_step "04.4 hypothesis driven part IV" pixi run Rscript scripts/04-hypothesis_driven_partIV.R
}

step_05() {
  run_step "05 cell type specific regulon" pixi run Rscript scripts/05-cell_type_specific_regulon.R
}

step_06() {
  run_step "06 screen TFs for given target" pixi run Rscript scripts/06-screen_TFs_for_given_target.R
}

usage() {
  cat <<'EOF'
用法:
  bash scripts/run_all.sh          # 按顺序运行全部步骤
  bash scripts/run_all.sh 01         # 只运行 Step 01
  bash scripts/run_all.sh 02         # 运行 pySCENIC 全流程 (02a-02d)
  bash scripts/run_all.sh 02a        # 只运行 GRNBoost2
  bash scripts/run_all.sh 02b        # 只运行 cisTarget ctx
  bash scripts/run_all.sh 02c        # 只运行 regulon2gmt
  bash scripts/run_all.sh 02d        # 只运行 AUCell
  bash scripts/run_all.sh 03a|03b    # 无监督 regulon 聚类
  bash scripts/run_all.sh 04a|04b|04c|04d
  bash scripts/run_all.sh 05|06

环境变量:
  CORES=10   并行线程数 (默认 10)

注意:
  - 所有 R 脚本内部会 setwd("scripts")，请始终从项目根目录调用。
  - pySCENIC 相关命令使用 pixi 的 pyscenic 环境: pixi run -e pyscenic ...
  - R 脚本使用 default 环境: pixi run Rscript ...
EOF
}

STEP="${1:-all}"

case "$STEP" in
  all)
    step_01
    step_02
    step_03a
    step_03b
    step_04a
    step_04b
    step_04c
    step_04d
    step_05
    step_06
    ;;
  01) step_01 ;;
  02) step_02 ;;
  02a) step_02a ;;
  02b) step_02b ;;
  02c) step_02c ;;
  02d) step_02d ;;
  03a) step_03a ;;
  03b) step_03b ;;
  04a) step_04a ;;
  04b) step_04b ;;
  04c) step_04c ;;
  04d) step_04d ;;
  05) step_05 ;;
  06) step_06 ;;
  -h|--help|help) usage ;;
  *)
    echo "未知步骤: $STEP" >&2
    usage
    exit 1
    ;;
esac

echo ""
echo "Done: step=${STEP}"
