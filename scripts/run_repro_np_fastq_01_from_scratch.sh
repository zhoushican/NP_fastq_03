#!/usr/bin/env bash
# NP_fastq_01 从头复现 → 写入 results/repro_np_fastq_01/（不覆盖 Track B 定稿）
set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"

REPO="$(cd "$(dirname "$0")/.." && pwd)"
REPRO="$REPO/results/repro_np_fastq_01"
export NP_EPI_ANN_ROOT="$REPRO/epi_annotation"
export NP_EPI_INT_ROOT="$REPRO/epi_integration/NP_epithelial_integrated"
export ECRS_INPUT_MODE=0725
export NP_PROGRAM_CONFIG="$REPO/05-from-pathway-to-program/R/np_program_config_ecrs.R"
export GRN_CONFIG="$REPO/04-grn/R/np_project_config_ecrs.R"

mkdir -p "$NP_EPI_ANN_ROOT" "$NP_EPI_INT_ROOT"

run() { echo ""; echo "========== $* =========="; "$@"; }

run bash -lc "cd '$REPO/01-scrna-qc' && pixi install --frozen 2>/dev/null || pixi install; pixi run Rscript scripts/03-calculate_metrics.R"

run bash -lc "cd '$REPO/02-annotation' && pixi install --frozen 2>/dev/null || pixi install; pixi run Rscript scripts/01-NP_manual_annotation_course.R"

run bash -lc "cd '$REPO/02-annotation' && for sid in Control1 Control2 Control3 NP1 NP2 NP3 NP4 NP5 NP6; do python3 scripts/fill_annotation_from_markers.py \"../results/annotation/NP_processed_course/\$sid\"; pixi run Rscript scripts/01-NP_manual_annotation_course.R \"\$sid\"; done"

run bash -lc "cd '$REPO/epi_annotation' && pixi install --frozen 2>/dev/null || pixi install; bash scripts/run_epithelial_batch.sh"

run bash -lc "cd '$REPO/epi_integration' && pixi install --frozen 2>/dev/null || pixi install; pixi run Rscript scripts/01-check-batch-effect.R; pixi run Rscript scripts/03-inter-harmony.R; pixi run Rscript scripts/06-NP-epithelial-review-unknown-clusters.R; pixi run Rscript scripts/07-NP-epithelial-apply-0725-marker-naming.R"

run bash -lc "cd '$REPO/epi_integration' && ECRS_INPUT_MODE=0725 bash scripts/ecrs_downstream/run_ecrs_downstream.sh all"

# ponytail: cNMF/GRN 耗时长，默认只到 ecrs；要全链：REPRO_ALL=1 bash scripts/run_repro_np_fastq_01_from_scratch.sh
if [[ "${REPRO_ALL:-0}" == "1" ]]; then
  run bash -lc "cd '$REPO/05-from-pathway-to-program' && pixi install --frozen 2>/dev/null || pixi install; NP_PROGRAM_CONFIG='$NP_PROGRAM_CONFIG' NP_EPI_INT_ROOT='$NP_EPI_INT_ROOT' bash scripts/run_np_ecrs.sh --only 0; NP_PROGRAM_CONFIG='$NP_PROGRAM_CONFIG' NP_EPI_INT_ROOT='$NP_EPI_INT_ROOT' bash scripts/run_np_ecrs.sh --only 6"
  run bash -lc "cd '$REPO/04-grn' && pixi install --frozen 2>/dev/null || pixi install; GRN_CONFIG='$GRN_CONFIG' pixi run Rscript scripts/07-np_cnmf2_tf_screen.R"
fi

run bash -lc "cd '$REPO/epi_integration' && pixi run Rscript -e '
ref <- read.csv(\"$REPO/../NP_fastq_01/03-integration/epi_integration/data/ecrs_downstream/proportion/celltype_composition_change_stats.csv\")
cur <- read.csv(\"$REPRO/epi_integration/NP_epithelial_integrated/ecrs_downstream/proportion/celltype_composition_change_stats.csv\")
m <- merge(ref[,c(\"celltype\",\"log2FC_ECR_vs_ctl\",\"prop_in_group_control\",\"prop_in_group_ECRSwNP\")],
           cur[,c(\"celltype\",\"log2FC_ECR_vs_ctl\",\"prop_in_group_control\",\"prop_in_group_ECRSwNP\")],
           by=\"celltype\", suffixes=c(\"_01\",\"_03\"))
m\$match_dir <- sign(m\$log2FC_ECR_vs_ctl_01) == sign(m\$log2FC_ECR_vs_ctl_03)
write.table(m, \"$REPRO/repro_vs_np_fastq_01_proportion.tsv\", sep=\"\\t\", row.names=FALSE, quote=FALSE)
print(m)
'"

echo ""
echo "Done. Outputs: $REPRO"
