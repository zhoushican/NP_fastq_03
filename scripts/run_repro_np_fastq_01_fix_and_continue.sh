#!/usr/bin/env bash
# 修复 fill 路径后：重跑 course pass2 + epi + integration + ecrs
set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"

REPO="$(cd "$(dirname "$0")/.." && pwd)"
REPRO="$REPO/results/repro_np_fastq_01"
export NP_EPI_ANN_ROOT="$REPRO/epi_annotation"
export NP_EPI_INT_ROOT="$REPRO/epi_integration/NP_epithelial_integrated"
export ECRS_INPUT_MODE=0725
mkdir -p "$NP_EPI_ANN_ROOT" "$NP_EPI_INT_ROOT"

run() { echo ""; echo "========== $* =========="; "$@"; }

run bash -lc "cd '$REPO/02-annotation' && for sid in Control1 Control2 Control3 NP1 NP2 NP3 NP4 NP5 NP6; do python3 scripts/fill_annotation_from_markers.py \"../results/annotation/NP_processed_course/\$sid\" || exit 1; pixi run Rscript scripts/01-NP_manual_annotation_course.R \"\$sid\" || exit 1; done"

run bash -lc "cd '$REPO/epi_annotation' && pixi install --frozen 2>/dev/null || pixi install; bash scripts/run_epithelial_batch.sh"

run bash -lc "cd '$REPO/epi_integration' && pixi install --frozen 2>/dev/null || pixi install; pixi run Rscript scripts/01-check-batch-effect.R; pixi run Rscript scripts/03-inter-harmony.R; pixi run Rscript scripts/06-NP-epithelial-review-unknown-clusters.R; pixi run Rscript scripts/07-NP-epithelial-apply-0725-marker-naming.R"

run bash -lc "cd '$REPO/epi_integration' && ECRS_INPUT_MODE=0725 NP_EPI_INT_ROOT='$NP_EPI_INT_ROOT' bash scripts/ecrs_downstream/run_ecrs_downstream.sh all"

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

echo "Done. Outputs: $REPRO"
