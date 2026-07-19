#!/usr/bin/env bash
# Reproduce NP_fastq_01 ECRS analysis on NP_fastq_03 Track B.
#   bash scripts/run_repro_np_fastq_01.sh [trackb|0725|all]
#
# trackb: main5 post-hoc mapping only (fast sanity check)
# 0725:  06 review -> 07 naming -> ecrs_downstream (NP_fastq_01 path)
# all:   0725 + ECRS cNMF + basal programs + cnmf2 TF screen

set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODE="${1:-all}"

run_epi() {
  cd "$REPO/epi_integration"
  pixi install --frozen 2>/dev/null || pixi install
  pixi run Rscript "$@"
}

run_ecrs() {
  cd "$REPO/epi_integration"
  export ECRS_INPUT_MODE="$1"
  bash scripts/ecrs_downstream/run_ecrs_downstream.sh all
}

run_program() {
  cd "$REPO/05-from-pathway-to-program"
  pixi install --frozen 2>/dev/null || pixi install
  export NP_PROGRAM_CONFIG="$REPO/05-from-pathway-to-program/R/np_program_config_ecrs.R"
  bash scripts/run_np_ecrs.sh --only "$1"
}

run_grn_screen() {
  cd "$REPO/04-grn"
  pixi install --frozen 2>/dev/null || pixi install
  export GRN_CONFIG="$REPO/04-grn/R/np_project_config_ecrs.R"
  pixi run Rscript scripts/07-np_cnmf2_tf_screen.R
}

compare_ref() {
  cd "$REPO/epi_integration"
  pixi run Rscript -e '
ref <- read.csv("../../NP_fastq_01/03-integration/epi_integration/data/ecrs_downstream/proportion/celltype_composition_change_stats.csv")
cur <- read.csv("../results/epi_integration/NP_epithelial_integrated/ecrs_downstream/proportion/celltype_composition_change_stats.csv")
cols <- c("celltype","prop_in_group_control","prop_in_group_ECRSwNP","log2FC_ECR_vs_ctl")
m <- merge(ref[,cols], cur[,cols], by="celltype", suffixes=c("_01","_03"), all=TRUE)
print(m)
'
}

case "$MODE" in
  trackb)
    run_ecrs trackb_main5
    compare_ref || true
    ;;
  0725)
    run_epi scripts/06-NP-epithelial-review-unknown-clusters.R
    run_epi scripts/07-NP-epithelial-apply-0725-marker-naming.R
    run_ecrs 0725
    compare_ref || true
    ;;
  all)
    run_epi scripts/06-NP-epithelial-review-unknown-clusters.R
    run_epi scripts/07-NP-epithelial-apply-0725-marker-naming.R
    run_ecrs 0725
    run_program 0
    run_program 1
    run_program 2
    run_program 6
    run_grn_screen
    compare_ref || true
    ;;
  *)
    echo "Usage: $0 [trackb|0725|all]"
    exit 1
    ;;
esac

echo "Repro done: mode=$MODE"
