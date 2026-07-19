#!/usr/bin/env bash
# ECRS downstream (NP_fastq_01-aligned). Run from epi_integration module:
#   bash scripts/ecrs_downstream/run_ecrs_downstream.sh [all|00|01|01b|02|03|04]
# ECRS_INPUT_MODE=0725|trackb_main5  (default: 0725 if object exists)

set -euo pipefail

MODULE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$MODULE_ROOT"

export PATH="${HOME}/.pixi/bin:${PATH}"
STEP="${1:-all}"
SCRIPTS="scripts/ecrs_downstream"

run_r() {
  echo ""
  echo "========== $1 =========="
  pixi run Rscript "$SCRIPTS/$2"
}

case "$STEP" in
  00) run_r "00 prepare seurat" "00_prepare_seurat.R" ;;
  01) run_r "01 proportion" "01_proportion.R" ;;
  01b) run_r "01b proportion main5 posthoc" "01b_proportion_main5.R" ;;
  02) run_r "02 miloR" "02_miloR_DA.R" ;;
  03) run_r "03 Augur" "03_Augur.R" ;;
  04) run_r "04 pseudobulk DE" "04_pseudobulk_DE.R" ;;
  all)
    run_r "00 prepare seurat" "00_prepare_seurat.R"
    run_r "01 proportion" "01_proportion.R"
    run_r "01b proportion main5 posthoc" "01b_proportion_main5.R"
    run_r "02 miloR" "02_miloR_DA.R"
    run_r "03 Augur" "03_Augur.R"
    run_r "04 pseudobulk DE" "04_pseudobulk_DE.R"
    ;;
  *)
    echo "Unknown step: $STEP (use all|00|01|01b|02|03|04)"
    exit 1
    ;;
esac

echo ""
echo "Done: step=$STEP mode=${ECRS_INPUT_MODE:-auto}"
echo "Outputs: ${MODULE_ROOT}/../results/epi_integration/NP_epithelial_integrated/ecrs_downstream/"
