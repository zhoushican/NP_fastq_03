#!/usr/bin/env bash
# Formal line: build v3_main5_v1 snapshot, then run 06-epithelial-da.
# Source of truth: NP_fastq audited course_consistent_82409_v3 clean (35,340).
set -euo pipefail

export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

EPI_MOD="${REPO}/epi_integration"
DA_MOD="${REPO}/06-epithelial-da"

echo "========== 1) Build main5_v1 snapshot =========="
(
  cd "$EPI_MOD"
  export NP_MAIN5_SOURCE=np_fastq
  export NP_MAIN5_SNAPSHOT_ID=main5_v1
  export NP_MAIN5_EXPECTED_N=32997
  if [[ -x .pixi/envs/default/bin/Rscript ]]; then
    .pixi/envs/default/bin/Rscript scripts/23-subset_clean_main5_v1.R
  else
    pixi run --frozen Rscript scripts/23-subset_clean_main5_v1.R
  fi
)

MAIN5="${REPO}/results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs"
[[ -f "$MAIN5" ]] || { echo "ERROR: missing $MAIN5"; exit 1; }
echo "OK: $MAIN5"

echo "========== 2) 06-epithelial-da (v3_main5_v1) =========="
export NP_EPI_DA_VARIANT="v3_main5_v1"
export NP_EPI_DA_INPUT="../../results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs"
export NP_EPI_DA_OUT="../../results/epithelial_da_v3_main5_v1"

(
  cd "$DA_MOD"
  bash scripts/run_epi_da.sh "$@"
)

echo ""
echo "Done."
echo "  main5:  $MAIN5"
echo "  DA out: ${REPO}/results/epithelial_da_v3_main5_v1/"
echo "  audit:  ${REPO}/results/epi_integration/course_consistent_82409_v3/main5_v1/"
