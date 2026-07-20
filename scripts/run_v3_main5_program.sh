#!/usr/bin/env bash
# Formal v3-main5 programs: global cNMF + lineage cNMF + PROGENy.
# Does not overwrite older epithelial_program* directories.
set -euo pipefail

export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MOD="${REPO}/05-from-pathway-to-program"
cd "$MOD"

VARIANT="${NP_EPI_PROGRAM_VARIANT:-v3_main5_v1}"
INPUT_REL="../../results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs"
ROOT_OUT="${REPO}/results/epithelial_program_${VARIANT}"
LOG="${REPO}/scripts/program_${VARIANT}.log"

export NP_EPI_PROGRAM_VARIANT="$VARIANT"
export NP_EPI_PROGRAM_INPUT="$INPUT_REL"

Rscript_bin="${MOD}/.pixi/envs/default/bin/Rscript"
Py_bin="${MOD}/.pixi/envs/cnmf/bin/python"
R_dec="${MOD}/.pixi/envs/decoupler/bin/Rscript"

run_scope() {
  local scope="$1"
  local parents="$2"
  local balance="$3"
  local k="$4"
  local components="$5"
  local max_per="${6:-400}"

  local out="${ROOT_OUT}/${scope}"
  echo ""
  echo "========== SCOPE ${scope} =========="
  echo "out=$out parents=$parents balance=$balance K=$k"

  export NP_EPI_PROGRAM_SCOPE="$scope"
  export NP_EPI_PROGRAM_OUT="$out"
  export NP_EPI_PROGRAM_PARENTS="$parents"
  export NP_CNMF_BALANCE="$balance"
  export NP_CNMF_MAX_PER_SAMPLE_PARENT="$max_per"
  export CNMF_K="$k"
  export CNMF_COMPONENTS="$components"
  export CNMF_N_ITER="${CNMF_N_ITER:-20}"
  export CNMF_WORKERS="${CNMF_WORKERS:-8}"

  "$Rscript_bin" scripts/00-export_for_cnmf.R
  "$Py_bin" scripts/01-run_cNMF_np.py
  "$Rscript_bin" scripts/02-interpret_cNMF_part1.R
  "$Rscript_bin" scripts/02-interpret_cNMF_part2.R
}

run_pathway_full() {
  local out="${ROOT_OUT}/pathway_full"
  echo ""
  echo "========== PROGENy on full main5 =========="
  export NP_EPI_PROGRAM_SCOPE="pathway_full"
  export NP_EPI_PROGRAM_OUT="$out"
  export NP_EPI_PROGRAM_PARENTS="Basal,Suprabasal,Secretory,Ciliated,Glandular"
  export NP_CNMF_BALANCE="false"
  PATHWAY_METHOD="${PATHWAY_METHOD:-wmean}" "$R_dec" scripts/03-pathway_activity_np.R
}

mkdir -p "$ROOT_OUT"
{
  echo "[$(date -Iseconds)] start program ${VARIANT}"
  echo "input: ${REPO}/results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs"

  # 1) global shared programs (balanced sample×parent)
  run_scope "global" \
    "Basal,Suprabasal,Secretory,Ciliated,Glandular" \
    "true" "16" "8,10,12,14,16,18,20" "400"

  # 2) lineage-restricted programs (larger per-sample cap within one parent)
  run_scope "lineage_Basal" "Basal" "true" "10" "6,8,10,12,14" "800"
  run_scope "lineage_Suprabasal" "Suprabasal" "true" "10" "6,8,10,12,14" "800"
  run_scope "lineage_Secretory" "Secretory" "true" "10" "6,8,10,12,14" "800"

  # 3) PROGENy independent pathway support on all main5 cells
  run_pathway_full

  cat > "${ROOT_OUT}/RUN_INFO.txt" <<EOF
branch: ${VARIANT}
input: results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs
scopes: global, lineage_Basal, lineage_Suprabasal, lineage_Secretory, pathway_full
global: sample×parent balanced (max 400/stratum), K=16, programs labeled P1..Pk
lineage: Basal/Suprabasal/Secretory, max 800/sample, K=10
pathway_full: PROGENy on all main5 cells (no cNMF subsample)
finished: $(date -Iseconds)
EOF

  echo "[$(date -Iseconds)] DONE program ${VARIANT}"
  echo "out: ${ROOT_OUT}"
} 2>&1 | tee -a "$LOG"
