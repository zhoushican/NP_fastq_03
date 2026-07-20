#!/usr/bin/env bash
# Resume after global done + lineage_Basal cNMF done (interpret failed on single parent).
set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MOD="${REPO}/05-from-pathway-to-program"
cd "$MOD"

VARIANT=v3_main5_v1
ROOT_OUT="${REPO}/results/epithelial_program_${VARIANT}"
LOG="${REPO}/scripts/program_${VARIANT}_resume.log"
Rscript_bin="${MOD}/.pixi/envs/default/bin/Rscript"
Py_bin="${MOD}/.pixi/envs/cnmf/bin/python"
R_dec="${MOD}/.pixi/envs/decoupler/bin/Rscript"

export NP_EPI_PROGRAM_VARIANT="$VARIANT"
export NP_EPI_PROGRAM_INPUT="../../results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs"

finish_lineage() {
  local scope="$1"
  local parents="$2"
  local need_cnmf="$3"  # 1=run cnmf, 0=skip if usage.csv exists
  local out="${ROOT_OUT}/${scope}"
  export NP_EPI_PROGRAM_SCOPE="$scope"
  export NP_EPI_PROGRAM_OUT="$out"
  export NP_EPI_PROGRAM_PARENTS="$parents"
  export NP_CNMF_BALANCE=true
  export NP_CNMF_MAX_PER_SAMPLE_PARENT=800
  export CNMF_K=10
  export CNMF_COMPONENTS=6,8,10,12,14
  export CNMF_N_ITER="${CNMF_N_ITER:-20}"
  export CNMF_WORKERS="${CNMF_WORKERS:-8}"

  echo "========== resume ${scope} =========="
  if [[ ! -f "${out}/cnmf_input/counts.mtx.gz" ]]; then
    "$Rscript_bin" scripts/00-export_for_cnmf.R
  else
    echo "skip export (exists)"
  fi
  if [[ "$need_cnmf" == "1" || ! -f "${out}/cnmf/usage.csv" ]]; then
    "$Py_bin" scripts/01-run_cNMF_np.py
  else
    echo "skip cNMF (usage.csv exists)"
  fi
  "$Rscript_bin" scripts/02-interpret_cNMF_part1.R
  "$Rscript_bin" scripts/02-interpret_cNMF_part2.R
}

{
  echo "[$(date -Iseconds)] resume program"
  finish_lineage "lineage_Basal" "Basal" 0
  finish_lineage "lineage_Suprabasal" "Suprabasal" 1
  finish_lineage "lineage_Secretory" "Secretory" 1

  echo "========== PROGENy pathway_full =========="
  export NP_EPI_PROGRAM_SCOPE=pathway_full
  export NP_EPI_PROGRAM_OUT="${ROOT_OUT}/pathway_full"
  export NP_EPI_PROGRAM_PARENTS="Basal,Suprabasal,Secretory,Ciliated,Glandular"
  export NP_CNMF_BALANCE=false
  PATHWAY_METHOD="${PATHWAY_METHOD:-wmean}" "$R_dec" scripts/03-pathway_activity_np.R

  cat > "${ROOT_OUT}/RUN_INFO.txt" <<EOF
branch: ${VARIANT}
input: results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs
scopes: global (done), lineage_Basal/Suprabasal/Secretory, pathway_full
global: balanced max400/stratum, n=13453, K=16, P1..P16
lineage: max800/sample within parent, K=10
pathway_full: PROGENy on all main5 cells
finished: $(date -Iseconds)
EOF
  echo "[$(date -Iseconds)] DONE resume"
} 2>&1 | tee -a "$LOG"
