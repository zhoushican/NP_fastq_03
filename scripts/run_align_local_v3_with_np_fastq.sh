#!/usr/bin/env bash
# Align local course_consistent_82409_v3 with NP_fastq curated integrated epithelial naming.
# 11 no_correction → 12 Harmony (--no-ccreg) + NP_fastq annotation → 13 apply pass2
# → main5 snapshot → 06 / 05 / 04 (new output tags, no overwrite of NP_fastq-import main5_v1)
set -euo pipefail

export PATH="${HOME}/.pixi/bin:${PATH}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
L1="${REPO}/results/annotation/course_consistent_level1_82409_v3"
EPI_ANN="${REPO}/results/epi_annotation/course_consistent_82409_v3"
EPI_INT="${REPO}/results/epi_integration/course_consistent_82409_v3"
HARMONY="${EPI_INT}/harmony"
NO_CORR="${EPI_INT}/no_correction"
NP_ANN="/home/zsc/projects/NP_fastq/results/epi_integration/course_consistent_82409_v3/harmony/annotation_integrated_epithelial.tsv"
LOG="${REPO}/scripts/align_local_v3_np_fastq.log"
STEP="${1:-all}"

VARIANT="v3_main5_v1_aligned"
SNAPSHOT="main5_v1_aligned"
MAIN5_REL="results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_${SNAPSHOT}.qs"

run() { echo ""; echo "========== $* =========="; "$@"; }

step_11() {
  run bash -lc "cd '${REPO}/epi_integration' && pixi install --frozen 2>/dev/null || pixi install; \
    pixi run Rscript scripts/11-course_check_batch_effect_82409.R \
      --input-dir '${EPI_ANN}/per_sample' \
      --candidate '${L1}/epithelial_candidates/seurat_object_counts.qs' \
      --outdir '${NO_CORR}'"
}

step_copy_annotation() {
  [[ -f "${NP_ANN}" ]] || { echo "Missing NP_fastq annotation: ${NP_ANN}"; exit 1; }
  mkdir -p "${HARMONY}"
  local mapped="${HARMONY}/annotation_integrated_epithelial.local_np_mapped.tsv"
  local use_ann="${NP_ANN}"
  if [[ -f "${mapped}" ]]; then
    use_ann="${mapped}"
    echo "Using marker-mapped local annotation (NP_fastq naming logic): ${use_ann}"
  else
    echo "Using NP_fastq annotation copy: ${use_ann}"
  fi
  if [[ -f "${HARMONY}/annotation_integrated_epithelial.tsv" ]]; then
    cp -a "${HARMONY}/annotation_integrated_epithelial.tsv" \
      "${HARMONY}/annotation_integrated_epithelial.tsv.auto_backup_$(date +%Y%m%d)"
  fi
  cp -a "${use_ann}" "${HARMONY}/annotation_integrated_epithelial.tsv"
}

step_12() {
  run bash -lc "cd '${REPO}/epi_integration' && \
    pixi run Rscript scripts/12-course_inter_harmony_and_review_82409.R \
      --input '${NO_CORR}/seurat_object.qs' \
      --outdir '${HARMONY}' \
      --annotation-file '${HARMONY}/annotation_integrated_epithelial.tsv' \
      --no-ccreg"
}

step_13() {
  run bash -lc "cd '${REPO}/epi_integration' && \
    pixi run Rscript scripts/13-course_apply_integrated_epithelial_annotation_82409.R \
      --object '${HARMONY}/seurat_object.qs' \
      --annotation-file '${HARMONY}/annotation_integrated_epithelial.tsv' \
      --candidate '${L1}/epithelial_candidates/seurat_object_counts.qs' \
      --per-sample-dir '${EPI_ANN}/per_sample' \
      --outdir '${HARMONY}'"
}

step_main5() {
  run bash -lc "cd '${REPO}/epi_integration' && \
    export NP_MAIN5_SOURCE=local && \
    export NP_MAIN5_SNAPSHOT_ID='${SNAPSHOT}' && \
    unset NP_MAIN5_EXPECTED_N && \
    pixi run Rscript scripts/23-subset_clean_main5_v1.R"
}

step_da() {
  export NP_EPI_DA_VARIANT="${VARIANT}"
  export NP_EPI_DA_INPUT="../../${MAIN5_REL}"
  export NP_EPI_DA_OUT="../../results/epithelial_da_${VARIANT}"
  run bash -lc "cd '${REPO}/06-epithelial-da' && bash scripts/run_epi_da.sh"
}

step_program() {
  export NP_EPI_PROGRAM_VARIANT="${VARIANT}"
  export NP_EPI_PROGRAM_INPUT="../../${MAIN5_REL}"
  run bash -lc "cd '${REPO}' && bash scripts/run_v3_main5_program.sh"
}

step_grn() {
  export NP_EPI_VARIANT="${SNAPSHOT}"
  export NP_EPI_MODE=binary
  run bash -lc "cd '${REPO}' && bash scripts/run_v3_main5_grn.sh all"
}

step_compare() {
  run bash -lc "cd '${REPO}/epi_integration' && pixi run Rscript '${REPO}/scripts/compare_v3_ccreg_vs_NP_fastq.R'"
}

{
  echo "[$(date -Iseconds)] align local v3 with NP_fastq (step=${STEP})"
  case "$STEP" in
    epi) step_11; step_copy_annotation; step_12; step_13 ;;
    main5) step_main5 ;;
    da) step_da ;;
    program) step_program ;;
    grn) step_grn ;;
    compare) step_compare ;;
    all)
      step_11
      step_copy_annotation
      step_12
      step_13
      step_main5
      step_da
      step_program
      step_grn
      step_compare
      ;;
    *)
      echo "Usage: $0 [epi|main5|da|program|grn|compare|all]"
      exit 1
      ;;
  esac
  echo "[$(date -Iseconds)] DONE align pipeline"
  echo "main5: ${REPO}/${MAIN5_REL}"
  echo "DA:    ${REPO}/results/epithelial_da_${VARIANT}/"
  echo "05:    ${REPO}/results/epithelial_program_${VARIANT}/"
  echo "04:    ${REPO}/results/grn/np_epi_main_v3_${SNAPSHOT}_*/"
} 2>&1 | tee -a "$LOG"
