#!/usr/bin/env bash
# Resume after Level1 9/9 done → integration → epi → ccreg → compare
set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"

REPO="$(cd "$(dirname "$0")/.." && pwd)"
L1="results/annotation/course_consistent_level1_82409_v3"
INT="results/integration/course_consistent_level1_82409_v3"
EPI_ANN="results/epi_annotation/course_consistent_82409_v3"
EPI_INT="results/epi_integration/course_consistent_82409_v3_ccreg"
ANN_TSV="${REPO}/${EPI_INT}/harmony/annotation_integrated_epithelial.tsv"
LOG="${REPO}/results/course_consistent_82409_v3_ccreg_rerun.log"

run() { echo ""; echo "========== $* =========="; "$@"; }

{
  echo ""
  echo "===== RESUME from integration $(date) ====="

  run bash -lc "cd '${REPO}/03-integration' && pixi install --frozen 2>/dev/null || pixi install; \
    pixi run Rscript scripts/13-course_check_batch_effect_82409.R \
      --input-dir '${REPO}/${L1}/per_sample' \
      --outdir '${REPO}/${INT}/no_correction'; \
    pixi run Rscript scripts/14-course_inter_harmony_82409.R \
      --input '${REPO}/${INT}/no_correction/seurat_object.qs' \
      --outdir '${REPO}/${INT}/harmony'; \
    pixi run Rscript scripts/15-course_level1_review_and_extract_epithelial_82409.R \
      --harmony-dir '${REPO}/${INT}/harmony' \
      --outdir '${REPO}/${L1}/integrated_review' \
      --epithelial-outdir '${REPO}/${L1}/epithelial_candidates'"

  run bash -lc "cd '${REPO}/epi_annotation' && pixi install --frozen 2>/dev/null || pixi install; \
    pixi run Rscript scripts/03-NP_epithelial_course_per_sample_82409.R \
      --force \
      --input '${REPO}/${L1}/epithelial_candidates/seurat_object_counts.qs' \
      --outdir '${REPO}/${EPI_ANN}/per_sample'; \
    pixi run Rscript scripts/04-NP_epithelial_apply_manual_annotations_82409.R \
      --input-dir '${REPO}/${EPI_ANN}/per_sample' \
      --candidate '${REPO}/${L1}/epithelial_candidates/seurat_object_counts.qs'"

  test -f "${ANN_TSV}" || { echo "Missing naming table: ${ANN_TSV}"; exit 1; }
  run bash -lc "cd '${REPO}/epi_integration' && pixi install --frozen 2>/dev/null || pixi install; \
    pixi run Rscript scripts/11-course_check_batch_effect_82409.R \
      --input-dir '${REPO}/${EPI_ANN}/per_sample' \
      --candidate '${REPO}/${L1}/epithelial_candidates/seurat_object_counts.qs' \
      --outdir '${REPO}/${EPI_INT}/no_correction'; \
    pixi run Rscript scripts/12-course_inter_harmony_and_review_82409.R \
      --input '${REPO}/${EPI_INT}/no_correction/seurat_object.qs' \
      --outdir '${REPO}/${EPI_INT}/harmony'; \
    pixi run Rscript scripts/13-course_apply_integrated_epithelial_annotation_82409.R \
      --object '${REPO}/${EPI_INT}/harmony/seurat_object.qs' \
      --annotation-file '${ANN_TSV}' \
      --candidate '${REPO}/${L1}/epithelial_candidates/seurat_object_counts.qs' \
      --per-sample-dir '${REPO}/${EPI_ANN}/per_sample' \
      --outdir '${REPO}/${EPI_INT}/harmony'"

  run bash -lc "cd '${REPO}/03-integration' && \
    pixi run Rscript '${REPO}/R/validate_course_consistent_82409_v3.R' \
      --epi-variant course_consistent_82409_v3_ccreg"

  run bash -lc "cd '${REPO}/epi_integration' && \
    pixi run Rscript '${REPO}/scripts/compare_v3_ccreg_vs_NP_fastq.R'"

  echo "===== RESUME DONE $(date) ====="
} >> "$LOG" 2>&1
