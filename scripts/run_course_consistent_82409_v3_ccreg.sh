#!/usr/bin/env bash
# course-consistent v3_ccreg（发表主线）— 对齐 NP_fastq
# QC(82,409) → Level1 → 候选 → 上皮逐样本 → Harmony(ccreg) → 人工命名表 → clean
set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"

REPO="$(cd "$(dirname "$0")/.." && pwd)"
L1="results/annotation/course_consistent_level1_82409_v3"
INT="results/integration/course_consistent_level1_82409_v3"
EPI_ANN="results/epi_annotation/course_consistent_82409_v3"
EPI_INT="results/epi_integration/course_consistent_82409_v3_ccreg"
ANN_TSV="${REPO}/${EPI_INT}/harmony/annotation_integrated_epithelial.tsv"

run() { echo ""; echo "========== $* =========="; "$@"; }

# 0) QC already expected at results/qc/filtered_seurat/np_filtered_qc_seurat.rds (82409)

# 1) Level1 per-sample
run bash -lc "cd '${REPO}/02-annotation' && pixi install --frozen 2>/dev/null || pixi install; \
  pixi run Rscript scripts/04-np_level1_course_per_sample_82409.R \
    --force \
    --outdir '${REPO}/${L1}/per_sample'"

# 2) whole-cell no-correction + Harmony + candidate extract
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

# 3) epithelial per-sample + apply manual annotations (if present)
run bash -lc "cd '${REPO}/epi_annotation' && pixi install --frozen 2>/dev/null || pixi install; \
  pixi run Rscript scripts/03-NP_epithelial_course_per_sample_82409.R \
    --force \
    --input '${REPO}/${L1}/epithelial_candidates/seurat_object_counts.qs' \
    --outdir '${REPO}/${EPI_ANN}/per_sample'; \
  pixi run Rscript scripts/04-NP_epithelial_apply_manual_annotations_82409.R \
    --input-dir '${REPO}/${EPI_ANN}/per_sample' \
    --candidate '${REPO}/${L1}/epithelial_candidates/seurat_object_counts.qs'"

# 4) epithelial no-correction + Harmony (ccreg) + apply integrated naming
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

# 5) audit
run bash -lc "cd '${REPO}/03-integration' && \
  pixi run Rscript '${REPO}/R/validate_course_consistent_82409_v3.R' \
    --epi-variant course_consistent_82409_v3_ccreg"

# 6) compare vs NP_fastq
run bash -lc "cd '${REPO}/epi_integration' && \
  pixi run Rscript '${REPO}/scripts/compare_v3_ccreg_vs_NP_fastq.R'"

echo ""
echo "Done. Downstream entry:"
echo "  ${REPO}/${EPI_INT}/harmony/seurat_object_clean.qs"
echo "Audit:"
echo "  ${REPO}/results/course_consistent_82409_v3_ccreg_audit/invariant_checks.tsv"
echo "Compare vs NP_fastq:"
echo "  ${REPO}/results/course_consistent_82409_v3_ccreg_vs_NP_fastq/summary.tsv"
