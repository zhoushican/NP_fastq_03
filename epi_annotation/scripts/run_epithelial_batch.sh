#!/usr/bin/env bash
# NP_fastq_01-aligned epithelial batch (course + marker fill).
set -euo pipefail

MODULE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
PROJECT_DIR="$(cd "$MODULE_DIR/.." && pwd)"
cd "$MODULE_DIR"

export PATH="${HOME}/.pixi/bin:${PATH}"
: "${NP_EPI_ANN_ROOT:=$PROJECT_DIR/results/epi_annotation}"

ALL_SAMPLES=(Control1 Control2 Control3 NP1 NP2 NP3 NP4 NP5 NP6)
EPI_R="scripts/01-NP_epithelial_manual_annotation_course.R"
FILL_PY="scripts/fill_epithelial_annotation_from_markers.py"

PASS1_SAMPLES=()
for sid in "${ALL_SAMPLES[@]}"; do
  if [[ ! -f "$NP_EPI_ANN_ROOT/$sid/top_markers.tsv" ]]; then
    PASS1_SAMPLES+=("$sid")
  fi
done

if [[ ${#PASS1_SAMPLES[@]} -gt 0 ]]; then
  echo "=== Pass 1 (${#PASS1_SAMPLES[@]} samples) ==="
  pixi run Rscript "$EPI_R" "${PASS1_SAMPLES[@]}"
fi

echo "=== Auto-fill annotation.txt ==="
for sid in "${ALL_SAMPLES[@]}"; do
  [[ -f "$NP_EPI_ANN_ROOT/$sid/top_markers.tsv" ]] &&
    python3 "$FILL_PY" "$NP_EPI_ANN_ROOT/$sid" --skip-if-manual || true
done

PASS2_SAMPLES=()
for sid in "${ALL_SAMPLES[@]}"; do
  [[ -f "$NP_EPI_ANN_ROOT/$sid/annotation.txt" ]] && PASS2_SAMPLES+=("$sid")
done

if [[ ${#PASS2_SAMPLES[@]} -gt 0 ]]; then
  echo "=== Pass 2 (${#PASS2_SAMPLES[@]} samples) ==="
  pixi run Rscript "$EPI_R" "${PASS2_SAMPLES[@]}"
fi

echo "Done: $NP_EPI_ANN_ROOT"
