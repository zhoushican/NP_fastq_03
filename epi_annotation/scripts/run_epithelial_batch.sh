#!/usr/bin/env bash
# Batch epithelial annotation: pass1 -> auto-fill -> pass2 for all samples.
set -euo pipefail

MODULE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
PROJECT_DIR="$(cd "$MODULE_DIR/.." && pwd)"
cd "$MODULE_DIR"

export PATH="${HOME}/.pixi/bin:${PATH}"

SAMPLES=(Control1 Control2 Control3 NP1 NP2 NP3 NP4 NP5 NP6)
EPI_R="scripts/01-NP_epithelial_manual_annotation.R"
FILL_PY="scripts/fill_epithelial_annotation_from_markers.py"
OUT_BASE="$PROJECT_DIR/results/epi_annotation"

echo "=== Pass 1: epithelial subset + templates ==="
pixi run Rscript "$EPI_R"

echo "=== Auto-fill annotation.txt from markers ==="
for sid in "${SAMPLES[@]}"; do
  if [[ -f "$OUT_BASE/$sid/top_markers.tsv" ]]; then
    python3 "$FILL_PY" "$OUT_BASE/$sid" --overwrite || true
  else
    echo "Skip auto-fill (no top_markers): $sid"
  fi
done

echo "=== Pass 2: apply annotation + save objects ==="
pixi run Rscript "$EPI_R"

echo "=== Optional: auto subtype prediction (02) ==="
pixi run Rscript scripts/02-NP_epithelial_auto_annotation.R

echo "Done. Review Control2 first, then adjust annotation.txt and rerun pass2 per sample if needed."
