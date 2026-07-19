#!/usr/bin/env bash
# NP epithelial ECRS pathway-to-program. Run from module root (this script cds there).
#   bash scripts/run_np_ecrs.sh
#   bash scripts/run_np_ecrs.sh --from 2
#   bash scripts/run_np_ecrs.sh --only 4

set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export R_LIBS="${ROOT}/.pixi/envs/default/lib/R/library"

FROM_STEP=0
ONLY_STEP=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --from) FROM_STEP="$2"; shift 2 ;;
    --only) ONLY_STEP="$2"; shift 2 ;;
    -h|--help)
      cat <<'EOF'
Steps: 0 export | 1 cNMF | 2 cNMF part1 | 3 GO | 4 PROGENy | 5 VISION | 6 Basal programs
EOF
      exit 0 ;;
    *) echo "Unknown: $1" >&2; exit 1 ;;
  esac
done

want() {
  if [[ -n "$ONLY_STEP" ]]; then
    [[ "$ONLY_STEP" == "$1" ]]
    return
  fi
  [[ "$1" -ge "$FROM_STEP" ]]
}

[[ -d .pixi/envs/default ]] || pixi install --all
bash scripts/bootstrap_bioc_dbs.sh

want 0 && { echo "== Step 0: export =="; pixi run Rscript scripts/00-export_np_epithelial.R; }
want 1 && { echo "== Step 1: cNMF =="; pixi run -e cnmf python scripts/01-run_cNMF_np.py; }
want 2 && { echo "== Step 2: cNMF part1 =="; pixi run Rscript scripts/02-interpret_cNMF_np_part1.R; }
want 3 && { echo "== Step 3: GO =="; pixi run Rscript scripts/02-interpret_cNMF_np_part2.R; }
want 4 && { echo "== Step 4: PROGENy =="; pixi run -e decoupler Rscript scripts/03-pathway_activity_np.R; }
want 5 && {
  echo "== Step 5: VISION =="
  pixi run Rscript scripts/00-download_signatures.R
  pixi run Rscript scripts/04-metabolism_activity_np.R
}
want 6 && { echo "== Step 6: Basal programs =="; pixi run Rscript scripts/05-basal_ECRS_programs.R; }

echo "Done. Outputs: data/NP_epithelial_ECRS*/"
