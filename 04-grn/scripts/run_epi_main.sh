#!/usr/bin/env bash
# NP harmony epi_main pySCENIC pipeline (v3-main5 formal line)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="${HOME}/.pixi/bin:${PATH}"
CORES="${CORES:-10}"

VARIANT="${NP_EPI_VARIANT:-main5_v1}"
TAG=""
if [[ -n "$VARIANT" ]]; then
  TAG="_${VARIANT}"
fi
PYSCENIC_DIR="../results/grn/np_epi_main_v3${TAG}_pyscenic"
CISTARGET_DIR="data/cistarget"

run_step() {
  local n="$1"
  shift
  echo ""
  echo "========== Step ${n} (epi_main v3${TAG}) =========="
  "$@"
}

step_01() { run_step "01 metacell" pixi run Rscript scripts/01-metacell_epi_main.R; }

step_02a() {
  run_step "02a GRNBoost2" pixi run -e pyscenic \
    arboreto_with_multiprocessing.py \
    "${PYSCENIC_DIR}/metacell_counts.csv" \
    "${CISTARGET_DIR}/hsa_hgnc_tfs.motifs-v10.txt" \
    --method grnboost2 \
    --output "${PYSCENIC_DIR}/01-step1_adj.tsv" \
    --num_workers "$CORES" \
    --seed 777
}

step_02b() {
  run_step "02b pySCENIC ctx" pixi run -e pyscenic \
    pyscenic ctx \
    "${PYSCENIC_DIR}/01-step1_adj.tsv" \
    "${CISTARGET_DIR}/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather" \
    "${CISTARGET_DIR}/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather" \
    --annotations_fname "${CISTARGET_DIR}/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl" \
    --expression_mtx_fname "${PYSCENIC_DIR}/metacell_counts.csv" \
    --output "${PYSCENIC_DIR}/01-step2_reg.tsv" \
    --num_workers "$CORES"
}

step_02c() {
  run_step "02c regulon2gmt" pixi run -e pyscenic \
    python scripts/02-regulon2gmt.py \
    "${PYSCENIC_DIR}/01-step2_reg.tsv" \
    "${PYSCENIC_DIR}/02-step2_regulons.gmt" \
    "${PYSCENIC_DIR}/02-step2_regulons.txt"
}

step_02d() {
  run_step "02d AUCell" pixi run Rscript scripts/02-regulon_activity_score.R \
    "${PYSCENIC_DIR}/seurat_object.qs" \
    "${PYSCENIC_DIR}/02-step2_regulons.txt" \
    "$CORES" \
    "${PYSCENIC_DIR}/"
}

step_02() { step_02a; step_02b; step_02c; step_02d; }

step_03a() { run_step "03.1 unsupervised I" pixi run Rscript scripts/03-unsupervised_partI_epi_main.R; }
step_03b() { run_step "03.2 unsupervised II" pixi run Rscript scripts/03-unsupervised_partII_epi_main.R; }
step_04a() { run_step "04.1 hypothesis I" pixi run Rscript scripts/04-hypothesis_driven_partI_epi_main.R; }
step_04b() { run_step "04.2 hypothesis II" pixi run Rscript scripts/04-hypothesis_driven_partII_epi_main.R; }
step_04c() { run_step "04.3 hypothesis III" pixi run Rscript scripts/04-hypothesis_driven_partIII_epi_main.R; }
step_04d() { run_step "04.4 hypothesis IV" pixi run Rscript scripts/04-hypothesis_driven_partIV_epi_main.R; }
step_05() { run_step "05 cell type regulon" pixi run Rscript scripts/05-cell_type_specific_regulon_epi_main.R; }
step_06() { run_step "06 screen TFs" pixi run Rscript scripts/06-screen_TFs_for_given_target_epi_main.R; }

usage() {
  cat <<EOF
NP v3-main5 pySCENIC pipeline

  bash scripts/run_epi_main.sh          # all
  bash scripts/run_epi_main.sh 01       # metacell (sample×parent)
  bash scripts/run_epi_main.sh 02       # pySCENIC 02a-02d

Output: results/grn/np_epi_main_v3_main5_v1_pyscenic/
        results/grn/np_epi_main_v3_main5_v1_after_pyscenic/

Env: NP_EPI_VARIANT=main5_v1 (default), CORES=10, NP_EPI_MODE=binary|ecrs|ecrs_vs_necrs
EOF
}

STEP="${1:-all}"

case "$STEP" in
  all)
    step_01; step_02; step_03a; step_03b
    step_04a; step_04b; step_04c; step_04d; step_05; step_06
    ;;
  01) step_01 ;;
  02) step_02 ;;
  02a) step_02a ;;
  02b) step_02b ;;
  02c) step_02c ;;
  02d) step_02d ;;
  03a) step_03a ;;
  03b) step_03b ;;
  04a) step_04a ;;
  04b) step_04b ;;
  04c) step_04c ;;
  04d) step_04d ;;
  05) step_05 ;;
  06) step_06 ;;
  -h|--help|help) usage ;;
  *)
    echo "Unknown step: $STEP" >&2
    usage
    exit 1
    ;;
esac

echo ""
echo "Done: epi_main step=${STEP}"
