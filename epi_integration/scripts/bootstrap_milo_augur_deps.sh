#!/usr/bin/env bash
# Install Bioc/Augur deps into epi_integration env when conda post-link / bioc.org fails.
# Mirrors NP_fastq_01/05-from-pathway-to-program/scripts/bootstrap_bioc_dbs.sh.
# Strategy: prefer copying from NP_fastq_01's R 4.4.3 libs (offline-safe);
# fall back to westlake mirror for GenomeInfoDbData.
set -euo pipefail
export PATH="${HOME}/.pixi/bin:${PATH}"

MODULE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
L03="${MODULE}/.pixi/envs/default/lib/R/library"
L01_PROG="/home/zsc/projects/NP_fastq_01/05-from-pathway-to-program/.pixi/envs/default/lib/R/library"
L01_INT="/home/zsc/projects/NP_fastq_01/03-integration/.pixi/envs/default/lib/R/library"
MIRROR="https://mirrors.westlake.edu.cn/bioconductor/packages/3.20/data/annotation/src/contrib"

copy_pkg() { # $1 pkg, $2 src lib
  [[ -d "$L03/$1" ]] && return 0
  [[ -d "$2/$1" ]] && cp -r "$2/$1" "$L03/" && echo "copied $1" || return 1
}

# GenomeInfoDbData: pure data pkg, copy from 01 (or mirror fallback)
if [[ ! -d "$L03/GenomeInfoDbData" ]]; then
  copy_pkg GenomeInfoDbData "$L01_PROG" || copy_pkg GenomeInfoDbData "$L01_INT" || {
    R="${MODULE}/.pixi/envs/default/bin/R"
    curl -fsSL --retry 3 -o /tmp/gid.tar.gz "${MIRROR}/GenomeInfoDbData_1.2.13.tar.gz"
    "$R" CMD INSTALL -l "$L03" /tmp/gid.tar.gz && rm -f /tmp/gid.tar.gz
  }
fi

# Augur + tidymodels closure from 01 03-integration
for p in Augur sparseMatrixStats tester recipes parsnip rsample yardstick hardhat \
         furrr glmnet randomForest pbmcapply gower timeDate prodlim lava clock \
         diagram shape iterators foreach pals mapproj maps dichromat ipred class \
         rpart nnet lubridate timechange readr vroom tzdb hms bit64 bit; do
  copy_pkg "$p" "$L01_INT" || true
done

pixi run Rscript -e 'suppressPackageStartupMessages({library(SingleCellExperiment);library(miloR);library(Augur);library(readr)}); cat("deps OK\n")'
