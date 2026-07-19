#!/usr/bin/env bash
# Pixi does not run conda post-link hooks; GenomeInfoDbData must be fetched once.
if [[ -n "${CONDA_PREFIX:-}" ]] && [[ ! -d "${CONDA_PREFIX}/lib/R/library/GenomeInfoDbData" ]]; then
  export PREFIX="${CONDA_PREFIX}"
  export PATH="${CONDA_PREFIX}/bin:${PATH}"
  bash "${CONDA_PREFIX}/bin/.bioconductor-genomeinfodbdata-post-link.sh" >/dev/null 2>&1 || true
fi
