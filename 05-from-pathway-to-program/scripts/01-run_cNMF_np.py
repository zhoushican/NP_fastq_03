"""Run cNMF on NP v3-main5 export (from 00-export_for_cnmf.R)."""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import scanpy as sc
from cnmf import cNMF

ROOT = Path(__file__).resolve().parent.parent
PROJECT_ROOT = ROOT.parent

# Prefer explicit NP_EPI_PROGRAM_OUT (points at .../global or .../lineage_*),
# else NP_PROGRAM_DIRNAME under results/.
PROGRAM_OUT = os.environ.get("NP_EPI_PROGRAM_OUT", "")
if PROGRAM_OUT:
    BASE = Path(PROGRAM_OUT)
    if not BASE.is_absolute():
        BASE = (ROOT / PROGRAM_OUT).resolve()
else:
    PROGRAM_DIRNAME = os.environ.get(
        "NP_PROGRAM_DIRNAME", "epithelial_program_v3_main5_v1/global"
    )
    BASE = PROJECT_ROOT / "results" / PROGRAM_DIRNAME

INPUT_DIR = BASE / "cnmf_input"
OUTPUT_DIR = BASE / "cnmf"
H5AD = INPUT_DIR / "epithelial_keep.h5ad"

CNMF_K = int(os.environ.get("CNMF_K", "16"))
COMPONENTS = [int(x) for x in os.environ.get("CNMF_COMPONENTS", "8,10,12,14,16,18,20").split(",")]
N_ITER = int(os.environ.get("CNMF_N_ITER", "20"))
WORKERS = int(os.environ.get("CNMF_WORKERS", "8"))
HIGHVAR = int(os.environ.get("CNMF_HIGHVAR", "2000"))
DENSITY = float(os.environ.get("CNMF_DENSITY", "0.02"))


def load_adata() -> sc.AnnData:
    mtx_file = INPUT_DIR / "counts.mtx.gz"
    feat_file = INPUT_DIR / "genes.tsv.gz"
    meta_file = INPUT_DIR / "metadata.tsv.gz"

    if not mtx_file.exists():
        raise FileNotFoundError(
            f"Missing {mtx_file}. Run: pixi run Rscript scripts/00-export_for_cnmf.R"
        )

    adata = sc.read_mtx(mtx_file).T
    adata.var_names = pd.read_csv(feat_file, header=None)[0].astype(str).values
    adata.obs = pd.read_csv(meta_file, sep="\t", index_col=0)
    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names_make_unique()
    return adata


def main() -> None:
    adata = load_adata()
    INPUT_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(H5AD, compression="gzip")

    cnmf_obj = cNMF(output_dir=str(OUTPUT_DIR))
    cnmf_obj.prepare(
        counts_fn=str(H5AD),
        components=COMPONENTS,
        n_iter=N_ITER,
        seed=14,
        num_highvar_genes=HIGHVAR,
    )
    cnmf_obj.factorize_multi_process(total_workers=WORKERS)
    cnmf_obj.combine()
    cnmf_obj.k_selection_plot()
    cnmf_obj.consensus(k=CNMF_K, density_threshold=DENSITY)

    usage, spectra_scores, spectra_tpm, top_genes = cnmf_obj.load_results(
        K=CNMF_K,
        density_threshold=DENSITY,
    )

    # Keep anonymous P1..PK labels until biological interpretation
    usage.columns = [f"P{i}" for i in range(1, usage.shape[1] + 1)]
    spectra_scores.columns = usage.columns
    spectra_tpm.columns = usage.columns
    if hasattr(top_genes, "columns"):
        top_genes.columns = usage.columns

    usage.to_csv(OUTPUT_DIR / "usage.csv")
    spectra_scores.to_csv(OUTPUT_DIR / "spectra_scores.csv")
    spectra_tpm.to_csv(OUTPUT_DIR / "spectra_tpm.csv")
    top_genes.to_csv(OUTPUT_DIR / "top_genes.csv")

    with open(OUTPUT_DIR / "CNMF_RUN_INFO.txt", "w", encoding="utf-8") as fh:
        fh.write(f"base={BASE}\n")
        fh.write(f"k={CNMF_K}\n")
        fh.write(f"components={COMPONENTS}\n")
        fh.write(f"n_iter={N_ITER}\n")
        fh.write(f"workers={WORKERS}\n")
        fh.write(f"highvar={HIGHVAR}\n")
        fh.write(f"density={DENSITY}\n")
        fh.write(f"n_cells={adata.n_obs}\n")
        fh.write(f"n_genes={adata.n_vars}\n")
        fh.write("program_labels=P1..Pk (pre-interpretation)\n")

    print("cNMF finished.")
    print("K:", CNMF_K)
    print("usage:", usage.shape)
    print("spectra_scores:", spectra_scores.shape)
    print("top_genes:", top_genes.shape)
    print("output:", OUTPUT_DIR)


if __name__ == "__main__":
    main()
