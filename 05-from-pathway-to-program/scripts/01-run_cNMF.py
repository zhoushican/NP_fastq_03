"""Run cNMF pipeline (non-interactive version of 01-run_cNMF.ipynb)."""

from pathlib import Path

import pandas as pd
import scanpy as sc
from cnmf import cNMF

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "ifnb_pbmc"
OUTPUT_DIR = ROOT / "data" / "ifnb_pbmc_cNMF"
H5AD = ROOT / "data" / "ifnb_pbmc.h5ad"


def main() -> None:
    mtx_file = DATA / "counts.mtx.gz"
    feat_file = DATA / "genes.tsv.gz"
    bc_file = DATA / "metadata.tsv.gz"

    adata = sc.read_mtx(mtx_file).T
    adata.var_names = pd.read_csv(feat_file, header=None)[0].values
    adata.obs = pd.read_csv(bc_file, sep="\t", index_col=0)

    adata.write_h5ad(H5AD, compression="gzip")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    cnmf_obj = cNMF(output_dir=str(OUTPUT_DIR))

    cnmf_obj.prepare(
        counts_fn=str(H5AD),
        components=[10, 12, 14, 16, 18, 20, 22, 24],
        n_iter=20,
        seed=14,
        num_highvar_genes=2000,
    )
    cnmf_obj.factorize_multi_process(total_workers=8)
    cnmf_obj.combine()
    cnmf_obj.k_selection_plot()
    cnmf_obj.consensus(k=20, density_threshold=0.02)

    usage, spectra_scores, spectra_tpm, top_genes = cnmf_obj.load_results(
        K=20,
        density_threshold=0.02,
    )

    usage.to_csv(OUTPUT_DIR / "usage.csv")
    spectra_scores.to_csv(OUTPUT_DIR / "spectra_scores.csv")
    spectra_tpm.to_csv(OUTPUT_DIR / "spectra_tpm.csv")
    top_genes.to_csv(OUTPUT_DIR / "top_genes.csv")

    print("cNMF finished.")
    print("usage:", usage.shape)
    print("spectra_scores:", spectra_scores.shape)
    print("spectra_tpm:", spectra_tpm.shape)
    print("top_genes:", top_genes.shape)


if __name__ == "__main__":
    main()
