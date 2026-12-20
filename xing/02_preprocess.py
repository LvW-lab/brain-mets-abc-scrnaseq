#!/usr/bin/env python
"""Xing et al. -- normalise, select HVGs, scale and run PCA.

If the merged matrix holds raw counts: normalise (10,000 per cell, log1p),
store the full log-normalised matrix in .raw, keep 2,000 HVGs, scale
(max 10) and compute 50 PCs. If it is already normalised, only PCA is
(re)computed.

Input:  xing_all_merged.h5ad
Output: xing_preprocessed_for_harmony.h5ad
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import scanpy as sc

from common import config
from common.sc_helpers import check_normalization

IN_PATH = config.XING_DIR / "xing_all_merged.h5ad"
OUT_PATH = config.XING_DIR / "xing_preprocessed_for_harmony.h5ad"

N_HVG = 2000
N_PCS = 50


def main():
    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    print(adata)

    mode = check_normalization(adata)
    print("Normalisation state: {}".format(mode))

    if mode == "counts":
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        adata.raw = adata.copy()  # full log-normalised matrix, used for all gene plots

        sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat")
        print("HVGs: {}".format(int(adata.var["highly_variable"].sum())))
        adata = adata[:, adata.var["highly_variable"]].copy()

        sc.pp.scale(adata, max_value=10)
        sc.tl.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    elif "X_pca" in adata.obsm and adata.obsm["X_pca"].shape[1] >= N_PCS:
        print("Already normalised; keeping existing PCA.")
    else:
        print("Already normalised; computing PCA.")
        sc.tl.pca(adata, n_comps=N_PCS, svd_solver="arpack")

    adata.write_h5ad(OUT_PATH)
    print("Saved -> {}".format(OUT_PATH))


if __name__ == "__main__":
    main()
