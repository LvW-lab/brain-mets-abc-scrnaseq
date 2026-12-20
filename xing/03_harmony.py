#!/usr/bin/env python
"""Xing et al. -- Harmony integration on sample, neighbours and UMAP.

Harmony corrects the PCs for sample; the neighbour graph (20 neighbours) and
UMAP are built on the first 20 Harmony components.

Input:  xing_preprocessed_for_harmony.h5ad
Output: xing_harmony_integrated.h5ad, umap_harmony_sample.png
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import scanpy as sc
import scanpy.external as sce

from common import config

IN_PATH = config.XING_DIR / "xing_preprocessed_for_harmony.h5ad"
OUT_PATH = config.XING_DIR / "xing_harmony_integrated.h5ad"
OUTDIR = config.outdir("xing", "processing")

N_PCS_INPUT = 30
N_HARMONY_DIMS = 20
N_NEIGHBORS = 20


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    print(adata)

    if "X_pca" not in adata.obsm or adata.obsm["X_pca"].shape[1] < N_PCS_INPUT:
        sc.tl.pca(adata, n_comps=50, svd_solver="arpack")

    print("Running Harmony on X_pca with 'sample' as batch...")
    sce.pp.harmony_integrate(adata, key="sample", basis="X_pca", adjusted_basis="X_pca_harmony")

    if "X_umap" in adata.obsm:
        adata.obsm["X_umap_orig"] = adata.obsm["X_umap"].copy()
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=N_NEIGHBORS, n_pcs=N_HARMONY_DIMS)
    sc.tl.umap(adata)

    sc.pl.umap(adata, color="sample", title="UMAP (Harmony-corrected, colored by sample)",
               save="_harmony_sample.png", show=False)

    adata.write_h5ad(OUT_PATH)
    print("Saved -> {}".format(OUT_PATH))


if __name__ == "__main__":
    main()
