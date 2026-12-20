#!/usr/bin/env python
"""Xing et al. -- k-means clustering (k = 7) on the Harmony components.

MiniBatchKMeans on the first 20 Harmony components, with UMAPs of the
clusters and a per-cluster violin of marker genes.

Input:  xing_harmony_integrated.h5ad
Output: xing_harmony_integrated_kmeans7.h5ad
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import scanpy as sc
from sklearn.cluster import MiniBatchKMeans

from common import config
from common.sc_helpers import resolve_genes

IN_PATH = config.XING_DIR / "xing_harmony_integrated.h5ad"
OUT_PATH = config.XING_DIR / "xing_harmony_integrated_kmeans7.h5ad"
OUTDIR = config.outdir("xing", "processing")

K = 7
CLUSTER_KEY = "kmeans7"
N_HARMONY_DIMS = 20
MARKER_GENES = ["EPCAM", "KRT8", "KRT19", "RAMP2", "CLDN5", "DCN", "TAGLN"]


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    print(adata)

    X = adata.obsm["X_pca_harmony"][:, :N_HARMONY_DIMS]
    print("Running MiniBatchKMeans (k={}) on {}...".format(K, X.shape))
    kmeans = MiniBatchKMeans(n_clusters=K, random_state=0, batch_size=10000,
                             max_iter=200, n_init=10)
    adata.obs[CLUSTER_KEY] = kmeans.fit_predict(X).astype(str)
    print(adata.obs[CLUSTER_KEY].value_counts().sort_index().to_string())

    sc.pl.umap(adata, color=[CLUSTER_KEY, "sample"], wspace=0.4,
               save="_harmony_kmeans7_sample.png", show=False)

    genes = resolve_genes(adata, MARKER_GENES)
    if genes:
        sc.pl.violin(adata, genes, groupby=CLUSTER_KEY, use_raw=True, multi_panel=True,
                     rotation=90, stripplot=False,
                     save="_harmony_kmeans7_markers_violin.png", show=False)

    adata.write_h5ad(OUT_PATH)
    print("Saved -> {}".format(OUT_PATH))


if __name__ == "__main__":
    main()
