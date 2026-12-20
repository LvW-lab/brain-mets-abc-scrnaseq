#!/usr/bin/env python
"""Xing et al. -- assign a cell type to each k-means cluster.

Each cluster gets the cell type whose marker set (Xing et al.) has the highest
mean log-normalised expression in that cluster.

Input:  xing_harmony_integrated_kmeans7.h5ad
Output: xing_harmony_integrated_kmeans7_celltypes.h5ad (obs['celltype_k7'])
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import scanpy as sc

from common import config
from common.sc_helpers import check_raw, resolve_genes

IN_PATH = config.XING_DIR / "xing_harmony_integrated_kmeans7.h5ad"
OUT_PATH = config.XING_DIR / "xing_harmony_integrated_kmeans7_celltypes.h5ad"
OUTDIR = config.outdir("xing", "processing")

CLUSTER_KEY = "kmeans7"
CELLTYPE_KEY = "celltype_k7"

CELLTYPE_MARKERS = {
    "T/NK": ["CD3D", "CD3E", "KLRD1"],
    "B cell": ["CD79A", "CD79B"],
    # "AIF" is kept as in the run for the paper. It is not a gene symbol in the
    # data, so the Myeloid score is LYZ alone.
    "Myeloid": ["LYZ", "AIF"],
    "Fibro/Mural": ["TAGLN", "DCN"],
    "Endothelial": ["RAMP2", "CLDN5"],
    "MTC": ["EPCAM", "KRT8", "KRT19"],
    "Glial": ["TF", "PLP1"],
}
EXTRA_GENES = ["ABCB1", "ABCG2"]


def cluster_to_celltype(adata):
    genes = resolve_genes(adata, sorted({g for gs in CELLTYPE_MARKERS.values() for g in gs}))
    expr = sc.get.obs_df(adata, keys=genes, use_raw=True)
    expr[CLUSTER_KEY] = adata.obs[CLUSTER_KEY].astype(str).values
    means = expr.groupby(CLUSTER_KEY).mean()

    mapping = {}
    print("\nCluster -> cell-type scores:")
    for cluster in means.index:
        scores = {ct: float(means.loc[cluster, [m for m in ms if m in means.columns]].mean())
                  for ct, ms in CELLTYPE_MARKERS.items()
                  if any(m in means.columns for m in ms)}
        mapping[cluster] = max(scores, key=scores.get) if scores else "Unknown"
        print("  Cluster {}:".format(cluster))
        for ct, val in sorted(scores.items(), key=lambda x: -x[1]):
            print("    {:12s}: {:.3f}".format(ct, val))
        print("    -> assigned: {}".format(mapping[cluster]))
    return mapping


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    print(adata)
    check_raw(adata)

    mapping = cluster_to_celltype(adata)
    adata.obs[CELLTYPE_KEY] = adata.obs[CLUSTER_KEY].astype(str).map(mapping).astype("category")
    print("\n" + pd.Series(mapping).sort_index().to_string())

    plot_genes = resolve_genes(
        adata, sorted({g for gs in CELLTYPE_MARKERS.values() for g in gs}) + EXTRA_GENES)
    sc.pl.umap(adata, color=[CELLTYPE_KEY, CLUSTER_KEY], wspace=0.4,
               save="_celltype_k7_kmeans7.png", show=False)
    sc.pl.violin(adata, plot_genes, groupby=CELLTYPE_KEY, use_raw=True, multi_panel=True,
                 rotation=90, stripplot=False,
                 save="_celltype_k7_markers_ABCB1_ABCG2_violin.png", show=False)
    sc.pl.umap(adata, color=plot_genes, use_raw=True, cmap="inferno_r", vmin=0, vmax="p99",
               ncols=4, save="_celltype_k7_markers_ABCB1_ABCG2_inferno_r.png", show=False)

    adata.write_h5ad(OUT_PATH)
    print("Saved -> {}".format(OUT_PATH))


if __name__ == "__main__":
    main()
