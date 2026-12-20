#!/usr/bin/env python
"""Bejarano et al. -- marker UMAPs of brain-metastasis endothelial and mural cells.

The published objects have no embedding, so one is computed for the BrM
endothelial + mural cells: normalise (10,000 per cell, log1p; full matrix kept
in .raw), 2,000 HVGs (Seurat v3), scaling, PCA (50 PCs), Harmony on patient,
neighbours on 20 Harmony dimensions and UMAP.

Figures: cell class and subclass; ABCB1/ABCG2; endothelial markers
(RAMP2/CLDN5 and PECAM1 (CD31)/VWF/KDR); mural markers (TAGLN/DCN); and the
VWF+/KDR+ co-expressing cells, with their fraction per cell class.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import anndata as ad
import scanpy as sc
import scanpy.external as sce

from common import config
from common.sc_helpers import (banner, check_normalization, fig_of,
                               plot_coexpression_umap, plot_marker_panel,
                               save_fig)

ENDO_PATH = config.BEJARANO_DIR / "Endothelial_cells.h5ad"
MURAL_PATH = config.BEJARANO_DIR / "Mural_cells.h5ad"
OUTDIR = config.outdir("bejarano", "marker_umaps")
OUT_H5AD = config.outdir("bejarano") / "bejarano_BrM_endo_mural_umap.h5ad"

SUBTYPE_KEY = "Disease.subtype"
SUBTYPE = "BrM"
BATCH_KEY = "Patient"

N_HVG = 2000
N_HARMONY_DIMS = 20
N_NEIGHBORS = 20

MARKER_PANELS = {
    "Drug": ["ABCB1", "ABCG2"],
    "EC": ["RAMP2", "CLDN5"],
    "EC2": ["PECAM1", "VWF", "KDR"],
    "Mural": ["TAGLN", "DCN"],
}
COEXPRESSION = ["VWF", "KDR"]


def load_brm(path, cell_class, subclass_key):
    print("Loading: {}".format(path))
    a = sc.read_h5ad(path)
    a = a[a.obs[SUBTYPE_KEY] == SUBTYPE].copy()
    a.obs["cell_class"] = cell_class
    a.obs["subclass"] = a.obs[subclass_key].astype(str)
    a.raw = None
    print("  {} {} cells: {:,}".format(SUBTYPE, cell_class, a.n_obs))
    return a


def build_embedding():
    endo = load_brm(ENDO_PATH, "Endothelial", "EC.identity")
    mural = load_brm(MURAL_PATH, "Mural", "Peri.identity")
    keep = ["cell_class", "subclass", BATCH_KEY, SUBTYPE_KEY]
    endo.obs, mural.obs = endo.obs[keep], mural.obs[keep]
    adata = ad.concat([endo, mural], join="inner", merge="same")
    adata.obs_names_make_unique()
    print("Combined: {:,} cells x {:,} shared genes".format(adata.n_obs, adata.n_vars))

    if check_normalization(adata) != "counts":
        raise ValueError("Expected raw counts in the Bejarano objects.")
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata.copy()

    sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts")
    adata = adata[:, adata.var["highly_variable"]].copy()
    del adata.layers["counts"]
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, svd_solver="arpack")

    sce.pp.harmony_integrate(adata, key=BATCH_KEY, basis="X_pca", adjusted_basis="X_pca_harmony")
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=N_NEIGHBORS, n_pcs=N_HARMONY_DIMS)
    sc.tl.umap(adata)
    adata.write_h5ad(OUT_H5AD)
    print("Saved -> {}".format(OUT_H5AD))
    return adata


def main():
    banner("Bejarano -- marker UMAPs ({} endothelial + mural cells)".format(SUBTYPE))
    sc.settings.set_figure_params(dpi=150, frameon=False)

    if OUT_H5AD.exists():
        print("Loading existing embedding: {}".format(OUT_H5AD))
        adata = sc.read_h5ad(OUT_H5AD)
    else:
        adata = build_embedding()

    axes = sc.pl.umap(adata, color=["cell_class", "subclass"], wspace=0.6, show=False)
    save_fig(fig_of(axes), OUTDIR, "umap_bejarano_cell_class")

    for panel, genes in MARKER_PANELS.items():
        print("\n  --- panel '{}': {}".format(panel, ", ".join(genes)))
        plot_marker_panel(adata, genes, OUTDIR, "umap_bejarano_{}_markers".format(panel),
                          ncols=3, violin_groupby="cell_class")

    print("\n  --- co-expression: {}".format(" / ".join(COEXPRESSION)))
    plot_coexpression_umap(adata, COEXPRESSION, OUTDIR,
                           "umap_bejarano_{}_coexpression".format("_".join(COEXPRESSION)),
                           groupby="cell_class")
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
