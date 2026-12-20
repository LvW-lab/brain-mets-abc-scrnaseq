#!/usr/bin/env python
"""Xing et al. -- marker UMAPs (Suppl. Fig. 3) and endothelial VWF/KDR/PECAM1 UMAPs.

Figures on the Harmony UMAP: cell types; ABCB1/ABCG2; endothelial markers
(RAMP2/CLDN5 and PECAM1 (CD31)/VWF/KDR); mural/fibroblast markers
(TAGLN/DCN); and the VWF+/KDR+ co-expressing cells, with their fraction per
cell type.

Input: xing_harmony_integrated_kmeans7_celltypes.h5ad
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import scanpy as sc

from common import config
from common.sc_helpers import (banner, check_raw, fig_of,
                               plot_coexpression_umap, plot_marker_panel,
                               save_fig)

IN_PATH = config.XING_DIR / "xing_harmony_integrated_kmeans7_celltypes.h5ad"
OUTDIR = config.outdir("xing", "marker_umaps")

CELLTYPE_KEY = "celltype_k7"
MARKER_PANELS = {
    "Drug": ["ABCB1", "ABCG2"],
    "EC": ["RAMP2", "CLDN5"],
    "EC2": ["PECAM1", "VWF", "KDR"],
    "Mural": ["TAGLN", "DCN"],
}
COEXPRESSION = ["VWF", "KDR"]


def main():
    banner("Xing -- marker UMAPs")
    sc.settings.set_figure_params(dpi=150, frameon=False)

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    check_raw(adata)

    ax = sc.pl.umap(adata, color=CELLTYPE_KEY, title="Cell type", show=False)
    save_fig(fig_of(ax), OUTDIR, "umap_xing_celltypes")

    for panel, genes in MARKER_PANELS.items():
        print("\n  --- panel '{}': {}".format(panel, ", ".join(genes)))
        plot_marker_panel(adata, genes, OUTDIR, "umap_xing_{}_markers".format(panel),
                          ncols=3, violin_groupby=CELLTYPE_KEY)

    print("\n  --- co-expression: {}".format(" / ".join(COEXPRESSION)))
    plot_coexpression_umap(adata, COEXPRESSION, OUTDIR,
                           "umap_xing_{}_coexpression".format("_".join(COEXPRESSION)),
                           groupby=CELLTYPE_KEY)
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
