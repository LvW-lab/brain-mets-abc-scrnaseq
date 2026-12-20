#!/usr/bin/env python
"""Xing et al. -- ABCB1 / ABCG2 in endothelial vs mural/fibroblast cells (Fig. 6B).

Uses the cell types from 05_assign_celltypes.py; all endothelial and all
Fibro/Mural cells are pooled. Two-sided Mann-Whitney U per gene,
BH-adjusted across the genes.

Input: xing_harmony_integrated_kmeans7_celltypes.h5ad
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import scanpy as sc

from common import config
from common.sc_helpers import (banner, check_raw, compare_two_groups,
                               extract_expression, resolve_genes)

IN_PATH = config.XING_DIR / "xing_harmony_integrated_kmeans7_celltypes.h5ad"
OUTDIR = config.outdir("xing", "endo_vs_mural")

CELLTYPE_KEY = "celltype_k7"
ENDO_LABEL = "Endothelial"
MURAL_LABEL = "Fibro/Mural"
GENES = ["ABCB1", "ABCG2"]

ENDO_COLOR = "#4393C3"
MURAL_COLOR = "#B07AA1"


def main():
    banner("Xing -- Endothelial vs Fibro/Mural, {}".format(" / ".join(GENES)))
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    check_raw(adata)

    labels = adata.obs[CELLTYPE_KEY].astype(str)
    for label in (ENDO_LABEL, MURAL_LABEL):
        if label not in set(labels):
            raise ValueError("'{}' not in obs['{}']: {}".format(
                label, CELLTYPE_KEY, sorted(set(labels))))

    sub = adata[labels.isin([ENDO_LABEL, MURAL_LABEL]).values].copy()
    sub.obs["comparison_group"] = np.where(
        sub.obs[CELLTYPE_KEY].astype(str) == ENDO_LABEL, ENDO_LABEL, "Mural")
    is_endo = (sub.obs["comparison_group"] == ENDO_LABEL).values
    print("  Endothelial cells: {:,}".format(int(is_endo.sum())))
    print("  Mural cells:       {:,}".format(int((~is_endo).sum())))

    sc.pl.umap(sub, color="comparison_group",
               palette={ENDO_LABEL: ENDO_COLOR, "Mural": MURAL_COLOR},
               title="Endothelial vs Mural cells", save="_endo_vs_mural_umap.png", show=False)

    data = {}
    for gene in resolve_genes(sub, GENES):
        expr = extract_expression(sub, gene).values
        data[gene] = (expr[is_endo], expr[~is_endo])

    compare_two_groups(
        data, labels=["Endothelial", "Mural/\nFibroblast"], colors=[ENDO_COLOR, MURAL_COLOR],
        outdir=OUTDIR, file_prefix="endo_vs_mural", stats_name="endo_vs_mural_stats.tsv",
        group_names=("endothelial", "mural"), ylabel="Expression (log-norm)",
    )
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
