#!/usr/bin/env python
"""Biermann et al. -- mural/fibroblast annotation and endothelial vs mural
ABCB1 / ABCG2 (Fig. 6C; Endothelial-vs-Mural UMAP in Suppl. Fig. 3).

The mural/fibroblast cluster is the k-means cluster with the highest mean of
the min-max-normalised cluster means of TAGLN and DCN; its non-endothelial
cells are labelled "Mural". All endothelial and all mural cells are pooled.
Two-sided Mann-Whitney U per gene, BH-adjusted across the genes.

Input:  biermann_harmony_annotated.h5ad (from 01_pipeline.py)
Output: biermann_harmony_annotated_with_mural.h5ad (obs['cell_type_extended'])
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import scanpy as sc

from common import config
from common.sc_helpers import (banner, check_raw, compare_two_groups,
                               extract_expression, resolve_genes)

IN_PATH = config.BIERMANN_DIR / "biermann_harmony_annotated.h5ad"
OUT_PATH = config.BIERMANN_DIR / "biermann_harmony_annotated_with_mural.h5ad"
OUTDIR = config.outdir("biermann", "endo_vs_mural")

CELLTYPE_KEY = "cell_type"
KMEANS_KEY = "kmeans"
ENDO_LABEL = "Endothelial"
MURAL_LABEL = "Mural"

MURAL_MARKERS = ["TAGLN", "DCN"]
GENES = ["ABCB1", "ABCG2"]

ENDO_COLOR = "#4393C3"
MURAL_COLOR = "#B07AA1"


def plot_mural_markers(adata, markers):
    banner("STEP 1 -- mural marker expression")
    found = resolve_genes(adata, markers)
    if not found:
        raise ValueError("None of the mural markers found: {}".format(markers))
    sc.pl.umap(adata, color=found, use_raw=True, cmap="inferno_r", vmin=0, vmax="p99", ncols=2,
               title=["{} (log-norm expression)".format(g) for g in found],
               save="_mural_markers_umap.png", show=False)
    sc.pl.violin(adata, keys=found, groupby=KMEANS_KEY, use_raw=True, rotation=90,
                 save="_mural_markers_violin.png", show=False)
    return found


def identify_mural_cluster(adata, markers):
    banner("STEP 2 -- mural/fibroblast cluster")
    expr = sc.get.obs_df(adata, keys=markers, use_raw=True)
    expr[KMEANS_KEY] = adata.obs[KMEANS_KEY].values
    clusters = sorted(adata.obs[KMEANS_KEY].cat.categories.tolist(), key=int)
    means = expr.groupby(KMEANS_KEY, observed=False)[markers].mean().loc[clusters].astype(float)

    # Min-max normalise each marker across clusters so both weigh equally.
    norm = (means - means.min()) / (means.max() - means.min()).replace(0, 1)
    table = means.copy()
    table["combined_score"] = norm.mean(axis=1)
    print(table.round(3).to_string())

    mural_cluster = table["combined_score"].idxmax()
    print("\n  Mural/fibroblast cluster: {} (combined score {:.3f})".format(
        mural_cluster, table.loc[mural_cluster, "combined_score"]))
    table.to_csv(OUTDIR / "mural_marker_cluster_means.tsv", sep="\t", float_format="%.4f")
    return mural_cluster


def label_mural_cells(adata, mural_cluster):
    banner("STEP 3 -- labelling mural cells")
    adata.obs["cell_type_extended"] = adata.obs[CELLTYPE_KEY].astype(str)
    in_cluster = (adata.obs[KMEANS_KEY] == mural_cluster).values
    is_endo = (adata.obs[CELLTYPE_KEY] == ENDO_LABEL).values
    if (in_cluster & is_endo).any():
        print("  WARNING: {:,} cells in cluster {} are already endothelial; kept as such.".format(
            int((in_cluster & is_endo).sum()), mural_cluster))
    adata.obs.loc[in_cluster & ~is_endo, "cell_type_extended"] = MURAL_LABEL

    print("  Endothelial cells: {:,}".format(int((adata.obs["cell_type_extended"] == ENDO_LABEL).sum())))
    print("  Mural cells:       {:,}".format(int((adata.obs["cell_type_extended"] == MURAL_LABEL).sum())))
    sc.pl.umap(adata, color="cell_type_extended", groups=[ENDO_LABEL, MURAL_LABEL],
               title="Endothelial vs Mural cells", save="_endo_vs_mural_umap.png", show=False)
    return adata


def main():
    banner("Biermann -- mural annotation + Endothelial vs Mural {}".format(" / ".join(GENES)))
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    check_raw(adata)
    if not isinstance(adata.obs[KMEANS_KEY].dtype, pd.CategoricalDtype):
        adata.obs[KMEANS_KEY] = adata.obs[KMEANS_KEY].astype("category")

    markers = plot_mural_markers(adata, MURAL_MARKERS)
    adata = label_mural_cells(adata, identify_mural_cluster(adata, markers))

    banner("STEP 4 -- Endothelial vs Mural")
    group = adata.obs["cell_type_extended"].values
    data = {}
    for gene in resolve_genes(adata, GENES):
        expr = extract_expression(adata, gene).values
        data[gene] = (expr[group == ENDO_LABEL], expr[group == MURAL_LABEL])
    compare_two_groups(
        data, labels=["Endothelial", "Mural/\nFibroblast"], colors=[ENDO_COLOR, MURAL_COLOR],
        outdir=OUTDIR, file_prefix="endo_vs_mural", stats_name="endo_vs_mural_stats.tsv",
        group_names=("endothelial", "mural"), ylabel="Expression (log-norm)",
    )

    adata.write_h5ad(OUT_PATH)
    print("\nSaved -> {}\nFigures -> {}".format(OUT_PATH, OUTDIR))


if __name__ == "__main__":
    main()
