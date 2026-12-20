#!/usr/bin/env python
"""Biermann et al. -- merge, QC, preprocessing, Harmony, k-means and EC annotation.

Steps (UMAP checkpoints along the way):
  0  merge the per-sample 10x .h5 files (or load the merged file if present)
  1  UMAP of the merged data before QC
  2  QC: genes in >= 30 cells; cells with > 200 genes, 500-10,000 genes,
     1,000-100,000 counts and < 20% mitochondrial counts
  3  normalise (10,000 per cell, log1p; full matrix kept in .raw), 2,000 HVGs
     (Seurat v3), scale, PCA (50 PCs)
  4  UMAP before Harmony
  5  Harmony on sample (30 PCs in), neighbours and UMAP on 20 Harmony dims
  6  k-means (k = 20) on the Harmony dims
  7  marker UMAPs and per-cluster violins (EC markers + MARKER_PANELS)
  8  clusters with mean CLDN5 and RAMP2 >= EC_THRESHOLD are endothelial

Input:  <BM_DATA_DIR>/biermann/*.h5 (GSE185386 *_filtered.h5 files)
Output: biermann_all_merged.h5ad, biermann_harmony_annotated.h5ad
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import anndata as ad
import numpy as np
import scanpy as sc
import scanpy.external as sce
from sklearn.cluster import KMeans

from common import config
from common.sc_helpers import (CBAR_LABEL, banner, check_normalization, fig_of,
                               plot_marker_panel, safe_name, save_fig)

DATA_DIR = config.BIERMANN_DIR
MERGED_PATH = DATA_DIR / "biermann_all_merged.h5ad"
OUT_PATH = DATA_DIR / "biermann_harmony_annotated.h5ad"
OUTDIR = config.outdir("biermann", "processing")

N_HVG = 2000
N_PCS_HARMONY = 30
N_HARMONY_DIMS = 20
N_NEIGHBORS = 20

N_CLUSTERS = 20
RANDOM_STATE = 42

EC_MARKERS = ["CLDN5", "RAMP2"]
EC_THRESHOLD = 0.5  # minimum cluster mean (log-norm) of every EC marker

MARKER_PANELS = {
    "Drug": ["ABCB1", "ABCG2"],
    "Mural": ["DCN", "TAGLN"],
    "EC2": ["PECAM1", "VWF", "KDR"],
}

MAX_CELLS = 80000  # random subsample (seed 0) before QC; None to use all cells


def merge_samples():
    banner("STEP 0 -- Merging samples")
    # Skip the pipeline's own outputs (biermann_*.h5ad) that live in the same folder.
    files = sorted(f for f in DATA_DIR.iterdir()
                   if f.suffix in (".h5", ".h5ad") and not f.name.startswith("biermann_"))
    if not files:
        raise FileNotFoundError("No .h5/.h5ad files in {}".format(DATA_DIR))

    adatas, keys = [], []
    for path in files:
        try:
            a = sc.read_h5ad(path)
        except Exception:
            a = sc.read_10x_h5(path)
        sample = re.sub(r"\s+", "_", path.stem)
        a.var_names_make_unique()
        a.obs_names = ["{}-{}".format(bc, sample) for bc in a.obs_names.astype(str)]
        a.obs["sample"] = sample
        adatas.append(a)
        keys.append(sample)
        print("  {}: {:,} cells x {:,} genes".format(sample, a.n_obs, a.n_vars))

    merged = ad.concat(adatas, axis=0, join="outer", label="sample", keys=keys,
                       merge="same", index_unique=None)
    print("\nMerged: {:,} cells x {:,} genes".format(merged.n_obs, merged.n_vars))
    merged.write_h5ad(MERGED_PATH)
    print("Saved -> {}".format(MERGED_PATH))
    return merged


def umap_raw(adata):
    banner("STEP 1 -- UMAP on merged data (pre-QC)")
    a = adata.copy()
    if check_normalization(a) == "counts":
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
    sc.tl.pca(a, n_comps=50, svd_solver="arpack")
    sc.pp.neighbors(a, n_pcs=N_PCS_HARMONY, n_neighbors=N_NEIGHBORS)
    sc.tl.umap(a)
    sc.pl.umap(a, color="sample", title="UMAP -- raw merged data, by sample (pre-QC)",
               save="_01_raw_bySample.png", show=False)


def run_qc(adata):
    banner("STEP 2 -- QC filtering")
    a = adata.copy()
    a.var["mt"] = a.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True)
    print("  Mitochondrial genes: {}".format(int(a.var["mt"].sum())))

    qc_keys = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
    sc.pl.violin(a, keys=qc_keys, jitter=0.4, multi_panel=True,
                 save="_02a_qcViolin_preFilter.png", show=False)

    sc.pp.filter_genes(a, min_cells=30)
    sc.pp.filter_cells(a, min_genes=200)
    qc = a.obs
    keep = ((qc["n_genes_by_counts"] > 500) & (qc["n_genes_by_counts"] < 10000)
            & (qc["total_counts"] > 1000) & (qc["total_counts"] < 100000)
            & (qc["pct_counts_mt"] < 20.0))
    n_before = a.n_obs
    a = a[keep].copy()
    print("  Cells after QC: {:,} -> {:,} ({:,} genes)".format(n_before, a.n_obs, a.n_vars))
    print(a.obs["sample"].value_counts().to_string())

    sc.pl.violin(a, keys=qc_keys, jitter=0.4, multi_panel=True,
                 save="_02b_qcViolin_postFilter.png", show=False)
    return a


def preprocess(adata):
    banner("STEP 3 -- normalise -> HVG -> scale -> PCA")
    a = adata.copy()
    if check_normalization(a) == "counts":
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
    # Full log-normalised matrix in .raw, so non-HVG markers stay available for plots.
    a.raw = a.copy()

    sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, flavor="seurat_v3")
    a = a[:, a.var["highly_variable"]].copy()
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=50, svd_solver="arpack")
    sc.pl.pca_variance_ratio(a, n_pcs=50, save="_03_pcaVariance.png", show=False)
    return a


def umap_pre_harmony(adata):
    banner("STEP 4 -- UMAP pre-Harmony")
    a = adata.copy()
    sc.pp.neighbors(a, n_pcs=N_PCS_HARMONY, n_neighbors=N_NEIGHBORS)
    sc.tl.umap(a)
    sc.pl.umap(a, color="sample", title="UMAP -- post-QC, pre-Harmony (batch effects)",
               save="_04_preHarmony_bySample.png", show=False)


def run_harmony(adata):
    banner("STEP 5 -- Harmony batch correction")
    sce.pp.harmony_integrate(adata, key="sample", basis="X_pca", adjusted_basis="X_pca_harmony")
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=N_NEIGHBORS, n_pcs=N_HARMONY_DIMS)
    sc.tl.umap(adata)
    sc.pl.umap(adata, color="sample", title="UMAP -- Harmony-corrected, by sample",
               save="_05_harmony_bySample.png", show=False)
    return adata


def run_kmeans(adata):
    banner("STEP 6 -- K-means clustering (k = {})".format(N_CLUSTERS))
    X = adata.obsm["X_pca_harmony"][:, :N_HARMONY_DIMS]
    labels = KMeans(n_clusters=N_CLUSTERS, random_state=RANDOM_STATE, n_init=10).fit_predict(X)
    adata.obs["kmeans"] = [str(c) for c in labels]
    adata.obs["kmeans"] = adata.obs["kmeans"].astype("category")
    print(adata.obs["kmeans"].value_counts().sort_index().to_string())
    sc.pl.umap(adata, color=["sample", "kmeans"], wspace=0.5,
               title=["Harmony UMAP -- by sample",
                      "Harmony UMAP -- K-means (k={})".format(N_CLUSTERS)],
               save="_06_harmony_kmeans.png", show=False)
    return adata


def plot_markers(adata):
    banner("STEP 7 -- marker UMAPs")
    panels = {"EC": EC_MARKERS, **MARKER_PANELS}
    found = {}
    for panel, genes in panels.items():
        print("\n  --- panel '{}': {}".format(panel, ", ".join(genes)))
        tag = safe_name(panel)
        found[panel] = plot_marker_panel(
            adata, genes, OUTDIR, "umap_07_{}_markers".format(tag),
            violin_groupby="kmeans", violin_name="violin_07b_{}_markers_violin".format(tag))
    return found["EC"]


def annotate_endothelial(adata, markers):
    banner("STEP 8 -- Endothelial cluster annotation")
    if not markers:
        print("  No EC markers available -- labelling all cells 'Unknown'.")
        adata.obs["cell_type"] = "Unknown"
        return adata

    X_ec = sc.get.obs_df(adata, keys=markers, use_raw=True).values
    clusters = sorted(adata.obs["kmeans"].cat.categories.tolist(), key=int)
    print("  {:>8}  ".format("Cluster") + "  ".join("{:>10}".format(m) for m in markers))

    ec_clusters, cluster_means = [], {}
    for cl in clusters:
        mean_expr = X_ec[(adata.obs["kmeans"] == cl).values].mean(axis=0)
        cluster_means[cl] = float(mean_expr.mean())
        is_ec = bool(np.all(mean_expr >= EC_THRESHOLD))
        if is_ec:
            ec_clusters.append(cl)
        print("  {:>8}  {}{}".format(cl, "  ".join("{:>10.3f}".format(v) for v in mean_expr),
                                     "  [EC]" if is_ec else ""))

    if not ec_clusters:
        top3 = sorted(cluster_means, key=cluster_means.get, reverse=True)[:3]
        print("\n  NOTE: no cluster met EC_THRESHOLD={}; top clusters by mean EC "
              "marker expression: {}".format(EC_THRESHOLD, top3))

    adata.obs["cell_type"] = "Other"
    adata.obs.loc[adata.obs["kmeans"].isin(ec_clusters), "cell_type"] = "Endothelial"
    n_ec = int((adata.obs["cell_type"] == "Endothelial").sum())
    print("\n  Endothelial clusters: {}; cells: {:,} / {:,} ({:.1f}%)".format(
        ec_clusters, n_ec, adata.n_obs, 100 * n_ec / adata.n_obs))

    axes = sc.pl.umap(adata, color=["kmeans", "cell_type"], wspace=0.5,
                      title=["K-means clusters (k={})".format(N_CLUSTERS),
                             "Cell type (Endothelial / Other)"], show=False)
    save_fig(fig_of(axes), OUTDIR, "umap_08_celltype")

    dp = sc.pl.dotplot(adata, var_names=markers, groupby="kmeans", use_raw=True,
                       colorbar_title=CBAR_LABEL,
                       title="EC marker expression per K-means cluster", return_fig=True)
    dp.make_figure()
    save_fig(dp.fig, OUTDIR, "dotplot_08b_EC_dotplot")
    return adata


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)
    banner("Biermann -- scRNA-seq pipeline")

    if MERGED_PATH.exists():
        print("Loading merged file: {}".format(MERGED_PATH))
        adata = sc.read_h5ad(MERGED_PATH)
    else:
        adata = merge_samples()
    print("Loaded: {:,} cells x {:,} genes".format(adata.n_obs, adata.n_vars))

    if MAX_CELLS is not None and adata.n_obs > MAX_CELLS:
        idx = np.random.default_rng(seed=0).choice(adata.n_obs, MAX_CELLS, replace=False)
        adata = adata[np.sort(idx)].copy()
        print("Subsampled to {:,} cells (MAX_CELLS={})".format(adata.n_obs, MAX_CELLS))

    umap_raw(adata)
    adata = run_qc(adata)
    adata = preprocess(adata)
    umap_pre_harmony(adata)
    adata = run_harmony(adata)
    adata = run_kmeans(adata)
    ec_markers = plot_markers(adata)
    adata = annotate_endothelial(adata, ec_markers)

    adata.write_h5ad(OUT_PATH)
    print("\nSaved -> {}\nFigures -> {}".format(OUT_PATH, OUTDIR))


if __name__ == "__main__":
    main()
