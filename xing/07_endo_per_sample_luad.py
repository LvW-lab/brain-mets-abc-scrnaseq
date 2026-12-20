#!/usr/bin/env python
"""Xing et al. -- endothelial ABCB1 / ABCG2 per NSCLC-LUAD sample (Fig. 6F).

Endothelial cells of NSCLC-LUAD brain metastases, one violin per sample
(samples with at least 8 or 10 endothelial cells; one figure per threshold),
ordered by mean expression. Variation between patients is tested with
Kruskal-Wallis and one-way ANOVA (with epsilon^2 / eta^2 effect sizes) and
Levene's test.

Input: xing_harmony_integrated_kmeans7_celltypes.h5ad
       metadata_sc.txt (Xing et al. sample table; tab-separated, with
       FileID, SampleID and "Cancer subtype" columns)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import scanpy as sc

from common import config
from common.sc_helpers import (check_raw, compute_stats, extract_expression,
                               interpatient_annotation, resolve_genes,
                               save_violin_jitter, subset_celltype,
                               test_interpatient_variation)

IN_PATH = config.XING_DIR / "xing_harmony_integrated_kmeans7_celltypes.h5ad"
META_PATH = config.XING_DIR / "metadata_sc.txt"
OUTDIR = config.outdir("xing", "endothelial_per_sample")

CELLTYPE_KEY = "celltype_k7"
TARGET_CELL = "Endothelial"
CANCER_TYPE = "NSCLC-LUAD"
GENES = ["ABCB1", "ABCG2"]
MIN_CELLS_VARIANTS = [8, 10]
GENE_COLORS = {"ABCB1": "#4393C3", "ABCG2": "#B07AA1"}


def annotate_samples(adata):
    """Add sample_id and cancer_type from the Xing et al. metadata table."""
    meta = pd.read_csv(META_PATH, sep="\t")
    meta.columns = meta.columns.str.strip()
    meta = meta.set_index("FileID")
    print("Metadata loaded: {} rows".format(len(meta)))

    file_ids = adata.obs["sample"].astype(str)
    adata.obs["sample_id"] = file_ids.map(meta["SampleID"].to_dict()).fillna(file_ids).astype("category")
    adata.obs["cancer_type"] = file_ids.map(meta["Cancer subtype"].to_dict()).fillna("Unknown").astype("category")

    missing = file_ids[~file_ids.isin(meta.index)].unique()
    if len(missing):
        print("WARNING: FileIDs not found in metadata: {}".format(list(missing)))
    print(adata.obs[["sample_id", "cancer_type"]].drop_duplicates()
          .sort_values("sample_id").to_string(index=False))
    return adata


def plot_per_sample(endo, gene, min_cells, stats_rows, test_rows):
    print("  [{}] min_cells={}".format(gene, min_cells))
    expr = extract_expression(endo, gene)
    sample_ids = endo.obs["sample_id"].astype(str)
    data = {s: expr.values[(sample_ids == s).values] for s in sorted(sample_ids.unique())}

    for s, vals in data.items():
        print("    {:>12}  {:>8,}  {}".format(s, len(vals), "yes" if len(vals) >= min_cells else "no"))
    samples = [s for s in data if len(data[s]) >= min_cells]
    if not samples:
        print("    No samples meet min_cells={} -- skipping.".format(min_cells))
        return
    samples = sorted(samples, key=lambda s: np.mean(data[s]), reverse=True)

    test_row = test_interpatient_variation(samples, data, gene, min_cells,
                                           extra={"cancer_type": CANCER_TYPE})
    test_rows.append(test_row)

    save_violin_jitter(
        groups=samples, data_by_group=data,
        colors=[GENE_COLORS.get(gene, "#4393C3")] * len(samples),
        title="Endothelial cells -- {} samples (\u2265{} cells)".format(CANCER_TYPE, min_cells),
        ylabel="{} expression (log-norm)".format(gene),
        out_file=OUTDIR / "endo_{}_{}_per_sample_minCells{}.png".format(
            gene, CANCER_TYPE.replace("-", "_"), min_cells),
        width_per_group=0.55,
        annotation=interpatient_annotation(test_row), headroom=0.22,
    )

    df = compute_stats(samples, data, gene=gene, group_label="sample")
    df.insert(0, "min_cells", min_cells)
    df.insert(0, "cancer_type", CANCER_TYPE)
    stats_rows.append(df)


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    check_raw(adata)

    adata = annotate_samples(adata)
    endo = subset_celltype(adata, CELLTYPE_KEY, TARGET_CELL)
    endo = endo[endo.obs["cancer_type"].astype(str) == CANCER_TYPE].copy()
    print("{} endothelial cells: {:,}".format(CANCER_TYPE, endo.n_obs))
    if endo.n_obs == 0:
        raise ValueError("No {} endothelial cells.".format(CANCER_TYPE))

    genes = resolve_genes(endo, GENES)
    stats_rows, test_rows = [], []
    for min_cells in MIN_CELLS_VARIANTS:
        for gene in genes:
            plot_per_sample(endo, gene, min_cells, stats_rows, test_rows)

    slug = CANCER_TYPE.replace("-", "_")
    if stats_rows:
        pd.concat(stats_rows, ignore_index=True).to_csv(
            OUTDIR / "xing_endo_{}_per_sample_stats.tsv".format(slug),
            sep="\t", index=False, float_format="%.4f")
    if test_rows:
        tests = pd.DataFrame(test_rows)
        tests.to_csv(OUTDIR / "xing_endo_{}_interpatient_tests.tsv".format(slug),
                     sep="\t", index=False, float_format="%.4g")
        print(tests.to_string(index=False))
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
