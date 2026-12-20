#!/usr/bin/env python
"""Biermann et al. -- endothelial ABCB1 / ABCG2 per brain-metastasis sample (Fig. 6E).

Endothelial cells of the MBM samples, one violin per sample (samples with at
least 8 or 10 endothelial cells; one figure per threshold), ordered by mean
expression. Variation between patients is tested with Kruskal-Wallis and
one-way ANOVA (with epsilon^2 / eta^2 effect sizes) and Levene's test.

Input: biermann_harmony_annotated.h5ad (from 01_pipeline.py)
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import scanpy as sc

from common import config
from common.sc_helpers import (add_biermann_sample_metadata, check_raw,
                               compute_stats, extract_expression,
                               interpatient_annotation, resolve_genes,
                               save_violin_jitter, subset_celltype,
                               test_interpatient_variation)

IN_PATH = config.BIERMANN_DIR / "biermann_harmony_annotated.h5ad"
OUTDIR = config.outdir("biermann", "mbm_per_sample")

CELLTYPE_KEY = "cell_type"
TARGET_CELL = "Endothelial"
GENES = ["ABCB1", "ABCG2"]
MIN_CELLS_VARIANTS = [8, 10]
GENE_COLORS = {"ABCB1": "#4393C3", "ABCG2": "#B07AA1"}


def plot_per_sample(endo_mbm, gene, min_cells, stats_rows, test_rows):
    print("  [{}] min_cells={}".format(gene, min_cells))
    expr = extract_expression(endo_mbm, gene).values
    ids = endo_mbm.obs["clean_id"].astype(str).values
    all_samples = sorted(set(ids), key=lambda x: int(re.search(r"\d+", x).group()))
    data = {s: expr[ids == s] for s in all_samples}

    for s in all_samples:
        n = len(data[s])
        print("    {:>8}  {:>8,}  {}".format(s, n, "yes" if n >= min_cells else "no"))
    samples = [s for s in all_samples if len(data[s]) >= min_cells]
    if not samples:
        print("    No MBM samples meet min_cells={} -- skipping.".format(min_cells))
        return
    samples = sorted(samples, key=lambda s: np.mean(data[s]), reverse=True)

    test_row = test_interpatient_variation(samples, data, gene, min_cells)
    test_rows.append(test_row)

    save_violin_jitter(
        groups=samples, data_by_group=data,
        colors=[GENE_COLORS.get(gene, "#4393C3")] * len(samples),
        title="Endothelial cells -- MBM samples (\u2265{} cells)".format(min_cells),
        ylabel="{} expression (log-norm)".format(gene),
        out_file=OUTDIR / "endo_{}_MBM_per_sample_minCells{}.png".format(gene, min_cells),
        width_per_group=0.4, annotation=interpatient_annotation(test_row),
    )

    df = compute_stats(samples, data, gene=gene, group_label="sample")
    df.insert(0, "min_cells", min_cells)
    stats_rows.append(df)


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    check_raw(adata)

    adata = add_biermann_sample_metadata(adata)
    endo = subset_celltype(adata, CELLTYPE_KEY, TARGET_CELL)
    endo_mbm = endo[endo.obs["sample_type"] == "MBM"].copy()
    print("MBM endothelial cells: {:,}".format(endo_mbm.n_obs))

    genes = resolve_genes(endo_mbm, GENES)
    stats_rows, test_rows = [], []
    for min_cells in MIN_CELLS_VARIANTS:
        for gene in genes:
            plot_per_sample(endo_mbm, gene, min_cells, stats_rows, test_rows)

    if test_rows:
        tests = pd.DataFrame(test_rows)
        tests.to_csv(OUTDIR / "biermann_endo_MBM_interpatient_tests.tsv",
                     sep="\t", index=False, float_format="%.4g")
        print(tests.to_string(index=False))
    if stats_rows:
        pd.concat(stats_rows, ignore_index=True).to_csv(
            OUTDIR / "biermann_endo_MBM_per_sample_stats.tsv",
            sep="\t", index=False, float_format="%.4f")
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
