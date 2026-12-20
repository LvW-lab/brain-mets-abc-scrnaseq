#!/usr/bin/env python
"""Biermann et al. -- endothelial ABCB1 / ABCG2 in brain (MBM) vs extracranial
(MPM) melanoma metastases (Fig. 6D).

  pooled   all MBM vs all MPM endothelial cells, one figure per gene;
           Mann-Whitney U, BH-adjusted across the genes (Fig. 6D)
  paired   split violins per matched patient pair (01-11) with at least 8 or
           10 endothelial cells on both sides; Mann-Whitney U per pair,
           BH-adjusted across the pairs in each figure

CD45-positive (immune-sorted) samples are excluded.

Input: biermann_harmony_annotated.h5ad (from 01_pipeline.py)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde, mannwhitneyu

from common import config
from common.sc_helpers import (add_biermann_sample_metadata, banner, bh_adjust,
                               check_raw, compare_two_groups, compute_stats,
                               extract_expression, resolve_genes, stars_for_p,
                               subset_celltype)

IN_PATH = config.BIERMANN_DIR / "biermann_harmony_annotated.h5ad"
OUTDIR = config.outdir("biermann", "mbm_vs_mpm")

CELLTYPE_KEY = "cell_type"
TARGET_CELL = "Endothelial"
GENES = ["ABCB1", "ABCG2"]

MBM_COLOR = "#4393C3"
MPM_COLOR = "#D6604D"

PAIRED_NUMS = list(range(1, 12))  # patients with both an MBM and an MPM sample
MIN_CELLS_VARIANTS = [8, 10]


# ------------------------------------------------------------
# split violin: MBM left, MPM right, cells jittered inside each half
# ------------------------------------------------------------

def _kde_half(ax, pos, data, side, color, half_w, seed):
    if data is None or len(data) == 0:
        return
    sign = -1 if side == "left" else 1

    if len(data) >= 3:
        lo, hi = float(np.percentile(data, 1)), float(np.percentile(data, 99))
        if lo >= hi:
            lo, hi = float(np.min(data)), float(np.max(data))
        if lo < hi:
            try:
                y = np.linspace(lo, hi, 300)
                density = gaussian_kde(data)(y)
                if density.max() > 0:
                    density = density / density.max() * half_w * 0.90
                ax.fill_betweenx(y, pos, pos + sign * density, color=color, alpha=0.35,
                                 linewidth=0, zorder=2)
                ax.plot(pos + sign * density, y, color="#333333", linewidth=0.7, zorder=3)
            except np.linalg.LinAlgError:
                pass

    offsets = np.random.default_rng(seed).uniform(0.06 * half_w, half_w * 0.85, size=len(data))
    ax.scatter(pos + sign * offsets, data, s=8, color=color, alpha=0.65, edgecolor="none", zorder=4)
    med = float(np.median(data))
    ax.hlines(med, *sorted([pos, pos + sign * half_w * 0.60]), colors="black",
              linewidths=2.0, zorder=5)


def draw_split_violin(ax, pos, mbm_data, mpm_data, width=0.80):
    _kde_half(ax, pos, mbm_data, "left", MBM_COLOR, width / 2, seed=1000 + pos)
    _kde_half(ax, pos, mpm_data, "right", MPM_COLOR, width / 2, seed=2000 + pos)


def values_by_pair(endo, gene):
    expr = extract_expression(endo, gene).values
    out = {}
    for stype in ("MBM", "MPM"):
        out[stype] = {}
        for p in PAIRED_NUMS:
            mask = ((endo.obs["sample_type"] == stype) & (endo.obs["pair_num"] == p)).values
            if mask.any():
                out[stype][p] = expr[mask]
    return out["MBM"], out["MPM"]


def plot_split_filtered(endo, gene, min_cells, descriptive_rows, sig_rows):
    print("  [{}] split violin, min_cells={} per side".format(gene, min_cells))
    mbm, mpm = values_by_pair(endo, gene)
    pairs = [p for p in PAIRED_NUMS
             if len(mbm.get(p, [])) >= min_cells and len(mpm.get(p, [])) >= min_cells]
    for p in PAIRED_NUMS:
        print("    {:02d}  MBM {:>6,}  MPM {:>6,}  {}".format(
            p, len(mbm.get(p, [])), len(mpm.get(p, [])), "yes" if p in pairs else "no"))
    if not pairs:
        print("    No pairs meet min_cells={} on both sides -- skipping.".format(min_cells))
        return

    raw_p = [float(mannwhitneyu(mbm[p], mpm[p], alternative="two-sided")[1]) for p in pairs]
    adj_p = bh_adjust(raw_p)

    fig, ax = plt.subplots(figsize=(max(4.0, len(pairs) * 0.80 + 2.5), 3.8))
    ax.set_facecolor("white")
    ax.grid(False)
    y_max = max(max(mbm[p].max(), mpm[p].max()) for p in pairs)
    y_min = min(min(mbm[p].min(), mpm[p].min()) for p in pairs)
    y_range = (y_max - y_min) + 1e-9
    for i, p in enumerate(pairs):
        draw_split_violin(ax, i, mbm[p], mpm[p])
        ax.text(i, max(mbm[p].max(), mpm[p].max()) + 0.06 * y_range, stars_for_p(adj_p[i]),
                ha="center", va="bottom", fontsize=11, zorder=6)

    ax.set_xticks(range(len(pairs)))
    ax.set_xticklabels(["{:02d}".format(p) for p in pairs], fontsize=11)
    ax.set_xlabel("Patient pair", fontsize=10)
    ax.set_ylabel("{} expression (log-norm)".format(gene), fontsize=10)
    ax.set_title("{} -- brain (left) vs peripheral (right), \u2265{} cells/side".format(
        gene, min_cells), fontsize=11, fontweight="bold", pad=10)
    ax.set_xlim(-0.6, len(pairs) - 0.4)
    ax.set_ylim(y_min - 0.08 * y_range, y_max + 0.22 * y_range)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.legend(handles=[
        Line2D([0], [0], color=MBM_COLOR, linewidth=9, alpha=0.85, label="MBM -- brain metastasis"),
        Line2D([0], [0], color=MPM_COLOR, linewidth=9, alpha=0.85, label="MPM -- peripheral metastasis"),
    ], loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=9)
    plt.tight_layout()
    out = OUTDIR / "endo_{}_split_MBM_MPM_minCells{}.png".format(gene, min_cells)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("  Saved: {}".format(out.name))

    for stype, by_pair in (("MBM", mbm), ("MPM", mpm)):
        labels = ["{}{:02d}".format(stype, p) for p in pairs]
        df = compute_stats(labels, dict(zip(labels, (by_pair[p] for p in pairs))),
                           gene=gene, group_label="sample")
        df.insert(0, "min_cells", min_cells)
        df.insert(0, "sample_type", stype)
        descriptive_rows.append(df)
    for p, rp, ap in zip(pairs, raw_p, adj_p):
        sig_rows.append({"gene": gene, "min_cells": min_cells, "pair": "{:02d}".format(p),
                         "n_mbm": len(mbm[p]), "n_mpm": len(mpm[p]),
                         "mannwhitney_p": rp, "bh_adjusted_p": float(ap),
                         "significance": stars_for_p(ap)})


def main():
    sc.settings.set_figure_params(dpi=150, frameon=False)
    sc.settings.figdir = str(OUTDIR)
    banner("Biermann -- endothelial {} in MBM vs MPM".format(" / ".join(GENES)))

    print("Loading: {}".format(IN_PATH))
    adata = sc.read_h5ad(IN_PATH)
    check_raw(adata)
    adata = add_biermann_sample_metadata(adata)
    endo = subset_celltype(adata, CELLTYPE_KEY, TARGET_CELL)
    print(endo.obs["sample_type"].value_counts().to_string())
    genes = resolve_genes(endo, GENES)

    if "X_umap" in endo.obsm:
        sc.pl.umap(endo, color="clean_id", title="Endothelial cells by sample",
                   save="_endo_by_sample.png", show=False)
        sc.pl.umap(endo, color="sample_type", palette={"MBM": MBM_COLOR, "MPM": MPM_COLOR},
                   title="Endothelial cells by site (MBM / MPM)",
                   save="_endo_by_site.png", show=False)

    banner("Pooled MBM vs MPM")
    is_mbm = (endo.obs["sample_type"] == "MBM").values
    is_mpm = (endo.obs["sample_type"] == "MPM").values
    data = {}
    for gene in genes:
        expr = extract_expression(endo, gene).values
        data[gene] = (expr[is_mbm], expr[is_mpm])
    compare_two_groups(
        data, labels=["MBM", "MPM"], colors=[MBM_COLOR, MPM_COLOR], outdir=OUTDIR,
        file_prefix="endo_pooled_MBM_vs_MPM", stats_name="biermann_endo_pooled_MBM_vs_MPM_tests.tsv",
        group_names=("mbm", "mpm"), combined=False,
    )

    banner("Matched pairs")
    descriptive_rows, sig_rows = [], []
    for min_cells in MIN_CELLS_VARIANTS:
        for gene in genes:
            plot_split_filtered(endo, gene, min_cells, descriptive_rows, sig_rows)
    if descriptive_rows:
        pd.concat(descriptive_rows, ignore_index=True).to_csv(
            OUTDIR / "biermann_endo_paired_descriptive_stats.tsv",
            sep="\t", index=False, float_format="%.4f")
    if sig_rows:
        tests = pd.DataFrame(sig_rows)
        tests.to_csv(OUTDIR / "biermann_endo_MBM_vs_MPM_paired_tests.tsv",
                     sep="\t", index=False, float_format="%.4e")
        print(tests.to_string(index=False))
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
