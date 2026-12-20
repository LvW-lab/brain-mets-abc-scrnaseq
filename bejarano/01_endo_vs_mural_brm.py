#!/usr/bin/env python
"""Bejarano et al. -- ABCB1 / ABCG2 in endothelial vs mural cells (Fig. 6A).

Input: the pre-annotated endothelial and mural/pericyte objects of Bejarano et
al., converted to Endothelial_cells.h5ad and Mural_cells.h5ad. All endothelial
(EC.identity) and all mural (Peri.identity) subclasses are pooled into one
group each, and cells are restricted to brain metastases (Disease.subtype ==
"BrM"). Counts are normalised (10,000 per cell, log1p) if the matrix is not
log-normalised already.

Test: two-sided Mann-Whitney U per gene, BH-adjusted across the genes.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import scanpy as sc

from common import config
from common.sc_helpers import (banner, check_normalization, compare_two_groups,
                               extract_expression, resolve_genes)

ENDO_PATH = config.BEJARANO_DIR / "Endothelial_cells.h5ad"
MURAL_PATH = config.BEJARANO_DIR / "Mural_cells.h5ad"
OUTDIR = config.outdir("bejarano", "endo_vs_mural")

SUBTYPE_KEY = "Disease.subtype"
SUBTYPE = "BrM"
GENES = ["ABCB1", "ABCG2"]

ENDO_COLOR = "#4393C3"
MURAL_COLOR = "#B07AA1"


def load_lognorm(path):
    print("Loading: {}".format(path))
    adata = sc.read_h5ad(path)
    adata = adata[adata.obs[SUBTYPE_KEY] == SUBTYPE].copy()
    print("  {} cells: {:,}".format(SUBTYPE, adata.n_obs))

    mode = check_normalization(adata)
    print("  Normalisation state: {}".format(mode))
    if mode == "counts":
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
    elif mode != "lognorm":
        raise ValueError("Unexpected matrix in {}: {}".format(path.name, mode))
    return adata


def main():
    banner("Bejarano -- Endothelial vs Mural ({}), {}".format(SUBTYPE, " / ".join(GENES)))
    endo = load_lognorm(ENDO_PATH)
    mural = load_lognorm(MURAL_PATH)

    data = {g: (extract_expression(endo, g, use_raw=False).values,
                extract_expression(mural, g, use_raw=False).values)
            for g in resolve_genes(endo, GENES, use_raw=False)}

    compare_two_groups(
        data, labels=["Endothelial", "Mural"], colors=[ENDO_COLOR, MURAL_COLOR],
        outdir=OUTDIR, file_prefix="endo_vs_mural_{}".format(SUBTYPE),
        stats_name="endo_vs_mural_{}_stats.tsv".format(SUBTYPE),
        group_names=("endothelial", "mural"), combined=False,
    )
    print("\nDone. Figures -> {}".format(OUTDIR))


if __name__ == "__main__":
    main()
