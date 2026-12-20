#!/usr/bin/env python
"""Xing et al. -- merge the per-sample 10x .h5 files into one AnnData.

Input:  <BM_DATA_DIR>/xing/*.h5 (one file per sample, e.g. OMIX007088-01.h5)
Output: <BM_DATA_DIR>/xing/xing_all_merged.h5ad
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import anndata as ad
import scanpy as sc

from common import config

DATA_DIR = config.XING_DIR
OUT_PATH = DATA_DIR / "xing_all_merged.h5ad"


def main():
    # Skip the pipeline's own outputs (xing_*.h5ad) that live in the same folder.
    files = sorted(f for f in DATA_DIR.iterdir()
                   if f.suffix in (".h5", ".h5ad") and not f.name.startswith("xing_"))
    if not files:
        raise FileNotFoundError("No .h5/.h5ad sample files in {}".format(DATA_DIR))

    adatas, samples = [], []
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
        samples.append(sample)
        print("  {}: {:,} cells x {:,} genes".format(sample, a.n_obs, a.n_vars))

    merged = ad.concat(adatas, axis=0, join="outer", label="sample", keys=samples,
                       merge="same", index_unique=None)
    print(merged)
    print(merged.obs["sample"].value_counts().to_string())
    merged.write_h5ad(OUT_PATH)
    print("Saved merged AnnData -> {}".format(OUT_PATH))


if __name__ == "__main__":
    main()
