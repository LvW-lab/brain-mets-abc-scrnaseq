"""Input and output locations, overridable through environment variables.

BM_DATA_DIR     folder holding one sub-folder per dataset (bejarano/, xing/,
                biermann/). Intermediate .h5ad files are written next to the
                input data. Default: ~/single-cell/brain-mets
BM_RESULTS_DIR  folder for figures and tables. Default: <repo>/results
"""
import os
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parents[1]

DATA_DIR = Path(os.environ.get("BM_DATA_DIR", Path.home() / "single-cell" / "brain-mets"))
RESULTS_DIR = Path(os.environ.get("BM_RESULTS_DIR", REPO_DIR / "results"))

BEJARANO_DIR = DATA_DIR / "bejarano"
XING_DIR = DATA_DIR / "xing"
BIERMANN_DIR = DATA_DIR / "biermann"


def outdir(*parts):
    """Create and return a results sub-folder."""
    path = RESULTS_DIR.joinpath(*parts)
    path.mkdir(parents=True, exist_ok=True)
    return path
