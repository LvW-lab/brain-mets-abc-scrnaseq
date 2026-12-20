# ABCB1 / ABCG2 in brain-metastasis endothelial cells (scRNA-seq)

Code for the single-cell RNA-seq analyses of Figure 6 and Supplementary Figure 3:
expression of the drug efflux transporters ABCB1 (P-gp) and ABCG2 (BCRP) in
endothelial versus mural cells of brain metastases, between patients, and
between brain and extracranial metastases.

**The data are not in this repository**, only the code.

## Datasets

| dataset | GEO / OMIX | input the scripts expect |
| --- | --- | --- |
| Bejarano et al. | GSE186344 | `bejarano/Endothelial_cells.h5ad`, `bejarano/Mural_cells.h5ad` (the authors' annotated endothelial and mural objects, converted to h5ad) |
| Xing et al. | OMIX007088 | `xing/*.h5` (one 10x file per sample) and `xing/metadata_sc.txt` (sample table with `FileID`, `SampleID`, `Cancer subtype`) |
| Biermann et al. | GSE185386 | `biermann/*_filtered.h5` (10x files; CD45-positive samples are excluded during analysis) |

Paths are relative to `BM_DATA_DIR` (default `~/single-cell/brain-mets`).
Intermediate `.h5ad` files are written next to the input data; figures and tables
go to `BM_RESULTS_DIR` (default `results/`).

## Scripts

| script | output |
| --- | --- |
| `bejarano/01_endo_vs_mural_brm.py` | Fig. 6A: endothelial vs mural cells, brain metastases (BrM) only |
| `bejarano/02_marker_umaps.py` | UMAPs of BrM endothelial + mural cells: ABCB1/ABCG2, RAMP2/CLDN5, PECAM1 (CD31)/VWF/KDR, TAGLN/DCN, VWF+/KDR+ cells |
| `xing/01_merge.py` to `xing/05_assign_celltypes.py` | merge, normalisation, HVGs, PCA, Harmony, k-means (k = 7), cell types from marker means |
| `xing/06_endo_vs_mural.py` | Fig. 6B: endothelial vs mural/fibroblast cells |
| `xing/07_endo_per_sample_luad.py` | Fig. 6F: endothelial expression per NSCLC-LUAD sample, between-patient tests |
| `xing/08_marker_umaps.py` | Suppl. Fig. 3 UMAPs, plus PECAM1 (CD31)/VWF/KDR and VWF+/KDR+ cells |
| `biermann/01_pipeline.py` | merge, QC, normalisation, HVGs, PCA, Harmony, k-means (k = 20), endothelial clusters |
| `biermann/02_endo_vs_mural.py` | Fig. 6C: mural cluster, endothelial vs mural/fibroblast cells; Endothelial-vs-Mural UMAP |
| `biermann/03_mbm_vs_mpm.py` | Fig. 6D: brain (MBM) vs extracranial (MPM) metastases, pooled and per matched pair |
| `biermann/04_mbm_per_sample.py` | Fig. 6E: endothelial expression per MBM sample, between-patient tests |
| `biermann/05_marker_umaps.py` | Suppl. Fig. 3 UMAPs, plus PECAM1 (CD31)/VWF/KDR and VWF+/KDR+ cells |

Shared code is in `common/`. Pairwise comparisons use two-sided Mann-Whitney U
tests with Benjamini-Hochberg correction within each family of tests.
Per-sample figures are drawn for samples with at least 8 and at least 10
endothelial cells.

## Installation

Python 3.10:

```bash
python -m venv ~/envs/bm-env
source ~/envs/bm-env/bin/activate        # Windows: ~\envs\bm-env\Scripts\activate
pip install -r requirements.txt
```

## Running

Bejarano (small; runs on a workstation):

```bash
export BM_DATA_DIR=/path/to/brain-mets
python bejarano/01_endo_vs_mural_brm.py
python bejarano/02_marker_umaps.py
```

Xing and Biermann need 32-128 GB of memory and were run on a SLURM cluster. From
the repository root:

```bash
export BM_DATA_DIR=/path/to/brain-mets   # passed on to the jobs
bash slurm/submit.sh xing                # all steps, each after the previous one succeeded
bash slurm/submit.sh biermann
bash slurm/submit.sh xing 06             # from step 06 onwards
bash slurm/submit.sh biermann 02 03      # steps 02 to 03
```

Each step has its own job script in `slurm/<dataset>/` with its time, CPU and
memory request; set the partition there (`#SBATCH --partition`). `slurm/env.sh`
activates the environment in `BM_VENV` (default `~/envs/bm-env`). Logs go to
`logs/`. A single step can also be submitted directly, e.g.
`sbatch slurm/xing/06_endo_vs_mural.sbatch`, or run without SLURM with
`python xing/06_endo_vs_mural.py`.
