# Sourced by every .sbatch file. Jobs are submitted from the repository root,
# so SLURM_SUBMIT_DIR is the repository.
#
#   BM_VENV         Python virtual environment (default ~/envs/bm-env)
#   BM_DATA_DIR     data folder with xing/ and biermann/ (default ~/single-cell/brain-mets)
#   BM_RESULTS_DIR  figures and tables (default <repo>/results)

cd "${SLURM_SUBMIT_DIR:?submit the jobs from the repository root}"

# If Python comes from an environment module on your cluster, load it here, e.g.
# module load python/3.10

source "${BM_VENV:-$HOME/envs/bm-env}/bin/activate"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MPLBACKEND=Agg
