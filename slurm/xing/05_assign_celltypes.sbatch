#!/bin/bash
#SBATCH --job-name=xing_05_assign_celltypes
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --partition=local

source slurm/env.sh
python xing/05_assign_celltypes.py
