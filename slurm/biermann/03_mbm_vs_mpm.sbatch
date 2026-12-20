#!/bin/bash
#SBATCH --job-name=biermann_03_mbm_vs_mpm
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=local

source slurm/env.sh
python biermann/03_mbm_vs_mpm.py
