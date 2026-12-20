#!/bin/bash
#SBATCH --job-name=xing_06_endo_vs_mural
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=local

source slurm/env.sh
python xing/06_endo_vs_mural.py
