#!/bin/bash
#SBATCH --job-name=xing_07_endo_per_sample_luad
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=local

source slurm/env.sh
python xing/07_endo_per_sample_luad.py
