#!/bin/bash
#SBATCH --job-name=xing_03_harmony
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --partition=local

source slurm/env.sh
python xing/03_harmony.py
