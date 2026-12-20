#!/bin/bash
#SBATCH --job-name=biermann_05_marker_umaps
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --partition=local

source slurm/env.sh
python biermann/05_marker_umaps.py
