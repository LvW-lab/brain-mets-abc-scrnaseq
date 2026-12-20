#!/bin/bash
#SBATCH --job-name=biermann_01_pipeline
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --partition=local

source slurm/env.sh
python biermann/01_pipeline.py
