#!/bin/bash
#SBATCH --job-name=xp_basic_precision
#SBATCH --partition=normal,kipac
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-10%10
set -euo pipefail
source "$HOME/envs/astro/activate-sherlock.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SCRATCH/harmonized_xp_dr4_20261203/spectra_precision_20261204/code"
python -u production.py
