#!/bin/bash
#SBATCH --job-name=xp-raw-first
#SBATCH --partition=kipac
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=raw-first-%j.log
set -euo pipefail
source "$HOME/envs/astro/activate-sherlock.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SCRATCH/harmonized_xp_dr4_20261203/raw_first_code"
# Validate the changed workflow, then export both raw files.
# 先验证修改后的流程，再导出两份原始文件。
python -u check_raw_first.py
python -u export_simple.py raw
