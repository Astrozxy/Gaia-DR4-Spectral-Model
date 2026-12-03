#!/bin/bash
#SBATCH --job-name=xp-basic-from-raw
#SBATCH --partition=kipac
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=basic-from-raw-%j.log
set -euo pipefail
source "$HOME/envs/astro/activate-sherlock.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Submit from the repository root / 从仓库根目录提交。
cd "$SLURM_SUBMIT_DIR"
# Read finished raw H5 files; do not re-read the all-sky input.
# 读取已完成的原始 H5，不再扫描全天输入文件。
python -u export_simple.py basic
