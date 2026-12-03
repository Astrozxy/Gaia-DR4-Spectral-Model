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
# Submit from the repository root / 从仓库根目录提交。
cd "$SLURM_SUBMIT_DIR"
# Validate the changed workflow, then export both raw files.
# 先验证修改后的流程，再导出两份原始文件。
python -u h5tables.py
python -u -m validation.check_raw_first
python -u export_simple.py raw
