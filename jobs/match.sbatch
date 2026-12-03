#!/bin/bash
#SBATCH --job-name=orion-gate-xp-match
#SBATCH --partition=kipac
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=validate-match-%j.log
set -euo pipefail
source "$HOME/envs/astro/activate-sherlock.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Submit from the repository root / 从仓库根目录提交。
cd "$SLURM_SUBMIT_DIR"
hostname
printf 'SLURM_JOB_ID=%s\n' "$SLURM_JOB_ID"
# Check inputs and Orion before all-sky matching.
# 全量匹配前先检查输入，并完成 Orion 验证。
python -u -m validation.preflight
python -u -m validation.verify_orion_matches \
  "$SCRATCH/orion_dr3_dr4_comparison_20261203/all_candidate_pairs.parquet" \
  "$SCRATCH/orion_dr3_dr4_comparison_20261203/adql_validation/check_full" \
  --limit 0 --batch-size 500 --require-identical \
  --xp-file "$OAK/data/gaia/dr4/Spectroscopy/XpContinuousMeanSpectrum/data/region=5032/sector_002/XpContinuousMeanSpectrum_5032_002_010.parquet"
python -u -m validation.validate_orion
printf 'ORION_GATES_PASSED_STARTING_FULL_MATCH\n'
python -u export_simple.py match
