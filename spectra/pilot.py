"""Check all ten parts before production / 全量运行前检查全部十个分卷。"""
import json
import os
import time
from pathlib import Path
import h5py
import numpy as np
from convert_spectra import convert, UPPER
from paper_reference import regularize

base = Path(os.environ['SCRATCH']) / 'harmonized_xp_dr4_20261203'
output = base / 'spectra_precision_20261204/pilot'
output.mkdir(parents=True, exist_ok=True)
summary = []
for source in sorted((base / 'row_aligned_20261204/files').glob('trainingset_part*.h5')):
    with h5py.File(source, 'r') as src:
        n = len(src['source_id'])
    for start in [0, n // 2, n - 128]:
        destination = output / (source.stem + f'_row{start}.h5')
        convert(source, destination, start, start + 128)
        with h5py.File(source, 'r') as src, h5py.File(destination, 'r') as f:
            for key in ['dr3_source_id', 'dr4_source_id']:
                np.testing.assert_array_equal(f[key][:], src[key][start:start+128])
            packed = f['precision_upper'][:]
            p = np.zeros((128, 72, 72))
            p[:, UPPER[0], UPPER[1]] = packed
            p[:, UPPER[1], UPPER[0]] = packed
            good = f['status'][:] == 0
            assert good.any(), 'No usable inverse in this sample; inspect before production'
            # 验证上三角直接计算χ²与完整矩阵一致 / Packed chi-square equals dense.
            r = np.random.default_rng(42).normal(size=(good.sum(), 72))
            weights = np.where(UPPER[0] == UPPER[1], 1, 2)
            q1 = np.sum(packed[good] * r[:, UPPER[0]] * r[:, UPPER[1]] * weights, axis=1)
            q2 = np.einsum('ni,nij,nj->n', r, p[good], r)
            np.testing.assert_allclose(q1, q2, rtol=1e-10, atol=1e-8)
            assert np.all(q2 >= 0)
            # 独立旧实现核对误差模型和白化χ² / Compare with the prior paper implementation.
            raw = np.zeros((128, 72, 72))
            raw[:, UPPER[0], UPPER[1]] = f['covariance_raw_upper'][:]
            raw[:, UPPER[1], UPPER[0]] = f['covariance_raw_upper'][:]
            for row in np.flatnonzero(good)[:8]:
                inflated, _, target, fixed = regularize(raw[row], f['flux'][row],
                    f['flux_bp_weighted'][row], f['flux_rp_weighted'][row])
                values, u = np.linalg.eigh(inflated)
                delta = np.linspace(-1, 1, 72)
                whitened = (u.T @ delta) / np.sqrt(target)
                np.testing.assert_allclose(delta @ p[row] @ delta,
                    whitened @ whitened, rtol=1e-8, atol=1e-8)
            summary.append(dict(file=source.name, start=start, rows=128,
                seconds=float(f.attrs['elapsed_seconds']), bytes=destination.stat().st_size,
                status_counts=json.loads(f.attrs['status_counts']),
                max_inverse_residual=float(np.nanmax(f['inverse_residual_max'][:])),
                floored=int(np.sum(f['n_eigenvalues_floored'][:] > 0))))
        (output/'summary.json').write_text(json.dumps(summary, indent=2))
print('PILOT_PASSED', json.dumps(summary), flush=True)
