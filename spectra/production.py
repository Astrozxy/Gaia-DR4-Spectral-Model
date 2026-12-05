"""One Slurm task per input part / 每个作业转换一个输入分卷。"""
import json
import os
from pathlib import Path
import h5py
import numpy as np
from convert_spectra import convert

base = Path(os.environ['SCRATCH']) / 'harmonized_xp_dr4_20261203'
root = base / 'spectra_precision_20261204'
part = int(os.environ['SLURM_ARRAY_TASK_ID'])
source = base / f'row_aligned_20261204/files/trainingset_part{part:02d}.h5'
destination = root / f'files/trainingset_part{part:02d}_spectra.h5'
destination.parent.mkdir(parents=True, exist_ok=True)

# 只有全部小规模测试成功后才能全量运行 / Require all pilot checks to pass.
summary = json.loads((root / 'pilot/summary.json').read_text())
assert len(summary) == 30
assert all(s['status_counts'][0] > 0 for s in summary)
with h5py.File(source, 'r') as src:
    rows = len(src['source_id'])
rate = sum(s['rows'] for s in summary) / sum(s['seconds'] for s in summary)
predicted_seconds = rows / rate
print('ESTIMATE', json.dumps(dict(rows=rows, rows_per_second=rate,
    predicted_hours=predicted_seconds/3600)), flush=True)
assert predicted_seconds < 18*3600, 'Pilot predicts >18h; adjust resources before production'

convert(source, destination)

# 重新打开文件核对全部源 ID，保持标签行对齐 / Reopen and verify every row ID.
with h5py.File(source, 'r') as src, h5py.File(destination, 'r') as out:
    assert out.attrs['complete'] and len(out['flux']) == rows
    assert out['labels'].shape == src['labels'].shape
    assert out['labels'].dtype == src['labels'].dtype
    for start in range(0, rows, 8192):
        stop = min(start+8192, rows)
        for name in ['dr3_source_id', 'dr4_source_id']:
            np.testing.assert_array_equal(out[name][start:stop], src[name][start:stop])
        assert out['labels'][start:stop].tobytes() == src['labels'][start:stop].tobytes()
    report = dict(part=part, rows=rows, complete=True, ids_and_labels_verified=True,
        status_counts=json.loads(out.attrs['status_counts']), bytes=destination.stat().st_size,
        elapsed_seconds=float(out.attrs['elapsed_seconds']))
destination.with_suffix('.verified.json').write_text(json.dumps(report, indent=2))
print('VERIFIED', json.dumps(report), flush=True)
