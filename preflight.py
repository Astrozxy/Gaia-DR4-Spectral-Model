"""Check production inputs and lossless flags / 检查生产输入及 flags 的无损保存。"""
import hashlib
import json
import h5py
import numpy as np
import pyarrow.parquet as pq
from export_simple import INPUT, OUT, ROOT, quality
from h5tables import append_table, read_table
from project import versions

OUT.mkdir(parents=True, exist_ok=True)
assert versions()['GaiaXPy'] == '3.0.0'
digest = hashlib.sha256()
with INPUT.open('rb') as source:
    for block in iter(lambda: source.read(16 * 1024**2), b''):
        digest.update(block)
assert digest.hexdigest() == '173ec22f13568fef2c79f6d1f73c9b5b8df18939fce1deb9231a6abf90b3b014'
with h5py.File(INPUT, 'r') as source:
    assert source['data'].shape == (10627092,)
    assert source['data'].dtype['gdr3_source_id'].kind in 'iu'
xp = ROOT / 'Spectroscopy/XpContinuousMeanSpectrum/data/region=5032/sector_002/XpContinuousMeanSpectrum_5032_002_010.parquet'
ids = np.sort(pq.ParquetFile(xp).read(columns=['source_id'])['source_id'].to_numpy())
with h5py.File(OUT / 'orion_flags_roundtrip.h5', 'x') as output:
    for name in ('xp_summary', 'flags', 'photometry', 'astrometry'):
        table = quality(name, '5032', ids)
        append_table(output.create_group(name), table)
        restored = read_table(output[name])
        assert restored.schema.equals(table.schema, check_metadata=True)
        for column in table.column_names:
            left = table[column].combine_chunks()
            right = restored[column].combine_chunks()
            assert left.is_null().equals(right.is_null())
            np.testing.assert_array_equal(left.to_numpy(zero_copy_only=False), right.to_numpy(zero_copy_only=False))
        print('FLAGS_ROUNDTRIP', name, len(table), 'rows', flush=True)
summary = {'parameter_sha256': digest.hexdigest(), 'parameter_rows': 10627092,
           'quality_tables_roundtrip': True, 'versions': versions(), 'complete': True}
(OUT / 'preflight.json').write_text(json.dumps(summary, indent=2))
print('PREFLIGHT_COMPLETE', json.dumps(summary), flush=True)
