"""Validate the raw-first workflow on Orion / 在 Orion 验证先原始、后投影的流程。"""
import json
import time
import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import export_simple as exporter
from h5tables import read_table

started = time.monotonic()
production = exporter.OUT
folder = production / 'raw_first_pilot'
folder.mkdir(exist_ok=False)
(folder / 'neighbours.parquet').symlink_to(production / 'neighbours.parquet')
original = exporter.ROOT / 'Spectroscopy/XpContinuousMeanSpectrum/data/region=5032/sector_002/XpContinuousMeanSpectrum_5032_002_010.parquet'
xp = pq.ParquetFile(original).read()
all_matches = pd.read_parquet(production / 'matches.parquet')
matches = all_matches[all_matches['source_id'].isin(xp['source_id'].to_numpy())].copy()
del all_matches
exporter.OUT = folder
results = {}
for label, unique in [('one_to_one', True), ('ambiguous', False)]:
    selected = matches[matches['one_to_one'] == unique]
    if selected.empty:
        continue
    exporter.export_raw(selected, label)
    with h5py.File(folder / f'xp_{label}_raw.h5', 'r') as raw:
        assert raw.attrs['complete'] and not raw.attrs['projection_checks_available']
        assert 'flux' not in raw and 'covariance' not in raw
        recovered = read_table(raw['xp'])
        ids = raw['source_id'][:]
        positions = pc.index_in(pa.array(ids), value_set=xp['source_id'])
        assert positions.null_count == 0
        expected = xp.take(positions)
        assert recovered.schema.equals(expected.schema, check_metadata=True)
        # Compare every original column and null mask / 比较所有原始列及空值掩码。
        for name in xp.column_names:
            a = recovered[name].combine_chunks()
            b = expected[name].combine_chunks()
            assert a.is_null().equals(b.is_null()), name
            if pa.types.is_floating(a.type):
                np.testing.assert_array_equal(a.to_numpy(zero_copy_only=False), b.to_numpy(zero_copy_only=False))
            elif pa.types.is_list(a.type):
                np.testing.assert_array_equal(a.offsets, b.offsets)
                np.testing.assert_array_equal(a.values, b.values)
                assert a.values.is_null().equals(b.values.is_null())
            else:
                assert a.equals(b), name
        pairs = read_table(raw['matches']).to_pandas()
        np.testing.assert_array_equal(ids[pairs.xp_row], pairs.source_id)
        parameters = raw['stellar_parameters/data'].fields('gdr3_source_id')[:]
        np.testing.assert_array_equal(parameters[pairs.parameter_row], pairs.dr3_source_id)
        assert (pairs.one_to_one == unique).all()
        if unique:
            assert pairs.source_id.is_unique and pairs.dr3_source_id.is_unique
        for name in ('xp_summary', 'flags', 'photometry', 'astrometry', 'diagnostics'):
            assert raw[name].attrs['rows'] == len(ids)
        assert len(raw['provenance/reconstruction_tar_gz']) > 0
    exporter.export_basic(label)
    # Check against yesterday's independent saved result / 对照昨日独立保存的结果。
    reference = exporter.BASE.parent / 'orion_basis_comparison_20261202/basic.h5'
    with h5py.File(reference, 'r') as ref, h5py.File(folder / f'xp_{label}_basic.h5', 'r') as basic:
        assert basic.attrs['complete'] and basic.attrs['projection_checks_available']
        np.testing.assert_array_equal(ids, basic['source_id'][:])
        lookup = pd.Index(ref['source_id'][:]).get_indexer(ids)
        assert (lookup >= 0).all() and (np.diff(lookup) > 0).all()
        np.testing.assert_allclose(basic['flux'][:], ref['flux'][lookup], rtol=1e-12, atol=0, equal_nan=True)
        np.testing.assert_allclose(basic['covariance'][:], ref['covariance'][lookup], rtol=1e-12, atol=0, equal_nan=True)
        pairs_basic = read_table(basic['matches']).to_pandas()
        pd.testing.assert_frame_equal(pairs, pairs_basic.drop(columns='recommended_training'))
        for flag in ('flux_finite', 'covariance_finite'):
            values = basic['flux'][:] if flag == 'flux_finite' else basic['covariance'][:]
            expected_flag = np.isfinite(values).reshape(len(ids), -1).all(axis=1)
            np.testing.assert_array_equal(expected_flag, basic[f'diagnostics/{flag}/values'][:])
    results[label] = {'xp_rows': len(ids), 'pairs': len(pairs), 'raw_lossless': True,
                      'matches_yesterday_basic': True}
assert results
report = {'complete': True, 'groups': results, 'seconds': time.monotonic() - started}
(production / 'raw_first_validation.json').write_text(json.dumps(report, indent=2))
print('RAW_FIRST_VALIDATED', json.dumps(report), flush=True)
