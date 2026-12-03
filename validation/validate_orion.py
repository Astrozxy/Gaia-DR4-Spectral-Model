"""Regression against yesterday's complete Orion result / 对照昨日完整 Orion 结果。"""
import json
import os
import time
from pathlib import Path
import h5py
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from h5tables import append_table, read_table, verify_roundtrip
from project import project, diagnostics_638, versions, WAVELENGTH
ROOT = Path(os.environ['OAK']) / 'data/gaia/dr4'
OUT = Path(os.environ['SCRATCH']) / 'harmonized_xp_dr4_20261203/compact_export'


def main():
    verify_roundtrip()
    original = ROOT / 'Spectroscopy/XpContinuousMeanSpectrum/data/region=5032/sector_002/XpContinuousMeanSpectrum_5032_002_010.parquet'
    expected = Path(os.environ['SCRATCH']) / 'orion_basis_comparison_20261202/basic.h5'
    table = pq.ParquetFile(original).read()
    # 验证完整 Orion 文件和所有波长 / Validate the complete Orion file at every wavelength.
    pick = np.arange(len(table))
    subset = table.take(pa.array(pick))
    path = OUT / 'pilot/orion_roundtrip.h5'
    path.parent.mkdir(parents=True, exist_ok=True)
    started = time.time()
    max_flux_error = max_cov_error = 0.
    with h5py.File(path, 'x') as h:
        append_table(h.create_group('xp'), subset)
        recovered = read_table(h['xp'])
        assert recovered.schema.equals(subset.schema, check_metadata=True)
        for name in subset.column_names:
            a, b = subset[name].combine_chunks(), recovered[name].combine_chunks()
            assert a.is_null().equals(b.is_null()), name
            if pa.types.is_floating(a.type):
                np.testing.assert_array_equal(a.to_numpy(zero_copy_only=False), b.to_numpy(zero_copy_only=False))
            elif pa.types.is_list(a.type):
                np.testing.assert_array_equal(a.offsets, b.offsets)
                np.testing.assert_array_equal(a.values, b.values)
            else:
                assert a.equals(b), name
        with h5py.File(expected, 'r') as ref:
            np.testing.assert_array_equal(ref['source_id'][pick], recovered['source_id'].to_numpy())
            np.testing.assert_array_equal(ref['wavelength_nm'][:], WAVELENGTH)
            for start in range(0, len(recovered), 256):
                stop = min(start+256, len(recovered))
                flux, covariance, metadata = project(recovered.slice(start, stop-start))
                f0, c0 = ref['flux'][pick[start:stop]], ref['covariance'][pick[start:stop]]
                np.testing.assert_allclose(flux, f0, rtol=1e-12, atol=0, equal_nan=True)
                np.testing.assert_allclose(covariance, c0, rtol=1e-12, atol=0, equal_nan=True)
                max_flux_error = max(max_flux_error, float(np.nanmax(np.abs(flux-f0))))
                max_cov_error = max(max_cov_error, float(np.nanmax(np.abs(covariance-c0))))
                print('ORION_PROJECTION', stop, '/', len(recovered), flush=True)
        diagnostics = diagnostics_638(recovered).to_pandas()
        previous = pq.read_table(Path(os.environ['SCRATCH']) / 'orion_quality_20261202/quality.parquet').to_pandas()
        previous = previous.loc[recovered['source_id'].to_numpy()]
        for name in ['bp_638','rp_638','bp_err_638','rp_err_638','min_snr_638']:
            old_name = 'min_snr' if name == 'min_snr_638' else name
            np.testing.assert_allclose(diagnostics[name], previous[old_name], rtol=1e-12, atol=0, equal_nan=True)
    summary = dict(rows=len(subset), raw_roundtrip=True, source_ids_exact=True,
                   original_orion_flux_covariance_match=True, diagnostics_638_match=True,
                   max_abs_flux_difference=max_flux_error, max_abs_covariance_difference=max_cov_error,
                   seconds=time.time()-started, versions=versions(), complete=True)
    (OUT / 'orion_validation.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
