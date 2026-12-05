"""Established DR4 basic projection and optional diagnostics / 已定 basic 投影及可选诊断。"""
import importlib.metadata
import numpy as np
import pyarrow as pa
from gaiaxpy import calibrate
from gaiaxpy.calibrator.calibrator import _calibrate, __generate_xp_matrices_and_merge
from gaiaxpy.core.config_dispatcher import CalibratorDispatcher
from gaiaxpy.input_reader.input_reader import InputReader
from gaiaxpy.spectrum.utils import get_covariance_matrix

WAVELENGTH = np.arange(332., 1043., 10.)
SCALE = 1e-18


def project(table):
    # 与昨日参数完全相同 / Same calibration options as the validated Orion output.
    spectra, grid = calibrate(table.to_pandas(), sampling=WAVELENGTH,
                             release='dr4', basis_type='basic', input_correction=True,
                             truncation=False, with_correlation=True,
                             save_file=False, disable_info=True)
    np.testing.assert_array_equal(grid, WAVELENGTH)
    np.testing.assert_array_equal(spectra.source_id, table['source_id'].to_numpy())
    flux = np.stack(spectra.flux) / SCALE
    sigma = np.stack(spectra.flux_error) / SCALE
    n, m = flux.shape
    lower = np.tril_indices(m, -1)
    correlation = np.broadcast_to(np.eye(m), (n, m, m)).copy()
    correlation[:, lower[0], lower[1]] = np.stack(spectra.correlation)
    correlation[:, lower[1], lower[0]] = correlation[:, lower[0], lower[1]]
    covariance = correlation * (sigma[:, :, None] * sigma[:, None, :])
    return flux, covariance, dict(spectra.attrs)


def diagnostics_638(table):
    # 原始表重新读取，防止重复校正 / Re-read raw arrays to prevent double correction.
    parsed, _, release = InputReader(table.to_pandas(), _calibrate, truncation=False,
                                    input_correction=True, disable_info=True, release='dr4').read()
    grid = np.arange(336., 1021.)
    config = CalibratorDispatcher().build(parsed_input_data=parsed, sampling=grid,
                                         release=release, basis_type='basic')
    bases, _, _ = __generate_xp_matrices_and_merge(grid, config, release)
    result = {}
    for band in ('bp', 'rp'):
        a = bases[band].get_design_matrix()[:, grid == 638].ravel() / SCALE
        usable = [np.shape(c) == a.shape for c in parsed[f'{band}_coefficients']]
        result[f'{band}_638'] = np.array([np.asarray(c) @ a if ok else np.nan
                                         for c, ok in zip(parsed[f'{band}_coefficients'], usable)])
        variance = np.array([a @ get_covariance_matrix(row, band) @ a *
                              getattr(row, f'{band}_standard_deviation')**2 if ok else np.nan
                              for row, ok in zip(parsed.itertuples(index=False), usable)])
        result[f'{band}_err_638'] = np.sqrt(np.where(variance >= 0, variance, np.nan))
    with np.errstate(divide='ignore', invalid='ignore'):
        result['min_snr_638'] = np.minimum(result['bp_638'] / result['bp_err_638'],
                                          result['rp_638'] / result['rp_err_638'])
    return pa.table(result)


def versions():
    return {name: importlib.metadata.version(name)
            for name in ['GaiaXPy', 'numpy', 'scipy', 'pandas', 'pyarrow', 'h5py', 'astropy']}
