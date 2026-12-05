"""将 DR3 论文的误差模型应用于 DR4 / Apply the DR3 paper's error model to DR4.

Reference: https://doi.org/10.1093/mnras/stad1941, equations 2-4.
Parameters: gaia_XP_forward_model/compile_training_data.py, commit 3c322434.
Flux unit: 1e-18 W m^-2 nm^-1; covariance and eigenvalues use its square.
"""

import numpy as np
from gaiaxpy.calibrator.calibrator import _calibrate, __generate_xp_matrices_and_merge
from gaiaxpy.core.config_dispatcher import CalibratorDispatcher
from gaiaxpy.input_reader.input_reader import InputReader


def regularize(covariance, flux, flux_bp, flux_rp):
    # 论文的四个附加误差项 / Four additional covariance terms from the paper.
    inflated = covariance.copy()
    inflated[np.diag_indices_from(inflated)] += (0.005 * flux)**2
    for fraction, vector in ((0.005, flux), (0.001, flux_bp), (0.001, flux_rp)):
        inflated += np.outer(fraction * vector, fraction * vector)
    inflated = (inflated + inflated.T) / 2
    values, vectors = np.linalg.eigh(inflated)
    target = np.maximum(values, 1e-9)
    corrected = (vectors * target) @ vectors.T
    return inflated, values, target, (corrected + corrected.T) / 2


def split_flux(frame, wavelength):
    # 沿用 GaiaXPy 3.0 的 DR4 系数校正和逆基函数 / Use GaiaXPy 3.0's DR4 correction and inverse bases.
    parsed, _, release = InputReader(frame, _calibrate, truncation=False,
        input_correction=True, disable_info=True, release="dr4").read()
    np.testing.assert_array_equal(parsed.source_id, frame.source_id)
    config = CalibratorDispatcher().build(parsed_input_data=parsed, sampling=wavelength,
                                          release=release, basis_type="basic")
    bases, weights, grid = __generate_xp_matrices_and_merge(wavelength, config, release)
    np.testing.assert_array_equal(grid, wavelength)
    # 返回各波段对合并光谱的实际贡献 / Return each band's weighted contribution to the merged spectrum.
    return [(np.stack(parsed[f"{band}_coefficients"]) @ bases[band].get_design_matrix())
            * weights[band] / 1e-18 for band in ("bp", "rp")]

