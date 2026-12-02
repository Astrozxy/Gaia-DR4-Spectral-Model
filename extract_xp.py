"""DR4 XP coefficients → flux and covariance / DR4 XP 系数 → 流量与协方差。"""
import argparse
from importlib.metadata import version

import h5py
import numpy as np
import pyarrow.parquet as pq
from gaiaxpy import calibrate


def extract(input_file, output_file):
    # 每 10 nm 取一点，不是波段积分 / Sample every 10 nm; not bin-integrated flux.
    wavelength = np.arange(332.0, 1043.0, 10.0)
    scale = 1e-18  # 所有源共用一个单位 / One common flux unit: W m^-2 nm^-1.
    parquet = pq.ParquetFile(input_file)
    n, m = parquet.metadata.num_rows, len(wavelength)
    lower = np.tril_indices(m, k=-1)

    # 分批写入新文件，拒绝覆盖 / Write batches to a new file; refuse overwriting.
    with h5py.File(output_file, "x") as out:
        out["wavelength_nm"] = wavelength
        out.attrs.update(input_file=str(input_file), gaiaxpy_version=version("GaiaXPy"),
                         release="dr4", basis_type="basic", input_correction=True,
                         truncation=False, flux_scale=scale, complete=False,
                         flux_unit="1e-18 W m^-2 nm^-1",
                         covariance_unit="(1e-18 W m^-2 nm^-1)^2")
        ids = out.create_dataset("source_id", (n,), dtype="i8")
        flux = out.create_dataset("flux", (n, m), dtype="f8", compression="lzf")
        covariance = out.create_dataset("covariance", (n, m, m), dtype="f8",
                                        chunks=(1, m, m), compression="lzf")
        start = 0
        for batch in parquet.iter_batches(batch_size=256):
            frame = batch.to_pandas()
            # GaiaXPy 校正系数、合并 BP/RP 并传播误差 / Correct coefficients, merge BP/RP, propagate errors.
            spectra, grid = calibrate(
                frame, sampling=wavelength, release="dr4", basis_type="basic",
                input_correction=True, truncation=False,
                with_correlation=True, save_file=False,
            )
            np.testing.assert_array_equal(grid, wavelength)
            np.testing.assert_array_equal(spectra.source_id, frame.source_id)
            stop = start + len(spectra)
            ids[start:stop] = spectra.source_id.to_numpy()
            flux[start:stop] = np.stack(spectra.flux) / scale

            for i, row in enumerate(spectra.itertuples(index=False), start=start):
                # 相关系数为逐行排列的下三角，不含对角线 / Correlations: row-packed lower triangle, no diagonal.
                R = np.eye(m)
                R[lower] = row.correlation
                R[(lower[1], lower[0])] = R[lower]
                sigma = np.asarray(row.flux_error) / scale
                # C_ij = R_ij σ_i σ_j；保留 NaN，不加误差或 floor / Keep NaNs; no added errors or floor.
                covariance[i] = R * np.outer(sigma, sigma)
            start = stop
            out.attrs["rows_written"] = start
            print(f"{start}/{n}", flush=True)
        assert start == n
        out.attrs["complete"] = True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_file", help="XP coefficient Parquet / XP 系数 Parquet")
    parser.add_argument("output_file", help="New HDF5 output / 新建 HDF5 输出")
    args = parser.parse_args()
    extract(args.input_file, args.output_file)
