"""DR4 basic spectra and paper-2023 precision / DR4 basic 光谱和论文方法逆协方差。"""
import argparse
import json
import time
from pathlib import Path
import h5py
import numpy as np
from h5tables import read_table
from project import project, WAVELENGTH, versions
from paper_reference import split_flux

UPPER = np.triu_indices(len(WAVELENGTH))
FLOOR = 1e-9


def calculate(table):
    # 同一 DR4 可有不同 DR3 标签，投影后恢复原行序 / Restore repeated DR4 rows.
    ids = table['source_id'].to_numpy()
    _, first, inverse = np.unique(ids, return_index=True, return_inverse=True)
    unique = table.take(first)
    flux, raw, _ = project(unique)
    n, m = flux.shape
    precision = np.full_like(raw, np.nan)
    bp = np.full_like(flux, np.nan)
    rp = np.full_like(flux, np.nan)
    status = np.ones(n, dtype='u1')
    clipped = np.full(n, -1, dtype='i2')
    condition = np.full(n, np.nan)
    residual = np.full(n, np.nan)
    logdet = np.full(n, np.nan)
    good = np.flatnonzero(np.isfinite(flux).all(axis=1) & np.isfinite(raw).all(axis=(1, 2)))
    if len(good):
        # 从原始系数重新读取，避免重复校正 / Fresh raw data avoids double correction.
        bp[good], rp[good] = split_flux(unique.take(good).to_pandas(), WAVELENGTH)
        np.testing.assert_allclose(bp[good] + rp[good], flux[good], rtol=1e-10, atol=1e-8)
    for i in good:
        # 论文式(2)：逐点0.5%、整体0.5%、BP/RP各0.1% / Paper Eq. (2).
        c = raw[i].copy()
        c[np.diag_indices(m)] += (0.005 * flux[i])**2
        for fraction, vector in [(0.005, flux[i]), (0.001, bp[i]), (0.001, rp[i])]:
            c += np.outer(fraction * vector, fraction * vector)
        c = (c + c.T) / 2
        if not np.isfinite(c).all():
            status[i] = 2
            continue
        try:
            # 论文式(3-4)：特征值下限，然后取倒数 / Eigenvalue floor, then invert.
            values, vectors = np.linalg.eigh(c)
            clipped[i] = np.count_nonzero(values < FLOOR)
            values = np.maximum(values, FLOOR)
            p = (vectors / values) @ vectors.T
            p = (p + p.T) / 2
            precision[i] = p
            condition[i] = values[-1] / values[0]
            logdet[i] = np.log(values).sum()
            corrected = (vectors * values) @ vectors.T
            residual[i] = np.max(np.abs(corrected @ p - np.eye(m)))
            status[i] = 0 if np.isfinite(p).all() and residual[i] <= 1e-5 else 3
        except np.linalg.LinAlgError:
            status[i] = 4
    result = dict(flux=flux, flux_bp_weighted=bp, flux_rp_weighted=rp,
                  covariance_raw_upper=raw[:, UPPER[0], UPPER[1]],
                  precision_upper=precision[:, UPPER[0], UPPER[1]],
                  status=status, n_eigenvalues_floored=clipped,
                  condition_number=condition, inverse_residual_max=residual,
                  logdet_covariance=logdet)
    return {name: value[inverse] for name, value in result.items()}


def convert(source, destination, start=0, stop=None, batch=256):
    destination = Path(destination)
    partial = destination.with_suffix('.h5.partial')
    if destination.exists():
        raise FileExistsError(destination)
    with h5py.File(source, 'r') as src, h5py.File(partial, 'x') as out:
        assert src.attrs['complete']
        stop = len(src['source_id']) if stop is None else stop
        assert 0 <= start < stop <= len(src['source_id'])
        n = stop - start
        out.attrs.update(complete=False, input_file=str(source), input_start_row=start,
            input_stop_row=stop, release='dr4', basis_type='basic', input_correction=True,
            truncation=False, flux_unit='1e-18 W m^-2 nm^-1',
            covariance_unit='(1e-18 W m^-2 nm^-1)^2',
            precision_unit='(1e-18 W m^-2 nm^-1)^-2', eigenvalue_floor=FLOOR,
            diag_errfrac=0.005, zp_errfrac=0.005, bp_zp_errfrac=0.001, rp_zp_errfrac=0.001,
            paper='https://doi.org/10.1093/mnras/stad1941', versions=json.dumps(versions()),
            triangle='numpy.triu_indices(72), including diagonal',
            status_codes='0=usable;1=nonfinite raw flux/covariance;2=nonfinite inflated covariance;3=inaccurate inverse;4=eigendecomposition failed',
            inverse_residual_tolerance=1e-5, quality_cut_applied=False,
            rows_written=0, note='Raw covariance and regularized precision are different matrices; all input rows retained.')
        out['wavelength_nm'] = WAVELENGTH
        out['upper_i'], out['upper_j'] = UPPER
        out.attrs['input_bytes'] = Path(source).stat().st_size
        out.attrs['input_mtime_ns'] = Path(source).stat().st_mtime_ns
        # 整份产品附带原标签和标记，保持可独立使用 / Keep labels and flags in full products.
        if start == 0 and stop == len(src['source_id']):
            for name in ['labels', 'stellar_parameters', 'flags', 'xp_summary',
                         'photometry', 'astrometry', 'matches', 'origin', 'audit']:
                src.copy(name, out)
            out.attrs['input_attributes_json'] = json.dumps(
                {k: v.item() if isinstance(v, np.generic) else v for k, v in src.attrs.items()})
        else:
            out.attrs['subset_pilot'] = True
        # 保存生成代码，保留可复现性 / Bundle code for reproducibility.
        for filename in ['convert_spectra.py', 'project.py', 'h5tables.py', 'paper_reference.py']:
            out.create_dataset('code/' + filename, data=Path(__file__).with_name(filename).read_text())
        begin = time.monotonic()
        counts = np.zeros(5, dtype='i8')
        for lo in range(start, stop, batch):
            hi = min(lo + batch, stop)
            table = read_table(src['xp'], lo, hi)
            np.testing.assert_array_equal(table['source_id'].to_numpy(), src['dr4_source_id'][lo:hi])
            data = calculate(table)
            for name in ['dr3_source_id', 'dr4_source_id']:
                data[name] = src[name][lo:hi]
            data['input_row'] = np.arange(lo, hi, dtype='i8')
            for name, values in data.items():
                if name not in out:
                    chunks = (min(64, n),) + values.shape[1:]
                    out.create_dataset(name, shape=(n,) + values.shape[1:], dtype=values.dtype,
                                       chunks=chunks, compression='lzf', shuffle=True)
                out[name][lo-start:hi-start] = values
            counts += np.bincount(data['status'], minlength=5)
            out.attrs['rows_written'] = hi - start
            out.flush()
            elapsed = time.monotonic() - begin
            print(json.dumps(dict(rows=hi-start, total=n, seconds=elapsed,
                eta_seconds=elapsed*(stop-hi)/(hi-start), status_counts=counts.tolist())), flush=True)
        out.attrs.update(complete=True, elapsed_seconds=time.monotonic()-begin,
                         status_counts=json.dumps(counts.tolist()))
    partial.rename(destination)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('destination')
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--stop', type=int)
    args = parser.parse_args()
    convert(args.source, args.destination, args.start, args.stop)
