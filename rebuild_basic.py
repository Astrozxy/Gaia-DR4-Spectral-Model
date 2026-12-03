"""Reconstruct spectra using only the raw H5 and bundled code / 仅用原始 H5 与附带代码重建。"""
import argparse
import h5py
import numpy as np
from h5tables import read_table, extend
from project import project, WAVELENGTH


def rebuild(source, destination, start=0, stop=None):
    with h5py.File(source, 'r') as raw, h5py.File(destination, 'x') as out:
        assert raw.attrs['complete'], 'Raw export is incomplete'
        n = len(raw['source_id'])
        stop = n if stop is None else stop
        assert 0 <= start < stop <= n
        out.attrs.update(complete=False, basis_type='basic', release='dr4',
                         input_correction=True, truncation=False,
                         flux_unit='1e-18 W m^-2 nm^-1',
                         covariance_unit='(1e-18 W m^-2 nm^-1)^2',
                         original_start_row=start)
        out['wavelength_nm'] = WAVELENGTH
        for lo in range(start, stop, 256):
            hi = min(lo+256, stop)
            table = read_table(raw['xp'], lo, hi)
            np.testing.assert_array_equal(table['source_id'].to_numpy(), raw['source_id'][lo:hi])
            flux, covariance, _ = project(table)
            extend(out, 'source_id', raw['source_id'][lo:hi])
            extend(out, 'flux', flux)
            extend(out, 'covariance', covariance)
            out.attrs['rows_written'] = hi-start
        out.attrs['complete'] = True


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw_h5')
    parser.add_argument('output_h5')
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--stop', type=int)
    args = parser.parse_args()
    rebuild(args.raw_h5, args.output_h5, args.start, args.stop)
