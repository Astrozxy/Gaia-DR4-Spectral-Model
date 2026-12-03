"""Export raw XP first, then project from it / 先导出原始 XP，再从它生成投影。"""
import argparse
import io
import json
import os
import tarfile
import time
from pathlib import Path

import gaiaxpy
import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from h5tables import append_table, extend, read_table
from project import project, diagnostics_638, versions, WAVELENGTH

pa.set_cpu_count(int(os.environ.get('SLURM_CPUS_PER_TASK', '1')))

ROOT = Path(os.environ['OAK']) / 'data/gaia/dr4'
BASE = Path(os.environ['SCRATCH']) / 'harmonized_xp_dr4_20261203'
INPUT = BASE / 'inputs/merged_catalog.h5'
OUT = BASE / 'compact_export'
TABLES = {
    'xp': 'Spectroscopy/XpContinuousMeanSpectrum',
    'xp_summary': 'Spectroscopy/XpSummary',
    'flags': 'All-source/AllSourceFlags',
    'photometry': 'All-source/AllSourcePhotometry',
    'astrometry': 'All-source/AllSourceAstrometry',
    'match': 'Cross_match/Dr3Neighbourhood',
}
COLUMNS = {
    'astrometry': 'source_id solution_id ra dec ref_epoch parallax pmra pmdec ruwe unreliable_astrometry quality_flag spurious_class duplicated_source astrometric_duplicate_source_id blended ipd_frac_multi_peak ipd_frac_odd_win ipd_frac_high_gof sea_env_flag'.split(),
    'photometry': 'source_id solution_id in_gaia_source phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag unreliable_g unreliable_bp unreliable_rp phot_proc_flag phot_g_proc_flags phot_bp_proc_flags phot_rp_proc_flags phot_g_mean_flux_over_error phot_bp_mean_flux_over_error phot_rp_mean_flux_over_error phot_bp_n_contaminated_transits phot_rp_n_contaminated_transits phot_bp_n_blended_transits phot_rp_n_blended_transits'.split()}


def files(name, region=None):
    # Read the existing manifest / 根据已有清单找文件，不遍历整个数据目录。
    for line in (ROOT / TABLES[name] / '_MD5SUM.txt').read_text().splitlines():
        md5, relative = line.split()
        path = ROOT / TABLES[name] / relative.lstrip('*')
        file_region = None
        for folder in path.parts:
            if folder.startswith('region='):
                file_region = folder.split('=')[1]
                break
        assert file_region is not None
        if region is None or file_region == region:
            yield path, file_region, md5


def read_rows(path, ids, key='source_id', columns=None):
    """Read selected rows in blocks; ids must be sorted / 分块读取目标星，保留原始行号；ids 须排序。"""
    parquet = pq.ParquetFile(path)
    offset = 0
    for block in range(parquet.num_row_groups):
        row_group = parquet.metadata.row_group(block)
        column_number = parquet.schema_arrow.get_field_index(key)
        stats = row_group.column(column_number).statistics
        # Skip blocks outside the target ID range / 这块的 ID 范围不含目标星时直接跳过。
        if stats and stats.has_min_max:
            first = np.searchsorted(ids, stats.min)
            last = np.searchsorted(ids, stats.max, side='right')
            if first == last:
                offset += row_group.num_rows
                continue
        values = parquet.read_row_group(block, columns=[key])[key].to_numpy()
        # Search sorted integer IDs / 用已排序的整数 ID 查找，避免反复排序。
        positions = np.searchsorted(ids, values)
        keep = positions < len(ids)
        keep[keep] = ids[positions[keep]] == values[keep]
        if keep.any():
            table = parquet.read_row_group(block, columns=columns)
            original_rows = offset + np.flatnonzero(keep)
            yield table.filter(keep), original_rows
        offset += row_group.num_rows


def match():
    with h5py.File(INPUT, 'r') as f:
        parameter_dr3_ids = f['data'].fields('gdr3_source_id')[:]
    assert pd.Index(parameter_dr3_ids).is_unique
    assert parameter_dr3_ids.dtype.kind in 'iu'
    assert not (OUT / 'matches.parquet').exists(), 'Match output already exists'

    # First pass: all DR4 candidates for input DR3 IDs / 第一遍：找出输入 DR3 的全部 DR4 候选。
    dr3_ids = np.sort(parameter_dr3_ids)
    parts = []
    for file_number, (path, region, _) in enumerate(files('match'), start=1):
        for table, _ in read_rows(path, dr3_ids, key='dr3_source_id'):
            rows = table.to_pandas()
            rows['region'] = region
            parts.append(rows)
        if file_number % 100 == 0:
            print('FORWARD_MATCH_FILES', file_number, flush=True)
    assert parts, 'No official matches'
    matches = pd.concat(parts, ignore_index=True)
    del parts

    # Second pass: all DR3 neighbours for those DR4 IDs / 第二遍：找出这些 DR4 的全部 DR3 邻居。
    # Include competitors outside the parameter catalog / 不限于参数表，以免漏掉外部竞争源。
    dr4_ids = np.sort(matches['source_id'].unique())
    parts = []
    for file_number, (path, _, _) in enumerate(files('match'), start=1):
        for table, _ in read_rows(path, dr4_ids, key='source_id'):
            parts.append(table)
        if file_number % 100 == 0:
            print('LOCAL_REVERSE_FILES', file_number, flush=True)
    full = pa.concat_tables(parts)
    del parts
    neighbours = full.to_pandas()
    assert not neighbours.duplicated(['source_id', 'dr3_source_id']).any()
    assert not matches.duplicated(['source_id', 'dr3_source_id']).any()

    # Count both directions before probable_match cuts / 两方向都等于 1 才是一对一，不先筛 probable_match。
    dr4_count = matches.groupby('dr3_source_id')['source_id'].nunique()
    dr3_count = neighbours.groupby('source_id')['dr3_source_id'].nunique()
    matches['n_dr4_for_dr3'] = matches['dr3_source_id'].map(dr4_count)
    matches['n_dr3_for_dr4'] = matches['source_id'].map(dr3_count)
    matches['one_to_one'] = (
        (matches['n_dr4_for_dr3'] == 1)
        & (matches['n_dr3_for_dr4'] == 1)
    )
    parameter_index = pd.Index(parameter_dr3_ids)
    matches['original_parameter_row'] = parameter_index.get_indexer(matches['dr3_source_id'])
    matches.to_parquet(OUT / 'matches.parquet', index=False)
    pq.write_table(full, OUT / 'neighbours.parquet')

    has_match = np.isin(parameter_dr3_ids, matches['dr3_source_id'])
    unmatched = pd.DataFrame({'dr3_source_id': parameter_dr3_ids[~has_match]})
    unmatched.to_parquet(OUT / 'unmatched_dr3.parquet', index=False)
    print('MATCH_COMPLETE', len(parameter_dr3_ids), 'parameters,', len(matches), 'pairs,',
          int(matches['one_to_one'].sum()), 'one-to-one pairs', flush=True)


def quality(name, region, ids):
    paths = []
    for path, _, _ in files(name, region):
        paths.append(path)
    assert paths, (name, region)
    columns = COLUMNS.get(name)
    schema = pq.ParquetFile(paths[0]).schema_arrow
    if columns:
        fields = []
        for column in columns:
            fields.append(schema.field(column))
        schema = pa.schema(fields, metadata=schema.metadata)
    parts = []
    for path in paths:
        for table, _ in read_rows(path, ids, columns=columns):
            parts.append(table)
    if parts:
        table = pa.concat_tables(parts)
    else:
        table = pa.Table.from_batches([], schema=schema)
    assert len(pc.unique(table['source_id'])) == len(table)
    return table


def save_context(f, rows):
    """Bundle parameters, metadata, code and calibration / 保存参数、元数据、重建代码和校准文件。"""
    with h5py.File(INPUT, 'r') as source:
        group = f.create_group('stellar_parameters')
        group.attrs.update(source.attrs)
        for key in source:
            if key != 'data':
                source.copy(key, group)
        for start in range(0, len(source['data']), 100_000):
            selected = rows[(rows >= start) & (rows < start + 100_000)]
            if len(selected):
                extend(group, 'data', source['data'][start:start + 100_000][selected - start])
        group['data'].attrs.update(source['data'].attrs)
        group['original_parameter_row'] = rows
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode='w:gz') as tar:
        tar.add(Path(gaiaxpy.__file__).parent, arcname='gaiaxpy')
        for name in ('export_simple.py', 'project.py', 'h5tables.py', 'rebuild_basic.py', 'validate_orion.py'):
            tar.add(Path(__file__).with_name(name), arcname='code/' + name)
    f['provenance/reconstruction_tar_gz'] = np.frombuffer(stream.getvalue(), dtype='u1')
    for name in ('metadata', 'download_validation'):
        f[f'provenance/{name}_json'] = (BASE / f'inputs/{name}.json').read_text()


def export_raw(matches, label):
    if len(matches) == 0:
        return
    source_regions = matches[['source_id', 'region']].drop_duplicates()
    assert source_regions['source_id'].is_unique
    raw_path = OUT / f'xp_{label}_raw.h5'
    for path in (raw_path,):
        assert not path.exists(), 'Output already exists'
        assert not Path(str(path) + '.partial').exists(), 'Partial output already exists'
    origins = []
    seen = set()
    started = time.monotonic()

    # 1. Read by region and batch / 按区域、按批次读取，控制内存。
    with h5py.File(str(raw_path) + '.partial', 'x') as raw:
        raw.attrs.update(complete=False, match_partition=label, quality_cut_applied=False,
                         release='dr4', versions=json.dumps(versions()))
        raw.attrs['selection'] = 'one_to_one: both official counts = 1; ambiguous: otherwise. Counts precede quality/XP cuts and include competitors outside parameter catalog'
        raw.attrs['quality_rule'] = 'BP and RP SNR at 638 nm > 1; both XP contaminated-transit counts = 0'
        raw.attrs['projection_checks_available'] = False
        raw.attrs['training_flag_note'] = 'recommended_training_pre_projection checks matching, probable_match and Orion quality only; full flux/covariance finiteness is checked in the basic file'
        for region, group in matches.groupby('region'):
            ids = np.sort(group['source_id'].unique())
            quality_tables = {}
            for name in ('xp_summary', 'flags', 'photometry', 'astrometry'):
                quality_tables[name] = quality(name, region, ids)
            for path, _, md5 in files('xp', region):
                for table, rows in read_rows(path, ids):
                    for start in range(0, len(table), 2048):
                        xp = table.slice(start, 2048)
                        source_ids = xp['source_id'].to_numpy()
                        assert not seen.intersection(source_ids)
                        seen.update(source_ids)
                        # Preserve every original XP column / 原始 XP 完整保存，不改系数、误差或相关系数。
                        append_table(raw.require_group('xp'), xp)
                        extend(raw, 'source_id', source_ids)
                        extend(raw.require_group('origin'), 'file_index', np.full(len(xp), len(origins), dtype='int64'))
                        extend(raw['origin'], 'row_in_file', rows[start:start + len(xp)])
                        for name, quality_table in quality_tables.items():
                            quality_positions = pc.index_in(xp['source_id'], value_set=quality_table['source_id'])
                            aligned = quality_table.take(quality_positions).append_column('record_present', quality_positions.is_valid())
                            append_table(raw.require_group(name), aligned)
                            if name == 'xp_summary':
                                summary = aligned.to_pandas()
                        # Keep the agreed SNR diagnostics, without the 72-bin projection.
                        # 保留已定 SNR 诊断；此处不计算 72 个波长的光谱及协方差。
                        diagnostics = diagnostics_638(xp).to_pandas()
                        enough_snr = diagnostics['min_snr_638'] > 1
                        clean_bp = summary['bp_n_contaminated_transits'] == 0
                        clean_rp = summary['rp_n_contaminated_transits'] == 0
                        passes_quality = enough_snr & clean_bp & clean_rp
                        diagnostics['passes_orion_quality_selection'] = passes_quality.fillna(False)
                        append_table(raw.require_group('diagnostics'), pa.Table.from_pandas(diagnostics, preserve_index=False))
                    origins.append({
                        'path': str(path.relative_to(ROOT)),
                        'manifest_md5_not_recomputed': md5,
                    })
                print('RAW_PROGRESS', label, region, len(seen),
                      'seconds', round(time.monotonic() - started, 1), flush=True)
        assert seen, 'No XP records in this group'

        # 2. Map XP rows; audit matches without XP / 对应表注明光谱行号；缺少 XP 的匹配放入审计记录。
        matches = matches.copy()
        spectrum_index = pd.Index(raw['source_id'][:])
        matches['xp_row'] = spectrum_index.get_indexer(matches['source_id'])
        missing_xp = matches[matches['xp_row'] < 0]
        missing_table = pa.Table.from_pandas(missing_xp, preserve_index=False)
        append_table(raw.require_group('audit/matches_without_xp'), missing_table)
        matches = matches[matches['xp_row'] >= 0].copy()
        np.testing.assert_array_equal(spectrum_index.to_numpy()[matches['xp_row']], matches['source_id'])
        assert spectrum_index.is_unique
        if matches['one_to_one'].all():
            assert matches['source_id'].is_unique and matches['dr3_source_id'].is_unique
        else:
            assert not matches['one_to_one'].any()
        rows = np.sort(matches['original_parameter_row'].unique())
        matches['parameter_row'] = np.searchsorted(rows, matches['original_parameter_row'])

        # Attach selection flags without dropping sources / 只附推荐标记，不按 probable_match 或质量删源。
        probable_match = matches['probable_match'].fillna(False)
        matches['recommended_training_pre_projection'] = matches['one_to_one'] & probable_match
        spectrum_rows = matches['xp_row'].to_numpy()
        flag_values = raw['diagnostics/passes_orion_quality_selection/values'][:]
        matches['recommended_training_pre_projection'] &= flag_values[spectrum_rows]
        append_table(raw.create_group('matches'), pa.Table.from_pandas(matches, preserve_index=False))
        full = pq.read_table(OUT / 'neighbours.parquet')
        exported_ids = pa.array(raw['source_id'][:])
        keep = pc.is_in(full['source_id'], value_set=exported_ids)
        full = full.filter(keep)
        append_table(raw.require_group('audit/full_dr4_neighbourhood'), full)
        save_context(raw, rows)
        raw['provenance/xp_input_files_json'] = json.dumps(origins)
        for name in ('xp', 'xp_summary', 'flags', 'photometry', 'astrometry', 'diagnostics'):
            assert raw[name].attrs['rows'] == len(spectrum_index), name
        raw.attrs['complete'] = True
    Path(str(raw_path) + '.partial').rename(raw_path)
    print('RAW_COMPLETE', label, len(seen), 'seconds', round(time.monotonic() - started, 1), flush=True)


def export_basic(label):
    """Project only from the finished raw H5 / 仅从已完成的原始 H5 投影。"""
    raw_path = OUT / f'xp_{label}_raw.h5'
    basic_path = OUT / f'xp_{label}_basic.h5'
    partial = Path(str(basic_path) + '.partial')
    assert not basic_path.exists() and not partial.exists()
    started = time.monotonic()
    with h5py.File(raw_path, 'r') as raw, h5py.File(partial, 'x') as basic:
        assert raw.attrs['complete']
        # Copy shared data without changing the delivered raw file.
        # 复制公共信息；不再修改已经交付的原始文件。
        for key in raw:
            if key not in ('xp', 'matches', 'diagnostics'):
                raw.copy(key, basic)
        basic.attrs.update(raw.attrs)
        basic.attrs['complete'] = False
        n = len(raw['source_id'])
        for start in range(0, n, 256):
            stop = min(start + 256, n)
            xp = read_table(raw['xp'], start, stop)
            np.testing.assert_array_equal(xp['source_id'].to_numpy(), raw['source_id'][start:stop])
            flux, covariance, calibration_metadata = project(xp)
            extend(basic, 'flux', flux)
            extend(basic, 'covariance', covariance)
            diagnostics = read_table(raw['diagnostics'], start, stop)
            diagnostics = diagnostics.append_column('flux_finite', pa.array(np.isfinite(flux).all(axis=1)))
            diagnostics = diagnostics.append_column('covariance_finite', pa.array(np.isfinite(covariance).all(axis=(1, 2))))
            append_table(basic.require_group('diagnostics'), diagnostics)
            if stop % 25600 == 0 or stop == n:
                basic.attrs['rows_written'] = stop
                print('BASIC_PROGRESS', label, stop, '/', n,
                      'seconds', round(time.monotonic() - started, 1), flush=True)
        matches = read_table(raw['matches']).to_pandas()
        recommended = matches['recommended_training_pre_projection'].copy()
        for flag in ('flux_finite', 'covariance_finite'):
            values = basic[f'diagnostics/{flag}/values'][:]
            recommended &= values[matches['xp_row'].to_numpy()]
        matches['recommended_training'] = recommended
        append_table(basic.create_group('matches'), pa.Table.from_pandas(matches, preserve_index=False))
        basic['wavelength_nm'] = WAVELENGTH
        basic.attrs.update(basis_type='basic', input_correction=True, truncation=False,
                           flux_unit='1e-18 W m^-2 nm^-1', covariance_unit='(1e-18 W m^-2 nm^-1)^2',
                           calibration_metadata=json.dumps(calibration_metadata, default=str))
        assert len(raw['source_id']) == len(basic['flux']) == len(basic['covariance'])
        basic.attrs['projection_checks_available'] = True
        basic.attrs['training_flag_note'] = 'recommended_training includes matching, probable_match, Orion quality, finite flux and finite full covariance; no rows removed'
        basic.attrs['complete'] = True
    partial.rename(basic_path)
    print('BASIC_COMPLETE', label, n, 'seconds', round(time.monotonic() - started, 1), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['match', 'raw', 'basic'])
    parser.add_argument('--region', help='Optional pilot region; multiplicities remain global')
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    if args.stage == 'match':
        match()
    elif args.stage == 'basic':
        for label in ('one_to_one', 'ambiguous'):
            if (OUT / f'xp_{label}_raw.h5').exists():
                export_basic(label)
    else:
        assert versions()['GaiaXPy'] == '3.0.0'
        assert json.loads((OUT / 'orion_validation.json').read_text())['complete']
        matches = pd.read_parquet(OUT / 'matches.parquet')
        if args.region:
            matches = matches[matches['region'] == args.region]

        # Main: unique both ways; extra: ambiguous / 主样本双向一对一，备用样本任一方向有多个候选。
        one_to_one = matches[matches['one_to_one'] == True]
        ambiguous = matches[matches['one_to_one'] == False]
        suffix = ''
        if args.region:
            suffix = '_pilot'
        export_raw(one_to_one, 'one_to_one' + suffix)
        export_raw(ambiguous, 'ambiguous' + suffix)
