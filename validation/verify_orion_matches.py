#!/usr/bin/env python3
"""External ADQL check of local Sherlock matches / 对 Sherlock 本地匹配做外部验证。

Run on Sherlock in the existing astronomy environment / 在 Sherlock 已有天文环境运行:
    python -m validation.verify_orion_matches all_candidate_pairs.parquet check_out
    python -m validation.verify_orion_matches all_candidate_pairs.parquet check_all --limit 0

Input / 输入: local candidate-pair Parquet, with integer source_id (DR4) and
             dr3_source_id. Other columns, including local flags, are preserved.
             本地候选对应表，其他列（包括本地 flags）原样保留。
Dependencies / 依赖: numpy, pandas, pyarrow, requests, astropy.
Default / 默认: check first 20 distinct DR4 IDs; --limit 0 checks all / 0 验证全部。

Forward matching stays local; ONLY DR4 -> DR3 uses official ESA ADQL.
正向匹配仍在本地完成；只有最后 DR4 -> DR3 的反查使用官方 ESA ADQL。
This checks pair recovery and DR4-side multiplicity, NOT global DR3-side uniqueness.
本脚本验证对应关系和 DR4 侧邻居数量，不据此声称 DR3 侧全局唯一。
Follow cluster policy for execution / 运行时遵守集群的计算节点使用规定。
https://www.cosmos.esa.int/web/gaia-users/archive/programmatic-access
"""
import argparse
import io
import json
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

TAP_URL = 'https://gea.esac.esa.int/tap-server/tap/sync'
PAIR = ['source_id', 'dr3_source_id']


def query_dr3_neighbours(dr4_ids, output, batch_size):
    """Use DR4 IDs to query all DR3 neighbours / 用 DR4 ID 查询全部 DR3 邻居。"""
    parts = []
    for start in range(0, len(dr4_ids), batch_size):
        batch = dr4_ids[start:start + batch_size]
        id_strings = []
        for source_id in batch:
            id_strings.append(str(int(source_id)))
        query = (
            'SELECT source_id, dr3_source_id, angular_distance,\n'
            '       magnitude_difference, proper_motion_propagation, probable_match\n'
            'FROM gaiadr4.dr3_neighbourhood\n'
            'WHERE source_id IN (' + ', '.join(id_strings) + ')'
        )
        prefix = output / f'reverse_{start:06d}'
        prefix.with_suffix('.adql').write_text(query + '\n', encoding='utf-8')
        print(f'ADQL DR4 -> DR3: {start + len(batch)}/{len(dr4_ids)} IDs', flush=True)
        response = requests.post(TAP_URL, data={
            'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'votable',
            'QUERY': query, 'MAXREC': '1000000',
        }, timeout=(15, 120))
        response.raise_for_status()
        prefix.with_suffix('.xml').write_bytes(response.content)

        # Reject truncated/error results / 拒绝截断或报错结果，避免误判邻居数量。
        statuses = []
        for node in ET.fromstring(response.content).iter():
            if node.attrib.get('name') == 'QUERY_STATUS':
                statuses.append(node.attrib.get('value'))
                if node.attrib.get('value') != 'OK':
                    raise RuntimeError(f'{prefix}: {node.attrib.get("value")} {node.text}')
        if not statuses:
            raise RuntimeError(f'Missing QUERY_STATUS / 缺少查询状态: {prefix}')
        # Use column names, not XML IDs / 使用列名，不使用 XML 内部标识。
        table = Table.read(io.BytesIO(response.content), format='votable', use_names_over_ids=True)
        frame = table.to_pandas()
        for key in PAIR:
            assert not frame[key].isna().any(), 'Null source ID / 源 ID 为空'
            assert pd.api.types.is_integer_dtype(frame[key]), 'Source IDs must be integers / ID 必须为整数'
        assert frame['source_id'].isin(batch).all(), 'Unexpected DR4 ID / 返回了非目标 DR4'
        parts.append(frame)
    neighbours = pd.concat(parts, ignore_index=True)
    assert not neighbours.duplicated(PAIR).any(), 'Duplicate pairs / 重复对应关系'
    neighbours.to_parquet(output / 'official_neighbours.parquet', index=False)
    return neighbours


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('pairs', type=Path, help='Local Orion candidate-pair Parquet / 本地 Orion 候选对应表')
    parser.add_argument('output', type=Path, help='New output directory / 新输出目录')
    parser.add_argument('--limit', type=int, default=20, help='DR4 IDs to check; 0 = all / DR4 数量，0 为全部')
    parser.add_argument('--batch-size', type=int, default=200, help='IDs per ADQL query / 每次查询的 ID 数量')
    parser.add_argument('--xp-file', type=Path, help='Check every DR4 in this XP Parquet, including unmatched sources / 包括无匹配源的完整 XP 文件')
    parser.add_argument('--require-identical', action='store_true', help='Fail on additional official pairs too / 官方多出候选时也停止')
    args = parser.parse_args()
    if args.limit < 0 or not 1 <= args.batch_size <= 1000:
        parser.error('Require limit >= 0 and 1 <= batch-size <= 1000')

    # 1. Read the local matching result; do not redo forward matching online.
    # 1. 读取本地匹配结果，不在线重跑正向匹配。
    pairs = pd.read_parquet(args.pairs)
    for key in PAIR:
        assert not pairs[key].isna().any(), 'Null input ID / 输入 ID 为空'
        assert pd.api.types.is_integer_dtype(pairs[key]), 'Input IDs must be integers / 输入 ID 必须为整数'
    assert len(pairs) > 0 and not pairs.duplicated(PAIR).any()
    dr4_ids = np.sort(pairs['source_id'].unique())
    if args.xp_file:
        xp_ids = pd.read_parquet(args.xp_file, columns=['source_id'])['source_id']
        assert pd.api.types.is_integer_dtype(xp_ids) and not xp_ids.isna().any()
        assert xp_ids.is_unique and pairs['source_id'].isin(xp_ids).all()
        dr4_ids = np.sort(xp_ids.to_numpy())
    if args.limit > 0:
        dr4_ids = dr4_ids[:args.limit]
    pairs = pairs[pairs['source_id'].isin(dr4_ids)].copy()
    args.output.mkdir(parents=True, exist_ok=False)

    # 2. Query official DR3 neighbours without probable_match or input-DR3 cuts.
    # 2. 官方反查不筛 probable_match，也不限制为输入参数表中的 DR3。
    neighbours = query_dr3_neighbours(dr4_ids, args.output, args.batch_size)

    # 3. Compare pair sets; additional neighbours are retained, never discarded.
    # 3. 比较对应关系；官方返回的额外邻居全部保留。
    comparison = pairs[PAIR].merge(neighbours[PAIR], on=PAIR, how='outer', indicator=True, validate='one_to_one')
    comparison.to_parquet(args.output / 'pair_comparison.parquet', index=False)
    missing = comparison[comparison['_merge'] == 'left_only']
    additional = comparison[comparison['_merge'] == 'right_only']
    missing.to_parquet(args.output / 'missing_pairs.parquet', index=False)
    additional.to_parquet(args.output / 'additional_neighbours.parquet', index=False)

    # Append official flags and neighbour counts to the local rows.
    # 把官方 flags 和邻居数量附到本地记录上，不改变原有筛选。
    official = neighbours.copy()
    for column in neighbours.columns:
        if column not in PAIR:
            official = official.rename(columns={column: column + '_adql'})
    official['pair_found_adql'] = True
    verified = pairs.merge(official, on=PAIR, how='left', validate='one_to_one')
    verified['pair_found_adql'] = verified['pair_found_adql'].fillna(False)
    counts = neighbours.groupby('source_id')['dr3_source_id'].nunique()
    source_check = pd.DataFrame({'source_id': dr4_ids})
    source_check['n_dr3_neighbours_adql'] = source_check['source_id'].map(counts).fillna(0).astype('int64')
    source_check.to_parquet(args.output / 'all_dr4_sources.parquet', index=False)
    verified['n_dr3_neighbours_adql'] = verified['source_id'].map(counts).fillna(0).astype('int64')
    verified['unique_dr3_neighbour_adql'] = verified['n_dr3_neighbours_adql'] == 1
    verified.to_parquet(args.output / 'verified_pairs.parquet', index=False)

    summary = {
        'checked_at_utc': datetime.now(timezone.utc).isoformat(),
        'tap_url': TAP_URL, 'input_file': str(args.pairs),
        'xp_file': str(args.xp_file) if args.xp_file else None,
        'forward_matching': 'local input; not queried online',
        'dr4_ids_checked': len(dr4_ids), 'local_pairs_checked': len(pairs),
        'official_pairs_returned': len(neighbours),
        'local_pairs_missing': len(missing), 'additional_official_pairs': len(additional),
        'all_local_pairs_confirmed': len(missing) == 0,
        'same_pair_set': len(missing) == 0 and len(additional) == 0,
        'dr4_with_one_dr3': int((counts == 1).sum()),
        'dr4_without_dr3': int((source_check['n_dr3_neighbours_adql'] == 0).sum()),
        'dr4_with_multiple_dr3': int((counts > 1).sum()),
        'global_dr3_uniqueness_checked': False,
        'quality_cuts_applied': False,
    }
    (args.output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(summary, indent=2))
    if len(missing) > 0:
        raise SystemExit('Some local pairs were not returned / 部分本地匹配未被官方返回')
    if args.require_identical and len(additional) > 0:
        raise SystemExit('Additional official pairs found / 官方返回了额外候选')


if __name__ == '__main__':
    main()
