"""Lossless Arrow columns in HDF5, including nulls / HDF5 无损保存 Arrow 列及空值。"""
import h5py
import numpy as np
import pyarrow as pa


def extend(group, name, data):
    data = np.asarray(data)
    if name not in group:
        chunks = (1,) + data.shape[1:] if data.ndim == 3 else True
        options = dict(compression='gzip', compression_opts=1, shuffle=True)
        if group.file.attrs.get('temporary_uncompressed', False):
            options = {}
        group.create_dataset(name, shape=(0,) + data.shape[1:],
                             maxshape=(None,) + data.shape[1:], dtype=data.dtype,
                             chunks=chunks, **options)
    d = group[name]
    start = len(d)
    d.resize(start + len(data), axis=0)
    d[start:] = data


def append_table(group, table):
    table = table.combine_chunks()
    if '_arrow_schema' not in group:
        group['_arrow_schema'] = np.frombuffer(table.schema.serialize().to_pybytes(), dtype='u1')
        group.attrs['rows'] = 0
    else:
        schema = pa.ipc.read_schema(pa.BufferReader(group['_arrow_schema'][:].tobytes()))
        assert schema.equals(table.schema, check_metadata=True), 'Arrow schema changed'
    for field in table.schema:
        col = table[field.name].chunk(0) if len(table) else pa.array([], type=field.type)
        g = group.require_group(field.name)
        extend(g, 'valid', col.is_valid().to_numpy(zero_copy_only=False))
        if pa.types.is_null(field.type):
            # Empty object columns can have Arrow null type / 空对象列可能为 Arrow null 类型。
            extend(g, 'values', np.zeros(len(col), dtype='u1'))
        elif pa.types.is_list(field.type) or pa.types.is_large_list(field.type):
            offsets = col.offsets.to_numpy().astype('int64')
            values = col.values.slice(int(offsets[0]), int(offsets[-1] - offsets[0]))
            old = len(g['values']) if 'values' in g else 0
            if 'offsets' not in g:
                extend(g, 'offsets', np.array([0], dtype='int64'))
            extend(g, 'offsets', offsets[1:] - offsets[0] + old)
            extend(g, 'values', values.fill_null(0).to_numpy(zero_copy_only=False))
            extend(g, 'element_valid', values.is_valid().to_numpy(zero_copy_only=False))
        elif pa.types.is_string(field.type) or pa.types.is_large_string(field.type):
            encoded = [s.encode('utf-8') if s is not None else b'' for s in col.to_pylist()]
            old = len(g['values']) if 'values' in g else 0
            if 'offsets' not in g:
                extend(g, 'offsets', np.array([0], dtype='int64'))
            extend(g, 'offsets', np.cumsum([len(s) for s in encoded], dtype='int64') + old)
            extend(g, 'values', np.frombuffer(b''.join(encoded), dtype='u1'))
        else:
            fill = False if pa.types.is_boolean(field.type) else 0
            extend(g, 'values', col.fill_null(fill).to_numpy(zero_copy_only=False))
    group.attrs['rows'] += len(table)


def read_table(group, start=0, stop=None):
    stop = int(group.attrs['rows']) if stop is None else stop
    schema = pa.ipc.read_schema(pa.BufferReader(group['_arrow_schema'][:].tobytes()))
    arrays = []
    for field in schema:
        g = group[field.name]
        mask = ~g['valid'][start:stop]
        if pa.types.is_null(field.type):
            arr = pa.nulls(stop - start)
        elif pa.types.is_list(field.type) or pa.types.is_large_list(field.type):
            offsets = g['offsets'][start:stop + 1]
            a, b = int(offsets[0]), int(offsets[-1])
            values = pa.array(g['values'][a:b], type=field.type.value_type,
                              mask=~g['element_valid'][a:b])
            cls = pa.LargeListArray if pa.types.is_large_list(field.type) else pa.ListArray
            arr = cls.from_arrays(offsets - a, values, type=field.type, mask=pa.array(mask))
        elif pa.types.is_string(field.type) or pa.types.is_large_string(field.type):
            offsets = g['offsets'][start:stop + 1]
            a, b = int(offsets[0]), int(offsets[-1])
            values = g['values'][a:b].tobytes()
            offsets -= a
            arr = pa.array([None if mask[i] else values[offsets[i]:offsets[i+1]].decode('utf-8')
                            for i in range(stop - start)], type=field.type)
        else:
            arr = pa.array(g['values'][start:stop], type=field.type, mask=mask)
        arrays.append(arr)
    return pa.Table.from_arrays(arrays, schema=schema)


def verify_roundtrip():
    import tempfile
    sample = pa.table({'id': pa.array([2**62 + 3, None, 7], type=pa.int64()),
                       'float': pa.array([np.nan, None, 1.25], type=pa.float32()),
                       'list': pa.array([[1., None], None, []], type=pa.list_(pa.float32())),
                       'str': ['中文', None, ''], 'flag': [True, None, False],
                       'null_type': pa.nulls(3)})
    sample = sample.replace_schema_metadata({'unit': 'original'})
    with tempfile.TemporaryFile() as tmp:
        with h5py.File(tmp, 'w') as f:
            g = f.create_group('table')
            append_table(g, sample.slice(0, 1))
            append_table(g, sample.slice(1))
            out = read_table(g)
            assert out.schema.equals(sample.schema, check_metadata=True)
            for field in sample.schema:
                a, b = out[field.name], sample[field.name]
                assert a.is_null().equals(b.is_null())
                if field.name == 'float':
                    np.testing.assert_array_equal(a.to_numpy(), b.to_numpy())
                else:
                    assert a.equals(b), field.name
            assert read_table(g, 1, 3).drop(['float']).equals(sample.slice(1).drop(['float']))
            # An empty audit table must preserve its null-typed columns.
            # 空审计表也必须保留 null 类型列。
            empty = f.create_group('empty')
            append_table(empty, sample.slice(0, 0))
            restored = read_table(empty)
            assert restored.equals(sample.slice(0, 0), check_metadata=True)
    print('Lossless HDF5 roundtrip passed: int64 IDs, lists, nulls, NaNs, strings, metadata.')


if __name__ == '__main__':
    verify_roundtrip()
