# Gaia DR4 Spectral Model

Minimal GaiaXPy extraction of DR4 XP spectra and full flux covariance.
用 GaiaXPy 提取 DR4 XP 光谱和完整流量协方差的极简实现。

## Run / 运行

Install into your existing Python environment, then process one coefficient Parquet file.
在已有 Python 环境中安装依赖，然后处理一个系数 Parquet 文件。

```bash
python -m pip install -r requirements.txt
python extract_xp.py coefficients.parquet spectra.h5
```

The script processes all rows in batches of 256 and refuses to overwrite an existing output.
脚本每批处理 256 行，保留所有源，并拒绝覆盖已有输出。

## Method / 方法

- Sample at **332, 342, …, 1042 nm**: 72 point samples, not integrated bins.
  在上述 72 个波长取样，不是对波段积分。
- Use `release="dr4"`, `basis_type="basic"`, `input_correction=True`, `truncation=False`.
  使用标准反演基和官方系数校正，保留全部输入系数。
- GaiaXPy performs calibration, BP/RP merging, and covariance propagation.
  GaiaXPy 完成定标、BP/RP 合并及协方差传播。
- Reconstruct `C[i,j] = R[i,j] * sigma[i] * sigma[j]` from its correlations and flux errors.
  从返回的相关系数与流量误差恢复完整协方差。
- Apply a common unit conversion: flux divided by `1e-18`, covariance by `1e-36`.
  所有源使用同一单位换算，不按单颗星归一化。

`truncation=False` retains all input coefficients; the standard inverse basis still contains Gaia's own regularization.
该设置保留全部输入系数，但标准反演基本身仍包含 Gaia 的正则化。
The output has **no additional DR3-style error inflation or eigenvalue floor**. Missing values are retained; covariance need not be full rank or numerically positive definite.
输出未额外加入 DR3 论文中的误差项或特征值下限；保留缺失值，不保证协方差满秩或数值正定。

## Output / 输出

| HDF5 dataset / 数据集 | Shape / 形状 | Unit / 单位 |
|---|---|---|
| `source_id` | `(N,)` | Gaia DR4 source ID |
| `wavelength_nm` | `(72,)` | nm |
| `flux` | `(N, 72)` | `1e-18 W m^-2 nm^-1` |
| `covariance` | `(N, 72, 72)` | `(1e-18 W m^-2 nm^-1)^2` |

File attributes record settings, units, GaiaXPy version, and `complete=True` only after successful completion.
文件属性记录参数、单位和 GaiaXPy 版本；全部完成后才设置 `complete=True`。

The original extraction was validated on an Orion file with 13,333 sources using GaiaXPy 3.0.0.
原提取流程已用 GaiaXPy 3.0.0 在含 13,333 个源的 Orion 文件上验证。

References / 参考：[GaiaXPy](https://gaiaxpy.readthedocs.io/en/latest/) · [DR4 external calibration / DR4 外部定标](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu5pho/sec_cu5pho_specProcessing/cu5pho_ssec_specExtCalib.html)
