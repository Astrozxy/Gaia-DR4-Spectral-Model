# DR4 basic spectra and precision / DR4 basic 光谱及逆协方差

Input: `row_aligned_20261204/files/trainingset_part01.h5` through part10.
One output row matches the same input row, including repeated DR4 sources with distinct DR3 labels.
输入十个分卷；输出行序与原始分卷相同，包括不同 DR3 标签对应同一 DR4 的情况。

GaiaXPy 3.0.0: DR4 `basic`, `input_correction=True`, `truncation=False`,
`with_correlation=True`. Sampling: 332, 342, ..., 1042 nm (72 points).
Flux unit: 1e-18 W m^-2 nm^-1; no per-source normalization.
使用官方 DR4 basic 投影及误差传播，保留官方标准差缩放；不复现旧论文脚注中的漏乘标准差问题。

The paper's Eq. (2) adds independent 0.5% flux error, a correlated 0.5%
overall zero-point term, and independent 0.1% BP/RP zero-point terms.
BP/RP vectors are their weighted contributions to GaiaXPy's merged spectrum.
Eq. (3-4) floors eigenvalues at 1e-9 in the squared flux unit above.
Precision is `U @ diag(1 / clipped_eigenvalues) @ U.T` (not a pseudoinverse).
论文方法参考 https://doi.org/10.1093/mnras/stad1941 ，误差模型用于 DR4 是沿用 DR3 的建模选择。

Main arrays / 主要数组:

- `flux`: `(rows, 72)`, float64.
- `covariance_raw_upper`: `(rows, 2628)`, original projected covariance, float64.
- `precision_upper`: `(rows, 2628)`, inverse of paper-regularized covariance, float64.
- `upper_i`, `upper_j`: explicit indices, `np.triu_indices(72)`, diagonal included.
- `flux_bp_weighted`, `flux_rp_weighted`: merged-band contributions, sum to flux for finite rows.
- `dr3_source_id`, `dr4_source_id`: int64, input order.
- Full production files copy labels, stellar-parameter metadata, original flags,
  XP summaries, photometry, astrometry and matching/audit records without cuts.
  整份产品附带原标签和原始标记；小样本测试文件只保存转换结果和源行号。
- `status`, `condition_number`, `n_eigenvalues_floored`, `inverse_residual_max`,
  `logdet_covariance`: numerical diagnostics; these are not astrophysical quality cuts.

Raw covariance and precision describe different error models; they are NOT mutual inverses.
原始协方差与处理后的逆协方差不是互逆矩阵，不能直接相乘检验单位矩阵。
All rows remain. Missing values are NaN, never zero precision masquerading as valid data.
所有记录保留；失败/缺失记录标记，不删除。`status=0` indicates a usable dense precision
under the explicit max-element inverse residual threshold 1e-5; it is not a training selection.

Reconstruct or compute chi-square / 重建或计算 χ²:

```python
i, j = f['upper_i'][:], f['upper_j'][:]
p = f['precision_upper'][row]
P = np.zeros((72, 72))
P[i, j] = p
P[j, i] = p
# residual must use the stored flux unit / 残差使用相同通量单位
chi2 = residual @ P @ residual
# Equivalent without full matrix / 不展开矩阵的等价计算
chi2 = np.sum(p * residual[i] * residual[j] * np.where(i == j, 1, 2))
```

If wavelengths are dropped, take the corresponding covariance submatrix and invert it
again. Slicing the precision gives a conditional precision, not the marginalized one.
裁剪波长后，需从对应协方差子矩阵重新求逆，不能直接裁剪逆矩阵当作边缘化结果。

Production files use `.partial` until successfully finished and `complete=True`.
原始训练集保持不变。整份转换完成前文件标为 partial，不作为已完成产品。
