# Gaia DR4 XP training data / Gaia DR4 XP 训练数据

Current work converts ten prepared, row-aligned raw-XP training parts into basic
spectra and upper-triangle precision matrices on Sherlock.
当前工作将十个逐行对齐的原始 XP 训练分卷转换为 basic 光谱与逆协方差上三角。

- **[Progress and handoff / 进度与交接](PROGRESS.md)**: timestamped job state, paths,
  completed validation, and completion criteria. Automatic monitoring is stopped.
- **[Current code and data format / 当前代码与数据格式](spectra/README.md)**:
  projection, paper-2023 covariance treatment, flags and chi-square examples.
- **[Conversion / 转换核心](spectra/convert_spectra.py)** and
  **[part runner / 分卷入口](spectra/production.py)**.
- **[Pilot validation / 小规模验证](spectra/pilot.py)** and
  **[measured results / 验证结果](spectra/pilot_summary.json)**.

The current input contains **9,733,216 rows**, selected by exactly one DR4 candidate
per input DR3 source before XP availability. This is **not** a claim of uniqueness
in the reverse DR4-to-DR3 direction. Different DR3 labels can have the same DR4
spectrum, and each training row is preserved. Official flags are retained without cuts.
当前样本按输入 DR3 的 DR4 候选计数为一选择；不是双向唯一。相同 DR4 可以对应多行 DR3 标签。

Spectral outputs use 72 wavelengths, 332–1042 nm at 10 nm intervals, and float64.
The raw covariance and the paper-regularized precision describe different error
models; they are not mutual inverses. Both are saved as upper triangles including
the diagonal. Original stellar labels and flags accompany the full products.
原始协方差与按论文处理后的逆协方差不是互逆矩阵；两者含对角线上三角均保留。

The self-contained `spectra/` directory records the current pipeline dependencies
alongside the entry points. Its Slurm scripts use the existing Sherlock deployment
paths. These jobs are already running; do not submit duplicates. For a separate
deployment, set new input/output paths and use the recorded software versions.
`spectra/` 为当前流程的独立代码目录；提交脚本使用已有部署路径，新运行须先修改输出位置。

The older root-level export scripts and `jobs/` / `validation/` describe an earlier
workflow (including earlier matching and quality logic). They are retained for
history and **are not the entry points for the current ten-part conversion**.
根目录旧导出脚本对应较早的流程，不能用来解释本次训练集的匹配规则或运行状态。

No H5 datasets, temporary files, or full runtime logs are tracked here.
仓库不包含 H5 数据、临时文件或完整运行日志。
