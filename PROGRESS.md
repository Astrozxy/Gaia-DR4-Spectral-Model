# Progress / 进度记录

Snapshot / 检查时间：**2026-12-05 00:50:32 UTC / 2026-12-04 16:50:32 PST**.
This is a saved snapshot, not a live dashboard. / 这是带时间戳的记录，不是实时状态。

## Current production / 当前生产

| Item / 项目 | Value / 数值 |
|---|---|
| Sherlock array / 数组作业 | `54753551`, tasks 1–10 |
| State at check / 检查时状态 | All ten RUNNING / 十路均在运行 |
| Input rows / 输入行数 | 9,733,216 |
| Written rows / 已写行数 | 952,576 (9.7869%) |
| Elapsed / 作业已用时 | 8 min 2 sec / 8 分 2 秒 |
| Slowest estimated remaining / 最慢任务预计剩余 | 78.98 min, provisional / 约 79 分钟，动态估计 |
| Usable numerical status / 数值状态正常 | 952,567 |
| Nonfinite raw flux/covariance / 原始值非有限 | 9, retained and flagged / 保留并标记 |
| Inversion failures / 求逆失败 | 0 at this snapshot / 本次记录为 0 |
| Final verified parts / 最终核验完成分卷 | 0/10 |

Automatic five-minute monitoring was **deleted at the user's request** after this
snapshot. Computation continues. Do not interpret the absence of further updates
as completion or failure, and do not automatically resume monitoring.
用户随后要求停止五分钟监控，自动化已删除；服务器计算继续。没有后续更新不代表完成或失败。

## Locations / 数据与代码位置

On Sherlock / Sherlock 上：

```text
/scratch/users/astrozxy/harmonized_xp_dr4_20261203/
├── row_aligned_20261204/files/trainingset_part01.h5 ... part10.h5
└── spectra_precision_20261204/
    ├── code/
    ├── logs/production-54753551_1.log ... production-54753551_10.log
    ├── pilot/summary.json
    └── files/trainingset_part01_spectra.h5 ... part10_spectra.h5
```

Files ending in `.h5.partial` are unfinished. A part is verified only when its
final `.h5` and `.verified.json` exist, the report has `complete=true` and
`ids_and_labels_verified=true`, and its Slurm task finishes with exit code 0.
All ten verified reports must sum to 9,733,216 rows. `/ptmp` on Raven contains the
raw training copy uploaded by the user; this production runs on Sherlock.
只有最终 H5、通过的 verified.json 和成功作业状态一起出现才算完成；partial 不可作为交付文件。

## Validation and method / 验证与方法

Pilot `54752871` passed: **3,840 rows**, 128 from the beginning, middle and end of
each of ten parts; 35 seconds elapsed. All pilot rows had usable inverses, maximum
inverse residual **5.685e-9**. Checks covered source-ID alignment, BP+RP reconstruction,
packed versus dense chi-square, and comparison to the previous paper implementation.
The sample needed no eigenvalue clipping; this does not imply that all production rows will.
小规模验证覆盖十个分卷、共 30 段；上述结果仅代表测试样本。

DR4 basic projection uses GaiaXPy 3.0.0, 72 points at 332–1042 nm in 10 nm steps.
Precision follows the additional-error model and eigenvalue floor of
[Zhang, Green & Rix (2023), Eqs. 2–4](https://arxiv.org/html/2303.03420v2#S2.SS1).
Outputs retain float64 flux, original covariance upper triangle, regularized
precision upper triangle, original labels/flags and numerical diagnostics.
Both triangles include the diagonal (2,628 values per row). No quality filtering is applied.
See [the data format and chi-square example](spectra/README.md).

Estimated compressed spectral data size is about **316 GB**, plus copied labels
and metadata; this is a pilot-based estimate, not a final measured size.
压缩后光谱数据预计约 316 GB，另加标签等元数据；最终大小尚未测得。

The published `spectra/` contains the runtime scripts and pilot report. The unused
historical Orion entry point was removed from `paper_reference.py`; the two functions
actually used by this run are unchanged (verified by comparing their Python ASTs).
GitHub 仅整理掉参考模块中未调用的旧 Orion 主程序，实际使用的两个函数未改变。
The running Sherlock snapshot was not modified during publication.
