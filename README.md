# Gaia DR4 XP export / Gaia DR4 XP 导出

Match a stellar-parameter catalog's DR3 IDs to DR4, save original XP data first,
then reconstruct basic spectra and full covariance on Sherlock.
在 Sherlock 匹配恒星参数表的 DR3 ID 与 DR4，先保存原始 XP，再生成 basic 光谱及完整协方差。

## Files / 文件用途

| File / 文件 | Purpose / 用途 |
|---|---|
| [`export_simple.py`](export_simple.py) | Main entry: match → raw → basic / 主入口：匹配 → 原始 → 投影 |
| [`project.py`](project.py) | Basic projection and 638 nm SNR / basic 投影和 638 nm SNR |
| [`h5tables.py`](h5tables.py) | Lossless H5 read/write, including nulls / 无损读写 H5，保留空值 |
| [`rebuild_basic.py`](rebuild_basic.py) | Collaborator reconstruction from raw H5 / 合作者从原始 H5 重建 |
| [`jobs/`](jobs/) | Three dependent Slurm stages / 三个有先后依赖的 Slurm 阶段 |
| [`validation/`](validation/) | Checks required by the jobs / 作业实际调用的验证 |

The former `extract_xp.py` duplicated the production projection and has been
removed. No datasets, logs or temporary outputs are included.
旧 `extract_xp.py` 与当前投影功能重复，已删除。仓库不包含数据、日志或临时输出。

## Run / 运行

Use the existing astronomy environment and submit **from this repository's
root directory**. The current Sherlock jobs are already submitted; the commands
below are for a fresh run, with prepared inputs and unused output paths.
使用已有天文环境，**从仓库根目录提交**。当前 Sherlock 作业已提交；下面命令用于输入齐备、
输出路径尚未使用的新运行，不要重复提交。

```bash
match_job=$(sbatch --parsable jobs/match.sbatch)
raw_job=$(sbatch --parsable --dependency="afterok:$match_job" --kill-on-invalid-dep=yes jobs/raw_first.sbatch)
sbatch --dependency="afterok:$raw_job" --kill-on-invalid-dep=yes jobs/basic_after_raw.sbatch
```

The corresponding Python stages, run inside compute allocations, are:
对应的 Python 阶段，在计算节点作业内运行：

```bash
python export_simple.py match
python export_simple.py raw
python export_simple.py basic
```

Paths are defined at the top of `export_simple.py`: official data at
`$OAK/data/gaia/dr4`, parameter inputs at
`$SCRATCH/harmonized_xp_dr4_20261203/inputs/`, and outputs under its sibling
`compact_export/`. Input H5 uses compound dataset `/data` with integer
`gdr3_source_id`. Adjust paths and environment activation for another deployment.
路径常量在主程序顶部；参数 H5 的 `/data` 是含整数 `gdr3_source_id` 的复合数据集。
换环境时修改路径与环境激活语句。核心依赖版本见 `requirements.txt`。

## Matching and outputs / 匹配与输出

Scan the full local official neighbourhood twice: input DR3 → all candidate DR4,
then those DR4 → **all** DR3 neighbours, including competitors outside the
parameter catalog. Both counts must equal 1 for the main sample, before quality
or XP-availability cuts. Export does not discard sources based on quality.
完整本地官方邻居表扫描两遍：输入 DR3 → 全部候选 DR4，再由这些 DR4 → 全部 DR3 邻居，
包括参数表外的竞争源。质量或 XP 可用性筛选前双向计数都为 1 才进入主样本；导出不按质量删源。

| Output / 输出 | Sample / 样本 |
|---|---|
| `xp_one_to_one_raw.h5` | Unique both ways, original XP / 双向唯一，原始 XP |
| `xp_ambiguous_raw.h5` | Ambiguous, original XP / 多重匹配，原始 XP |
| `xp_one_to_one_basic.h5` | Unique both ways, flux and covariance / 双向唯一，光谱与协方差 |
| `xp_ambiguous_basic.h5` | Ambiguous, flux and covariance / 多重匹配，光谱与协方差 |

Both raw files finish before full-scale projection starts. They preserve every
XP column and null mask, complete XP summary and source flags, selected
photometry/astrometry fields, parameters, matching/audit tables, and provenance.
Each DR4 spectrum is stored once per file; matches link XP rows to parameter rows.
先完成两份原始文件，再做全量投影。原始文件保留全部 XP 列和空值掩码、完整 XP 摘要及源 flags、
选定测光／天体测量字段、参数、匹配／审计表和来源信息。每个文件内同一 DR4 光谱只存一次，
通过匹配表关联光谱行和参数行。

Raw quality flags include BP/RP SNR at 638 nm > 1 and zero contaminated XP transits
in both bands. `recommended_training_pre_projection` also requires uniqueness
and `probable_match`. Basic files add finite-flux/covariance checks and the final
`recommended_training` flag. Shared IDs and official flags keep the same order.
原始质量标记包含两通道 638 nm SNR > 1 且污染次数均为 0；投影前推荐标记再要求唯一性和
`probable_match`。basic 增加光谱／协方差有限性检查和最终推荐标记；共有 ID 与官方 flags 行序一致。

Projection uses GaiaXPy 3.0.0, DR4 basic, input correction on, truncation off,
and full correlation. Sampling is 332–1042 nm every 10 nm (72 points); flux is
divided by `1e-18`, covariance by `1e-36`, with no extra error inflation or floor.
投影采用上述配置，72 点取样；流量除以 `1e-18`、协方差除以 `1e-36`，不额外增加误差或 floor。

## Validation and reconstruction / 验证与重建

| Used by / 调用者 | Validation module / 验证模块 | Check / 检查 |
|---|---|---|
| `jobs/match.sbatch` | `validation.preflight` | Catalog checksum and flag roundtrip / 参数表校验值与 flags 无损读写 |
| `jobs/match.sbatch` | `validation.verify_orion_matches` | Official ADQL DR4 → DR3 external check / 官方 ADQL 外部反查 |
| `jobs/match.sbatch` | `validation.validate_orion` | Full Orion projection against reference / 完整 Orion 投影对照参考 |
| `jobs/raw_first.sbatch` | `validation.check_raw_first` | Separate raw/basic workflow and row mappings / 拆分流程与行映射 |

These checks require the existing Orion candidate table, original XP, and saved
reference spectra/quality data; their paths are explicit in the modules and jobs.
Run modules from the repository root with `python -m validation.<name>`.
Official ADQL checks only the Orion reverse relation; global uniqueness comes
from the two local scans.
验证需要已有 Orion 候选表、原始 XP、参考光谱和质量数据；路径在模块和作业脚本中列出。
从仓库根目录以模块方式运行。官方 ADQL 只验证 Orion 反向关系，全局唯一性由本地两遍扫描确定。

Raw H5 files bundle reconstruction code, GaiaXPy calibration resources, versions,
parameter metadata, original file paths and row numbers. Read Arrow-style groups
with `h5tables.read_table()`. With the bundled helpers and compatible dependencies:
原始 H5 附带重建代码、GaiaXPy 校准资源、版本、参数元数据和来源行号；
用 `h5tables.read_table()` 读取分组。使用附带辅助代码和兼容依赖可重建：

```bash
python rebuild_basic.py xp_one_to_one_raw.h5 rebuilt_spectra.h5
```

Only final `.h5` files with `complete=True` are deliverables. Existing files are
not overwritten; interrupted `.partial` outputs need inspection before restart.
There is no automatic resume. Recorded input-manifest MD5 values are not freshly
recomputed checksums.
仅最终 `.h5` 且 `complete=True` 才可交付；拒绝覆盖已有文件，中断后的 `.partial` 须检查后再处理，
不支持自动续跑。输入清单 MD5 为原样记录，并非重新计算。
