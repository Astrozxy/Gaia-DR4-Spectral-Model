# Gaia DR4 Spectral Model

Match a stellar-parameter catalog's DR3 IDs to DR4, export original XP data,
then reconstruct basic spectra and full covariance on Sherlock.
在 Sherlock 将恒星参数表的 DR3 ID 匹配到 DR4，先导出原始 XP 数据，
再生成 basic 光谱及完整协方差。代码注释与本说明均为中英文。

## Main entry / 主入口

[`export_simple.py`](export_simple.py) has three stages. Run them in this order
inside Slurm allocations, using the existing astronomy environment.
主程序分三个阶段，在已有天文环境的 Slurm 作业中按顺序运行：

```bash
python export_simple.py match
python export_simple.py raw
python export_simple.py basic
```

The raw stage completes **both raw files before full-scale projection starts**.
The basic stage reads those finished H5 files, keeping their source order.
原始阶段先完成两份原始文件，再开始全量投影；basic 阶段直接读这两份 H5，保持源的行序。

## Matching / 匹配规则

1. Scan the complete local official `Dr3Neighbourhood` table for all DR4
   candidates of the input DR3 IDs.
   从输入 DR3 出发，扫描完整本地官方对应表，找出全部 DR4 候选。
2. Scan it again for **all DR3 neighbours** of those DR4 IDs, including DR3
   sources outside the parameter catalog.
   再从找到的 DR4 出发，查全部 DR3 邻居，包括参数表外的竞争源。
3. A main-sample pair must have `n_dr4_for_dr3 == 1` **and**
   `n_dr3_for_dr4 == 1`. All other pairs go to the ambiguous sample.
   主样本必须双向都只有一个邻居；其余对应关系进入多重匹配样本。

Counts precede XP availability, `probable_match`, and quality cuts. No quality
cut removes exported sources. Each DR4 XP record is stored once within each
file; the match table links it to the relevant parameter row(s).
计数在检查 XP 可用性、`probable_match` 和质量之前完成；导出不按质量删源。
每个文件内同一 DR4 的 XP 只保存一次，由对应表关联恒星参数行。

All-sky matching stays local on Sherlock. [`verify_orion_matches.py`](verify_orion_matches.py)
uses official ESA ADQL only for the external Orion DR4 → DR3 reverse check.
That external check alone does not establish global DR3-side uniqueness.
全天匹配在 Sherlock 本地完成；外部 Orion 验证仅在 DR4 → DR3 反查时使用官方 ADQL。
单凭这项外部验证不能证明 DR3 侧全局唯一。

## Inputs and jobs / 输入与作业

The scripts use the current project layout; change the path constants and job
environment activation if deploying elsewhere.
脚本使用当前项目目录结构；换环境时修改路径常量和作业中的环境激活语句。

| Input / 输入 | Location / 位置 |
|---|---|
| Official DR4 tables and manifests / 官方表及文件清单 | `$OAK/data/gaia/dr4` |
| Parameter catalog, metadata, download receipt / 参数表、元数据、下载记录 | `$SCRATCH/harmonized_xp_dr4_20261203/inputs/` |
| Output directory / 输出目录 | `$SCRATCH/harmonized_xp_dr4_20261203/compact_export/` |
| Deployed code / 作业读取的代码目录 | `$SCRATCH/harmonized_xp_dr4_20261203/raw_first_code/` |

The input H5 contains a compound `/data` dataset with integer `gdr3_source_id`.
`preflight.py` checks the downloaded catalog's known checksum and schema.
输入 H5 使用复合数据集 `/data`，含整数 `gdr3_source_id`；预检查核对已下载参数表的校验值和结构。

The supplied validation also needs the existing Orion candidate-pair Parquet,
the original Orion XP file, and yesterday's reference `basic.h5` and
`quality.parquet`. Their paths are explicit in `match.sbatch`,
`validate_orion.py`, and `check_raw_first.py`. Data and calibration packages
are not distributed in this repository.
配套验证需要已有 Orion 候选对应表、原始 XP 文件，以及昨日的 `basic.h5` 和
`quality.parquet`；路径在上述脚本中明确列出。仓库不附带这些数据或校准包。

For a **fresh run with prepared inputs and unused output paths**, copy the
repository files into the deployed-code directory and submit from there:
**仅在输入齐备、输出路径尚未使用的新运行中**，将仓库文件放入作业代码目录，再提交：

```bash
cd "$SCRATCH/harmonized_xp_dr4_20261203/raw_first_code"
match_job=$(sbatch --parsable match.sbatch)
raw_job=$(sbatch --parsable --dependency="afterok:$match_job" --kill-on-invalid-dep=yes raw_first.sbatch)
sbatch --dependency="afterok:$raw_job" --kill-on-invalid-dep=yes basic_after_raw.sbatch
```

`match.sbatch` checks inputs, runs the full Orion ADQL and projection checks,
then matches the full parameter catalog. `raw_first.sbatch` validates the
separated raw/basic workflow on Orion before exporting all raw data.
`basic_after_raw.sbatch` starts only after the raw job succeeds.
匹配作业先做输入检查、完整 Orion ADQL 与投影验证，再匹配全量参数表；
原始导出作业先验证拆分后的流程，再导出全量原始数据；投影作业仅在原始作业成功后启动。

The current Sherlock run has already completed matching; these commands are
reproduction instructions, not a request to submit duplicate jobs. Existing
outputs are refused. Failed `.partial` files need inspection before restarting;
there is no automatic resume.
当前 Sherlock 已完成匹配，这些命令用于复现，不应重复提交当前作业。
脚本拒绝覆盖已有输出；失败的 `.partial` 需要检查后再处理，不支持自动断点续跑。

## Four outputs / 四份输出

| File / 文件 | Contents / 内容 |
|---|---|
| `xp_one_to_one_raw.h5` | Both directions unique, original XP / 双向唯一的原始 XP |
| `xp_ambiguous_raw.h5` | Ambiguous matches, original XP / 多重匹配的原始 XP |
| `xp_one_to_one_basic.h5` | Same main sample, flux and full covariance / 主样本光谱及完整协方差 |
| `xp_ambiguous_basic.h5` | Same ambiguous sample, flux and full covariance / 多重匹配光谱及完整协方差 |

The raw files preserve all XP columns, nulls and schema metadata, full
`XpSummary` and `AllSourceFlags`, selected photometry/astrometry fields,
parameter values and metadata, match multiplicities, and input file/row
provenance. Missing-XP matches and the complete DR4 neighbourhood for exported
sources are retained under `audit`.
原始文件保存全部 XP 列、空值和结构元数据、完整 `XpSummary` 与 `AllSourceFlags`、
选定的测光／天体测量列、恒星参数及元数据、匹配数量和原始文件／行号。
缺少 XP 的对应关系、导出源的完整 DR4 邻居表保留在 `audit` 中。

`h5tables.read_table()` reads the lossless Arrow-style groups; the raw groups
are not simple flat H5 datasets. Each raw H5 embeds reconstruction code, the
installed GaiaXPy package with calibration resources, and software versions.
Use [`rebuild_basic.py`](rebuild_basic.py) with the bundled helpers and compatible
dependencies to reconstruct flux and covariance from a raw H5 alone.
用 `h5tables.read_table()` 读取无损 Arrow 分组；这些分组不是简单的平面数据集。
每份原始 H5 内置重建代码、含校准资源的 GaiaXPy 包及软件版本；
使用附带辅助代码和兼容依赖，可通过 `rebuild_basic.py` 仅从原始 H5 重建光谱与协方差。

```bash
python rebuild_basic.py xp_one_to_one_raw.h5 rebuilt_spectra.h5
```

Only final `.h5` files with `complete=True` are finished deliverables.
Manifest MD5 values are labelled as recorded, not freshly recomputed.
只有最终 `.h5` 文件且 `complete=True` 才算完成；文件清单 MD5 标明为原样记录，并非重新计算。

## Quality and projection / 质量与投影

The raw stage retains the agreed BP/RP SNR at 638 nm and requires both SNRs
above 1 and both XP contaminated-transit counts equal to zero for
`passes_orion_quality_selection`. `recommended_training_pre_projection`
combines this with uniqueness and `probable_match`.
原始阶段保留已定 638 nm BP／RP SNR；质量标记要求两者均大于 1，且两通道 XP 污染次数均为 0。
投影前推荐标记再结合双向唯一和 `probable_match`。

Basic files add `flux_finite`, `covariance_finite`, and the final
`recommended_training` flag. Unknown projection validity is not represented as
passing in the raw files. Shared IDs, parameter rows and official flags retain
the same order and content.
basic 文件补充光谱、协方差有限性检查和最终推荐标记；原始文件不会把尚未计算的投影有效性当作通过。
两版共有的 ID、参数行和官方 flags 保持相同顺序与内容。

Projection uses GaiaXPy 3.0.0, `release='dr4'`, `basis_type='basic'`,
`input_correction=True`, `truncation=False`, and `with_correlation=True`.
It samples 332–1042 nm every 10 nm (72 points), divides flux by `1e-18` and
covariance by `1e-36`, and adds no error floor or extra inflation.
投影采用上述已定配置，332–1042 nm 每 10 nm 取样，共 72 点；流量除以 `1e-18`，
协方差除以 `1e-36`，不额外增加误差项或特征值下限。

[`project.py`](project.py) contains the projection and SNR calculations.
[`requirements.txt`](requirements.txt) records the checked core versions;
use the existing Sherlock environment for the ongoing run.
`project.py` 实现投影和 SNR；依赖文件记录已核验的核心版本，当前运行继续使用已有 Sherlock 环境。

The earlier [`extract_xp.py`](extract_xp.py) remains a small standalone
single-Parquet extractor; it does not perform parameter matching.
原 `extract_xp.py` 仍可单独提取一个 Parquet 文件，不负责参数匹配。
