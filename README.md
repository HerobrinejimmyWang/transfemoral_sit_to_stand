# 单侧膝上截肢者坐站项目

提案 PDF：[最终版](proposal/Group_14_Proposal_Final.pdf) · [初稿](proposal/Group%2014_Proposal_Draft.pdf)

工作题目：**Sit-to-Stand and Stand-to-Sit Biomechanics After Unilateral Transfemoral Amputation**。

最终提案聚焦于无手支撑起立时的健侧髌腱负荷，主要分析健侧足承重比例与估计峰值拉应力的关系。分析沿用 TF03 试算，并将同一流程用于 Figshare v2 的可用受试者。早期选题和取舍保存在 [研究问题记录](reports/Research_Questions_and_Decisions.md)。

## 文件位置

| 目录 | 内容 |
|---|---|
| `proposal/` | 提案的 PDF、LaTeX 源文件和矢量图 |
| `scripts/` | 数据下载、筛选、批处理和试分析 |
| `paper/` | 可用 XeLaTeX 编译的报告骨架 `main.tex` |
| `results/pilot_TF03/` | 试分析图、汇总指标和逐次动作指标 |
| `results/data_v2_screen/` | 本地生成的九人筛选表、逐次筛选原因与合格起立指标 |
| `results/cohort_model/` | 受试者均值、相关与留一结果、模型参数敏感性及汇总图 |
| `reports/` | 分析定义、初步发现、数据问题和结论边界 |
| `sources/` | Figshare 元信息和数据校验清单 |

试分析说明：[reports/TF03_Pilot_Notes.md](reports/TF03_Pilot_Notes.md)。

## 数据范围和当前状态

使用 Hunt 等（2025）的[数据论文](https://doi.org/10.1038/s41597-025-04695-5)及 [Figshare v2](https://doi.org/10.6084/m9.figshare.26282872.v2)。作者数据按 CC BY 4.0 许可使用，未改写下载的 MAT 数据。

九人均已列入筛选表。v2 可直接核验八人的 70 次起立，53 次通过无手支撑及健侧膝信号检查，其中 48 次（六人）可联合分析足底承重和髌腱应力。筛选规则见 [方法与锁定公式](reports/Data_v2_and_locked_methods.md)。下载脚本将 Figshare v2 文件索引写入本地 `sources/data_v2_index.json`。

## 运行批处理

在项目根目录使用 Python 3.11 或更新版本。

```powershell
python -m pip install -r requirements.txt
python scripts/download_data_v2.py
python scripts/sts_batch.py
python scripts/analyze_cohort.py
python -m unittest discover -s tests
```

默认下载批处理所需的文件和数据索引。加 `--full` 可将 Figshare v2 全量文件下载到本地 `data/figshare_v2/`，并按发布清单验证 MD5。全量缓存约 11.4 GB。原始数据、逐人结果、索引和临时文件均由 `.gitignore` 排除。使用 `--subjects TF03 --include-prosthesis --output-dir work/batch_TF03` 可由同一模块复现 TF03 的两种分段。`python scripts/analyze_patellar_tendon_pilot.py` 通过批处理模块复现历史髌腱试算的 CSV 和图。

全量下载后，运行 `python scripts/verify_native_segments.py` 可从作者的 200 Hz 文件重算 8 Hz 滤波、核对无填充起立切片，并输出动力学单位核验。TF01 和 TF02 的健侧膝力矩按绝对力矩（N·m）处理。单位证据见[方法说明](reports/Data_v2_and_locked_methods.md#kinetic-unit-audit)。

## 首轮模型结果

48 次有效起立来自 6 名受试者。按受试者均值计算，整段健侧足承重比例与估计峰值应力的 Spearman `ρ = 0.43`，双脚总垂直力峰值时的承重比例对应 `ρ = −0.09`。只用整段承重比例拟合的线性模型，在逐人留出时的预测误差为 7.31 MPa，高于训练组均值基线的 6.84 MPa。相关和预测结果均作为小样本探索结果。

[双面板图](results/cohort_model/support_share_vs_stress.png) · [受试者均值](results/cohort_model/participant_means.csv) · [相关与逐人留出](results/cohort_model/associations.csv) · [参数敏感性](results/cohort_model/model_sensitivity.csv)

## 复现试分析

在本项目根目录运行：

```powershell
python scripts/analyze_pilot.py
```

需要 Python、NumPy、SciPy、Matplotlib 和 Times New Roman。脚本通过自身位置确定 `data/` 与 `results/pilot_TF03/`，也可从其他工作目录调用。下载脚本 `scripts/download_pilot_data.py` 通过公开 Figshare 接口和 HTTP 范围下载获取分析子集；在新克隆的仓库中，请先运行 `python scripts/download_pilot_data.py` 获取数据（下载脚本需要 requests）。

如需在单独目录检查复现，可指定：

```powershell
python scripts/analyze_pilot.py --output-dir work/reproduction_check
```

交付压缩包、下载数据和临时文件保存在本地。
