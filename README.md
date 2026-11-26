# 单侧膝上截肢者坐站项目

提案 PDF：[最终版](proposal/Group_14_Proposal_Final.pdf) · [初稿](proposal/Group%2014_Proposal_Draft.pdf)

工作题目：**Sit-to-Stand and Stand-to-Sit Biomechanics After Unilateral Transfemoral Amputation**。

目前已确定研究人群和公开数据集。主问题为“两条腿分担得更平均，健侧膝就更轻松吗”，辅助分析“假肢帮得少，健侧是在多用膝还是多用髋”；起立与坐下的差异保留为次要比较。已有 TF03 单人试分析，用于确认数据读取、绘图和缺失值筛选的可行性。已讨论的全部问题及取舍见 [研究问题记录](reports/Research_Questions_and_Decisions.md)，后续可据此重新审视方向。

## 文件位置

| 目录 | 内容 |
|---|---|
| `proposal/` | 提案的 PDF、LaTeX 源文件和矢量图 |
| `scripts/` | 适用于本项目目录的下载与试分析脚本 |
| `results/pilot_TF03/` | 试分析图、汇总指标和逐次动作指标 |
| `reports/` | 分析定义、初步发现、数据问题和结论边界 |
| `sources/` | Figshare 元信息和数据校验清单 |

试分析说明：[reports/TF03_Pilot_Notes.md](reports/TF03_Pilot_Notes.md)。

## 数据范围和当前状态

使用 Hunt 等（2025）的[数据论文](https://doi.org/10.1038/s41597-025-04695-5)及 [Figshare v2](https://doi.org/10.6084/m9.figshare.26282872.v2)。作者数据按 CC BY 4.0 许可使用，未改写下载的 MAT 数据。

本项目的试分析使用 TF03 的部分分段文件。全体受试者分析属于后续工作。TF03 有 6 次起立和 5 次坐下；坐下仅 1 次保留有效关节动力学。体重元数据、受力单位说明和手部支撑标记仍需核查，详见试分析说明。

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
