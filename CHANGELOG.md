# Changelog

## v1.0.0 — 2026-11-30

首个公开版本。

### 功能

- **stage 1 `solve_pirf.py`**：从已知寿命的参考样品解出复数仪器相量 `p_IRF`，
  输出 `p_irf / p_ref / p_true / y_coarse / meta`（meta 含 md5、网格、τ_ref、本底、t0、ω、T）。
- **stage 2 `apply_pirf.py`**：用 `p_IRF` 对每个 cube 逐像素做复数除法，
  输出 `G_raw/S_raw/G/S/tau_ph_ps/r/photons/mask` 与 `summary.csv`。
  `--tau-mode discrete`（默认，离散 τ–角度查找表反演）或 `continuous`（连续公式）。
- **stage 3 `plot_phasor.py`**：每个 cube 出一张「原始 / 校正」双联相图，
  蓝色对数密度、通用半圆、2–6 ns 弧标、中位相量白圈 + 寿命标注；
  9×9 cm/面板、300 dpi PNG + 矢量 PDF；`--weight photons|pixels` 切换加权口径。
- **`verify_pipeline.py`**：15 项自检（合成数据还原、真实数据基准、逐像素除法自洽、契约负测试）。
- **一键脚本**：`run_all.sh` / `run_all.bat` / `run_all.ps1`，自动定位解释器、缺依赖时安装。

### 口径

- 时间轴与周期取自文件头（`T = n·dt`，不重频写死）。
- 本底 `auto` 用脉冲前窗截尾均值（稀疏计数下中位数恒为 0）。
- 参考与样品共用同一 `--bins`；`p_IRF` 不跨通道、不跨波长借用。
- 相图两栏共用同一色标，可直接对读密度变化。

### 验证

- Linux（Python 3.12 / numpy 2.4.6 / sdtfile 2026.2.8）与 Windows 11（Python 3.12）均为 15/15 PASS。
- 随包数据的基准值：`p_IRF = +0.638353+0.708662i`（|p| = 0.953780，t0 = 1667.4 ps），
  两个 cube 校正后 τφ 分别为 2995.4 ps 与 3360.2 ps。

### 文档

- 三语 README：`README.md`（English，默认）、`README.zh-TW.md`（繁體中文）、
  `README.zh-CN.md`（简体中文），互链语言切换；内容与数值口径完全一致。

### 许可证

- 代码 Apache-2.0（含专利授权条款），数据仅授权用于复现本包结果。

### 兼容性

- Windows 控制台 cp936：stdout/stderr 设 `errors='replace'`，`run_all.bat` 切 65001。
- 字体：按 Windows → macOS → Linux 顺序查找 Arial，缺失时回退 DejaVu Sans 并告警。
