# p_IRF 反解与图象矫正

*v1.0.0* · [English](README.md) | [繁體中文](README.zh-TW.md) | **简体中文**

**FLIM phasor correction from a reference dye — no IRF waveform needed.** Solve one complex
instrument phasor `p_IRF` from a reference of known lifetime, then divide it out of every
pixel's phasor. Includes a 15-check verifier, bundled example cubes, and raw-vs-corrected
phasor figures. Python ≥3.9, dependencies: `numpy`, `sdtfile`, `matplotlib`.

两段式：**stage 1** 从已知寿命的参考样品解出仪器相量 `p_IRF`；**stage 2** 用它把每个像素的相量除掉，得到矫正后的 G/S、`τφ`、离弧距离 `r`。

```
scripts/solve_pirf.py      解 p_IRF  → npz
scripts/apply_pirf.py      读 npz，逐像素矫正 cube → npz + summary.csv
scripts/verify_pipeline.py 15 项自检（合成数据 + 真实 cube 的恒等式）
data/nadh_ref.sdt          参考样品：NADH / 500 µm / 800 nm / ch0，md5 4894addb
```

## 依赖

```bash
pip install numpy sdtfile          # verify_pipeline 只用 numpy，不需要 scipy
python3 --version                  # 3.9+
```

`sdtfile` 读 Becker & Hickl `.sdt`。若系统 python 与 `pip` 不是同一个解释器（常见于 venv），
用 `python3 -m pip install sdtfile` 或把 site-packages 加进 `PYTHONPATH`。


## Windows 上运行

1. 装 **Python 3.10+**（<https://www.python.org/downloads/windows/>），安装时勾选 **Add python.exe to PATH**。
   不要用 Microsoft Store 的 `python` 别名（会弹商店）；若已装却仍提示找不到，去
   设置 → 应用 → 高级应用设置 → 应用执行别名，把 `python.exe`/`python3.exe` 关掉。
2. 解压到纯英文路径，例如 `D:\flim_pirf`（避免 OneDrive 同步目录与中文路径）。
3. 双击 **`run_all.bat`**，或右键 `run_all.ps1` → 使用 PowerShell 运行：

   ```
   powershell -ExecutionPolicy Bypass -File .\run_all.ps1
   ```

   首次会自动 `pip install numpy sdtfile`。输出在 `out\`（`pirf.npz`、`corrected\`、`verify\`）。

已在 Windows 11 + Python 3.12 实测：三段数值与 Linux 完全一致（`p_IRF=0.638353+0.708662i`、
两个 cube 的 τφ 2995.4 / 3360.2 ps），自检 15/15 PASS。

> Windows 控制台是 cp936，脚本里已把 stdout 设成 `errors='replace'`，不会因为 `−`、`ω` 之类字符报
> UnicodeEncodeError；`run_all.bat` 会 `chcp 65001`，中文显示正常。


## 相图输出（stage 3）

```
python3 scripts/plot_phasor.py --indir out/corrected --out out/figs
```

每个 cube 出一张双联图：**(a) 原始相图 / (b) p_IRF 修正后相图**，PNG（300 dpi）+ 矢量 PDF。

- 图元沿用组内既有相量图（`FLIM_Exports/animal_hist/plot_phasor_density.py`）：
  白→青→深蓝的对数密度（`#FFFFFF→#D6EFF3→#7FD8E4→#00BCD4→#0E6E86→#1a3a5c`）、
  灰色虚线通用半圆、沿弧外侧的 2–6 ns 标注、白圈标出中位相量并标寿命（ps）。
- 唐组规格：单面板 9×9 cm、Arial 轴标题 14 pt 粗、刻度 13 pt 朝外、无网格、无总标题；两栏共用一根色条（`Photons per bin (log)`；`--weight pixels` 时为 `Pixels per bin (log)`）。
- 两栏共用坐标范围（取两组数据 99.9% 分位的并集，取整到 0.02），可直接对读位移。
- 密度为 130×130 二维直方图，色标 vmax 取占据 bin 的 99.5 分位。
- **加权口径**：默认 `--weight photons`，每个像素按自身总光子数加权（色条＝该 bin 内的光子数）；
  `--weight pixels` 为每像素等权（色条＝像素数）。白圈与 ps 标签始终是逐像素中位点，不随加权改变。
- 光子加权会改变色标幅度（如 kidney 的 vmax 由 170 px 变为 5.3e4 photons），峰位仅在低光子像素多的样品上移动。

输出：`out/figs/<cube>_phasor.png` / `.pdf`。

## 快速开始

```bash
# stage 1：解 p_IRF
python3 scripts/solve_pirf.py --ref data/nadh_ref.sdt --ch 0 --tau 0.434 \
        --b auto --bins 64 --out out/pirf.npz

# stage 2：应用到 cube（--cube 可重复）
python3 scripts/apply_pirf.py --pirf out/pirf.npz \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --out out/corrected --block 0 --b auto --min-photons auto --tau-mode discrete

# 自检
python3 scripts/verify_pipeline.py --ref data/nadh_ref.sdt \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --tau 0.434 --b auto --ch 0 --workdir /tmp/verify
```

本包参考样品的输出应当逐位等于：

```
p_ref  = +0.498374+0.787869i
p_true = +0.963477+0.164626i
p_IRF  = +0.638353+0.708662i   |p|=0.953780   t0=1667.4 ps   t_peak=1759.0 ps
```

## 参数

### stage 1 `solve_pirf.py`

| 参数 | 含义 |
|---|---|
| `--ref` | 参考样品 `.sdt`。要求单指数、τ 已知、与样品**同波长、同路由通道、同重频、同计数率**。多指数参考会把自己的异质性扣进 `p_IRF`。 |
| `--ch` | 路由通道序号（0 起）。同一文件 ch0 与 ch2 的 t0 可差 270 ps、τ 差 20%，选错等于用错 IRF。 |
| `--tau` | 参考的真实寿命 (ns)。**输入假设，不是拟合值**；代码用它生成 `h_k=e^(−kΔT/τ)` 得到 `p_true`。 |
| `--b` | 每细通道本底 (counts/ch) 或 `auto`。`auto` = 峰前 −0.6 ns 窗（样本不足退到 −0.3 ns）内 99.9 分位截尾后的均值。 |
| `--bins` | 相量网格点数，必须整除细通道数。省略 = 原生 4096。决定 `ΔT = n/bins · dt` 与 `ω = 2π/T`。 |
| `--out` | 输出 npz：`p_irf / p_ref / p_true / y_coarse / meta`（meta 含 md5、bins、τ、b、t0、t_peak、ω、T）。 |

### stage 2 `apply_pirf.py`

| 参数 | 含义 |
|---|---|
| `--pirf` | stage 1 的 npz，`p_IRF` 的唯一来源，不重解。 |
| `--cube` | 图像 `.sdt`，可重复。必须三维 `(H,W,bins)`，且 `T` 与 npz 的 `T` 差 ≤0.02 ns。 |
| `--block` | 用哪个 block 作图像。多 block 文件里通常只有 block 0 是 `(512,512,256)`。 |
| `--b` | 每像素本底。`auto` = 前 3 个 bin 的中位数（与 stage 1 的 `auto` 算法不同）。 |
| `--min-photons` | mask 阈值（光子数）。`auto` = 非零像素光子数的中位数。 |
| `--tau-mode` | `discrete`（默认，见下节）或 `continuous`（连续公式，与早期分析口径对齐）。 |
| `--out` | 输出目录：每 cube 一个 npz（`G_raw/S_raw/G/S/tau_ph_ps/r/photons/mask/tau_mode`）+ `summary.csv`。 |

## τφ 口径

`--tau-mode discrete`（默认）用离散相量模型建 τ–角度查找表后插值反演，结果与网格无关
（64 格与 256 格差 ≤2 ps）：格子越粗、寿命越短，连续公式
`τφ = tan(½·atan2(S, G−0.5))/ω` 与离散采样越不闭合（0.434 ns 时 64 格偏低 21%，2.9 ns 偏低 3.3%）。
`--tau-mode continuous` 保留该连续解，用于与早期分析口径对齐；`G/S/r/mask` 两种口径完全相同。

## 判据

反解出来的 `p_IRF` 能不能采信，看三条：

1. `|p_IRF|` 接近 1。IRF 越窄越接近；本包参考 `|p|=0.9538`，等效高斯宽度 `σ_eq=612 ps`。
2. 参考与样品条件一致：同波长、同路由通道、同重频、同计数率；参考样品取单指数、寿命已知的染料，
   本包基准为 NADH（500 µM，800 nm，ch0，τ_ref = 434 ps）。
3. 同组一致性：同波长、同通道的多组数据各自反解，`|p_IRF|` 跨度应 <2%、`t0` 跨度 <50 ps。

## 使用注意

- 一个 `.sdt` 里可能存多条路由曲线，按 `--ch` 指定所用的那条（本包参考数据用 ch0）。
- 解参考与解样品必须同 `--bins`。
- `t0` 按峰位差平移：`t0_data = tpk_data + (t0_std − tpk_std)`，要求参考与样品的 IRF 同形。
- stage 2 的 `--b auto` 用前 3 个 bin；峰前有散射拖尾时改用手动 `--b`。

## 验证

```bash
python3 scripts/verify_pipeline.py --ref data/nadh_ref.sdt \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --tau 0.434 --b auto --ch 0 --workdir /tmp/verify
```

覆盖：圆周卷积下 `p_IRF` 还原、跨网格偏差、非法参数报错、`p_IRF·p_true=p_ref` 恒等式、逐像素除法自洽、mask 与几何量一致。

## 数据

`data/` 里是三个 Becker & Hickl `.sdt`，随包提供以便逐位复现上面的基准值（33 MB）：

| 文件 | 内容 | 用途 | md5 |
|---|---|---|---|
| `nadh_ref.sdt` | NADH，500 µM，800 nm，ch0 | stage 1 参考样品 | `4894addb…` |
| `kidney-lbtene-fiber-highphoto.sdt` | 肾组织 cube，512×512×64 | stage 2 示例 | `5640218a…` |
| `kidney-aki-lbtene-fiber-highphoto.sdt` | AKI 组 cube，512×512×64 | stage 2 示例 | `af6d7ec2…` |

两份组织 cube 只用于验证算法链路，不代表任何生物学结论（组别标签未在代码里使用）。
换成自己的数据时：参考与样品必须**同波长、同路由通道、同重频、同计数率**，
并把 `--ch` / `--tau` / `--b` 按自己的采集条件填对。

## 跨平台

- Linux / WSL / Windows 均可；`plot_phasor.py` 按 Windows → macOS → Linux 顺序找 Arial，
  找不到时退回 DejaVu Sans 并打印告警（版面尺寸不变，字宽略有差异）。
- 出图两栏（原始 / 校正）共用同一个 `LogNorm`，色标可直接对读。
- 已实测：Linux + Python 3.12 与 Windows 11 + Python 3.12 均为 15/15 PASS，
  三段数值逐位一致（`p_IRF=+0.638353+0.708662i`，τφ 2995.4 / 3360.2 ps）。

## 引用

若在论文或报告中使用了本工具，请按软件引用（版本号请写实际使用的 tag）：

```bibtex
@software{flim_pirf,
  title   = {flim-pirf: p\_IRF phasor correction for FLIM},
  author  = {dorian98Y},
  year    = {2026},
  version = {1.0.0},
  url     = {https://github.com/dorian98Y/flim-pirf},
  note    = {Apache-2.0}
}
```

GB/T 7714：dorian98Y. flim-pirf: p_IRF 相量矫正工具（版本 1.0.0）[CP/OL]. 2026-11-30
[2026-11-30]. https://github.com/dorian98Y/flim-pirf.

## 许可证

代码 **Apache-2.0**，见 `LICENSE`（含显式专利授权；再分发时保留 `NOTICE`，修改过的文件需标注）。
`data/` 下的实验数据仅授权用于复现本包结果；其他用途请先联系作者。
