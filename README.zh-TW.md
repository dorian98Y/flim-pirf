# p_IRF 反解與影像校正

*v1.0.0* · [English](README.md) | **繁體中文** | [简体中文](README.zh-CN.md)

**FLIM phasor correction from a reference dye — no IRF waveform needed.** Solve one complex
instrument phasor `p_IRF` from a reference of known lifetime, then divide it out of every
pixel's phasor. Includes a 15-check verifier, bundled example cubes, and raw-vs-corrected
phasor figures. Python ≥3.9, dependencies: `numpy`, `sdtfile`, `matplotlib`.

兩段式：**stage 1** 從已知壽命的參考樣品解出儀器相量 `p_IRF`；**stage 2** 用它把每個像素的相量除掉，得到校正後的 G/S、`τφ`、離弧距離 `r`。

```
scripts/solve_pirf.py      解 p_IRF  → npz
scripts/apply_pirf.py      讀 npz，逐像素校正 cube → npz + summary.csv
scripts/verify_pipeline.py 15 項自檢（合成資料 + 真實 cube 的恆等式）
data/nadh_ref.sdt          參考樣品：NADH / 500 µm / 800 nm / ch0，md5 4894addb
```

## 依賴

```bash
pip install numpy sdtfile          # verify_pipeline 只用 numpy，不需要 scipy
python3 --version                  # 3.9+
```

`sdtfile` 讀 Becker & Hickl `.sdt`。若系統 python 與 `pip` 不是同一個直譯器（常見於 venv），
用 `python3 -m pip install sdtfile` 或把 site-packages 加進 `PYTHONPATH`。


## Windows 上執行

1. 裝 **Python 3.10+**（<https://www.python.org/downloads/windows/>），安裝時勾選 **Add python.exe to PATH**。
   不要用 Microsoft Store 的 `python` 別名（會彈商店）；若已裝卻仍提示找不到，去
   設定 → 應用 → 高階應用設定 → 應用執行別名，把 `python.exe`/`python3.exe` 關掉。
2. 解壓到純英文路徑，例如 `D:\flim_pirf`（避免 OneDrive 同步目錄與中文路徑）。
3. 雙擊 **`run_all.bat`**，或右鍵 `run_all.ps1` → 使用 PowerShell 執行：

   ```
   powershell -ExecutionPolicy Bypass -File .\run_all.ps1
   ```

   首次會自動 `pip install numpy sdtfile`。輸出在 `out\`（`pirf.npz`、`corrected\`、`verify\`）。

已在 Windows 11 + Python 3.12 實測：三段數值與 Linux 完全一致（`p_IRF=0.638353+0.708662i`、
兩個 cube 的 τφ 2995.4 / 3360.2 ps），自檢 15/15 PASS。

> Windows 控制檯是 cp936，指令碼里已把 stdout 設成 `errors='replace'`，不會因為 `−`、`ω` 之類字元報
> UnicodeEncodeError；`run_all.bat` 會 `chcp 65001`，中文顯示正常。


## 相圖輸出（stage 3）

```
python3 scripts/plot_phasor.py --indir out/corrected --out out/figs
```

每個 cube 出一張雙聯圖：**(a) 原始相圖 / (b) p_IRF 修正後相圖**，PNG（300 dpi）+ 向量 PDF。

- 圖元沿用組內既有相量圖（`FLIM_Exports/animal_hist/plot_phasor_density.py`）：
  白→青→深藍的對數密度（`#FFFFFF→#D6EFF3→#7FD8E4→#00BCD4→#0E6E86→#1a3a5c`）、
  灰色虛線通用半圓、沿弧外側的 2–6 ns 標註、白圈標出中位相量並標壽命（ps）。
- 唐組規格：單面板 9×9 cm、Arial 軸標題 14 pt 粗、刻度 13 pt 朝外、無網格、無總標題；兩欄共用一根色條（`Photons per bin (log)`；`--weight pixels` 時為 `Pixels per bin (log)`）。
- 兩欄共用座標範圍（取兩組資料 99.9% 分位的並集，取整到 0.02），可直接對讀位移。
- 密度為 130×130 二維直方圖，色標 vmax 取佔據 bin 的 99.5 分位。
- **加權口徑**：預設 `--weight photons`，每個像素按自身總光子數加權（色條＝該 bin 內的光子數）；
  `--weight pixels` 為每像素等權（色條＝像素數）。白圈與 ps 標籤始終是逐像素中位點，不隨加權改變。
- 光子加權會改變色標幅度（如 kidney 的 vmax 由 170 px 變為 5.3e4 photons），峰位僅在低光子像素多的樣品上移動。

輸出：`out/figs/<cube>_phasor.png` / `.pdf`。

## 快速開始

```bash
# stage 1：解 p_IRF
python3 scripts/solve_pirf.py --ref data/nadh_ref.sdt --ch 0 --tau 0.434 \
        --b auto --bins 64 --out out/pirf.npz

# stage 2：應用到 cube（--cube 可重複）
python3 scripts/apply_pirf.py --pirf out/pirf.npz \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --out out/corrected --block 0 --b auto --min-photons auto --tau-mode discrete

# 自檢
python3 scripts/verify_pipeline.py --ref data/nadh_ref.sdt \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --tau 0.434 --b auto --ch 0 --workdir /tmp/verify
```

本包參考樣品的輸出應當逐位等於：

```
p_ref  = +0.498374+0.787869i
p_true = +0.963477+0.164626i
p_IRF  = +0.638353+0.708662i   |p|=0.953780   t0=1667.4 ps   t_peak=1759.0 ps
```

## 參數

### stage 1 `solve_pirf.py`

| 參數 | 含義 |
|---|---|
| `--ref` | 參考樣品 `.sdt`。要求單指數、τ 已知、與樣品**同波長、同路由通道、同重頻、同計數率**。多指數參考會把自己的異質性扣進 `p_IRF`。 |
| `--ch` | 路由通道序號（0 起）。同一檔案 ch0 與 ch2 的 t0 可差 270 ps、τ 差 20%，選錯等於用錯 IRF。 |
| `--tau` | 參考的真實壽命 (ns)。**輸入假設，不是擬合值**；程式碼用它生成 `h_k=e^(−kΔT/τ)` 得到 `p_true`。 |
| `--b` | 每細通道本底 (counts/ch) 或 `auto`。`auto` = 峰前 −0.6 ns 窗（樣本不足退到 −0.3 ns）內 99.9 分位截尾後的均值。 |
| `--bins` | 相量網格點數，必須整除細通道數。省略 = 原生 4096。決定 `ΔT = n/bins · dt` 與 `ω = 2π/T`。 |
| `--out` | 輸出 npz：`p_irf / p_ref / p_true / y_coarse / meta`（meta 含 md5、bins、τ、b、t0、t_peak、ω、T）。 |

### stage 2 `apply_pirf.py`

| 參數 | 含義 |
|---|---|
| `--pirf` | stage 1 的 npz，`p_IRF` 的唯一來源，不重解。 |
| `--cube` | 影象 `.sdt`，可重複。必須三維 `(H,W,bins)`，且 `T` 與 npz 的 `T` 差 ≤0.02 ns。 |
| `--block` | 用哪個 block 作影象。多 block 檔案裡通常只有 block 0 是 `(512,512,256)`。 |
| `--b` | 每像素本底。`auto` = 前 3 個 bin 的中位數（與 stage 1 的 `auto` 演算法不同）。 |
| `--min-photons` | mask 閾值（光子數）。`auto` = 非零像素光子數的中位數。 |
| `--tau-mode` | `discrete`（預設，見下節）或 `continuous`（連續公式，與早期分析口徑對齊）。 |
| `--out` | 輸出目錄：每 cube 一個 npz（`G_raw/S_raw/G/S/tau_ph_ps/r/photons/mask/tau_mode`）+ `summary.csv`。 |

## τφ 口徑

`--tau-mode discrete`（預設）用離散相量模型建 τ–角度查詢表後插值反演，結果與網格無關
（64 格與 256 格差 ≤2 ps）：格子越粗、壽命越短，連續公式
`τφ = tan(½·atan2(S, G−0.5))/ω` 與離散取樣越不閉合（0.434 ns 時 64 格偏低 21%，2.9 ns 偏低 3.3%）。
`--tau-mode continuous` 保留該連續解，用於與早期分析口徑對齊；`G/S/r/mask` 兩種口徑完全相同。

## 判據

反解出來的 `p_IRF` 能不能採信，看三條：

1. `|p_IRF|` 接近 1。IRF 越窄越接近；本包參考 `|p|=0.9538`，等效高斯寬度 `σ_eq=612 ps`。
2. 參考與樣品條件一致：同波長、同路由通道、同重頻、同計數率；參考樣品取單指數、壽命已知的染料，
   本包基準為 NADH（500 µM，800 nm，ch0，τ_ref = 434 ps）。
3. 同組一致性：同波長、同通道的多組資料各自反解，`|p_IRF|` 跨度應 <2%、`t0` 跨度 <50 ps。

## 使用注意

- 一個 `.sdt` 裡可能存多條路由曲線，按 `--ch` 指定所用的那條（本包參考資料用 ch0）。
- 解參考與解樣品必須同 `--bins`。
- `t0` 按峰位差平移：`t0_data = tpk_data + (t0_std − tpk_std)`，要求參考與樣品的 IRF 同形。
- stage 2 的 `--b auto` 用前 3 個 bin；峰前有散射拖尾時改用手動 `--b`。

## 驗證

```bash
python3 scripts/verify_pipeline.py --ref data/nadh_ref.sdt \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --tau 0.434 --b auto --ch 0 --workdir /tmp/verify
```

覆蓋：圓周卷積下 `p_IRF` 還原、跨網格偏差、非法參數報錯、`p_IRF·p_true=p_ref` 恆等式、逐像素除法自洽、mask 與幾何量一致。

## 資料

`data/` 裡是三個 Becker & Hickl `.sdt`，隨包提供以便逐位復現上面的基準值（33 MB）：

| 檔案 | 內容 | 用途 | md5 |
|---|---|---|---|
| `nadh_ref.sdt` | NADH，500 µM，800 nm，ch0 | stage 1 參考樣品 | `4894addb…` |
| `kidney-lbtene-fiber-highphoto.sdt` | 腎組織 cube，512×512×64 | stage 2 示例 | `5640218a…` |
| `kidney-aki-lbtene-fiber-highphoto.sdt` | AKI 組 cube，512×512×64 | stage 2 示例 | `af6d7ec2…` |

兩份組織 cube 只用於驗證演算法鏈路，不代表任何生物學結論（組別標籤未在程式碼裡使用）。
換成自己的資料時：參考與樣品必須**同波長、同路由通道、同重頻、同計數率**，
並把 `--ch` / `--tau` / `--b` 按自己的採集條件填對。

## 跨平台

- Linux / WSL / Windows 均可；`plot_phasor.py` 按 Windows → macOS → Linux 順序找 Arial，
  找不到時退回 DejaVu Sans 並列印告警（版面尺寸不變，字寬略有差異）。
- 出圖兩欄（原始 / 校正）共用同一個 `LogNorm`，色標可直接對讀。
- 已實測：Linux + Python 3.12 與 Windows 11 + Python 3.12 均為 15/15 PASS，
  三段數值逐位一致（`p_IRF=+0.638353+0.708662i`，τφ 2995.4 / 3360.2 ps）。

## 引用

若在論文或報告中使用了本工具，請按軟體引用（版本號請寫實際使用的 tag）：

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

GB/T 7714：dorian98Y. flim-pirf: p_IRF 相量校正工具（版本 1.0.0）[CP/OL]. 2026-11-30
[2026-11-30]. https://github.com/dorian98Y/flim-pirf.

## 授權

程式碼 **Apache-2.0**，見 `LICENSE`（含顯式專利授權；再分發時保留 `NOTICE`，修改過的檔案需標註）。
`data/` 下的實驗資料僅授權用於重現本包結果；其他用途請先聯絡作者。
