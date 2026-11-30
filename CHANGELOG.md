# 本次整理相对上一版内部脚本（FLIM_nadh/pipeline）的改动

1. apply_pirf.py 新增 `--tau-mode {discrete,continuous}`，默认 `discrete`。
   - 原公式 τφ = tan(½·atan2(S,G−0.5))/ω 是连续相量解，与 solve_pirf 用的离散 p_true 不闭合。
   - 改为离散 τ–角度查找表插值；64 格与 256 格结果一致到 ≤2 ps。
   - 影响：2.9 ns 样品 +3.3%（2898.8 → 2995.4 ps）；0.434 ns +21%（343 → 434 ps）。
   - G/S/r/mask 不受影响；`--tau-mode continuous` 可完全复现旧结果。
2. 输出的 npz 与 summary.csv 增加 `tau_mode` 字段，便于区分两套口径。
3. 附带 data/nadh_ref.sdt（500 µm / 800 nm / ch0，md5 4894addb…），与 PIRF 工程里的参考文件同一份。
4. 其余逻辑（读文件、时间原点平移、mask、b、CSV 字段）与原版一致，未改动。

5. Windows 兼容性修复
   - verify_pipeline.py 的 `run()` 不再用 `text=True` 让 subprocess 猜编码（cp936 控制台解 UTF-8 输出会
     抛 UnicodeDecodeError，stderr 变 None，后续拼接触发 TypeError）。改为读字节后按
     UTF-8 → 本地编码 → replace 的顺序解码。
   - 三个脚本启动时把 stdout/stderr 设 `errors='replace'`，cp936 无法编码 '−'/'ω' 时不再中断。
6. 新增 run_all.bat / run_all.ps1：自动找 `py -3` 或 `python`，缺 numpy/sdtfile 时自动 pip 安装，
   跑完 solve → apply → verify。

7. 新增 scripts/plot_phasor.py（stage 3）：每个 cube 出「原始 / p_IRF 修正」双联相图，
   图元与配色沿用组内既有相量密度图（白→青→深蓝对数密度、灰色虚线半圆、2–6 ns 标注、白圈标中位），
   唐组规格 9×9 cm/面板，PNG 300 dpi + 矢量 PDF。
   run_all.{sh,bat,ps1} 已接成第 3 步；requirements.txt 增加 matplotlib。
8. plot_phasor.py 增加 `--weight {pixels,photons}`（默认 photons）：密度按像素总光子数加权，
   色条改为 `Photons per bin (log)`；`--weight pixels` 复现旧的像素计数口径。
