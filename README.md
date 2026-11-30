# p_IRF retrieval and image correction

*v1.0.0* · **English** | [繁體中文](README.zh-TW.md) | [简体中文](README.zh-CN.md)

**FLIM phasor correction from a reference dye — no IRF waveform needed.** Solve one complex
instrument phasor `p_IRF` from a reference of known lifetime, then divide it out of every
pixel's phasor. Includes a 15-check verifier, bundled example cubes, and raw-vs-corrected
phasor figures. Python ≥3.9, dependencies: `numpy`, `sdtfile`, `matplotlib`.

Two stages: **stage 1** solves the instrument phasor `p_IRF` from a reference sample of known
lifetime; **stage 2** divides it out of every pixel's phasor to obtain corrected G/S, `τφ`,
and the distance from the universal semicircle `r`.

```
scripts/solve_pirf.py      solve p_IRF  → npz
scripts/apply_pirf.py      read npz, correct each pixel of a cube → npz + summary.csv
scripts/verify_pipeline.py 15 self-checks (synthetic data + identities on the real cubes)
data/nadh_ref.sdt          reference sample: NADH / 500 µm / 800 nm / ch0, md5 4894addb
```

## Requirements

```bash
pip install numpy sdtfile          # verify_pipeline needs only numpy, not scipy
python3 --version                  # 3.9+
```

`sdtfile` reads Becker & Hickl `.sdt` files. If your system `python` and `pip` point to
different interpreters (common with venvs), use `python3 -m pip install sdtfile` or add the
site-packages directory to `PYTHONPATH`.

## Running on Windows

1. Install **Python 3.10+** from <https://www.python.org/downloads/windows/> and tick
   **Add python.exe to PATH** during setup. Do not use the Microsoft Store `python` alias
   (it opens the Store). If Python is installed but still not found, go to Settings → Apps →
   Advanced app settings → App execution aliases and turn off `python.exe` / `python3.exe`.
2. Unzip into an ASCII-only path such as `D:\flim_pirf` (avoid OneDrive-synced folders and
   non-ASCII paths).
3. Double-click **`run_all.bat`**, or right-click `run_all.ps1` → Run with PowerShell:

   ```
   powershell -ExecutionPolicy Bypass -File .\run_all.ps1
   ```

   The first run installs `numpy` and `sdtfile` automatically. Outputs go to `out\`
   (`pirf.npz`, `corrected\`, `verify\`).

Verified on Windows 11 + Python 3.12: all three numeric results are identical to Linux
(`p_IRF=0.638353+0.708662i`, τφ = 2995.4 / 3360.2 ps for the two cubes), 15/15 checks PASS.

> The Windows console uses cp936. The scripts set stdout to `errors='replace'`, so characters
> such as `−` or `ω` cannot raise UnicodeEncodeError, and `run_all.bat` runs `chcp 65001` so
> Chinese text displays correctly.

## Phasor figures (stage 3)

```
python3 scripts/plot_phasor.py --indir out/corrected --out out/figs
```

One two-panel figure per cube: **(a) raw phasor / (b) phasor after p_IRF correction**, as PNG
(300 dpi) plus vector PDF.

- Styling follows the group's existing phasor figures
  (`FLIM_Exports/animal_hist/plot_phasor_density.py`): log density ramp
  white → cyan → deep blue (`#FFFFFF→#D6EFF3→#7FD8E4→#00BCD4→#0E6E86→#1a3a5c`), a grey dashed
  universal semicircle, 2–6 ns labels outside the arc, and a white ring marking the median
  phasor with its lifetime in ps.
- Tang-group spec: single panel 9×9 cm, Arial axis titles 14 pt bold, tick labels 13 pt
  pointing outward, no grid, no overall title; both panels share one colour bar
  (`Photons per bin (log)`, or `Pixels per bin (log)` with `--weight pixels`).
- Both panels share the same axis range (union of the 99.9th percentiles of both data sets,
  rounded to 0.02), so the shift can be read directly.
- Density is a 130×130 2-D histogram; the colour scale vmax is the 99.5th percentile of
  occupied bins.
- **Weighting**: the default is `--weight photons`, weighting each pixel by its total photon
  count (the colour bar is photons per bin); `--weight pixels` weights every pixel equally
  (colour bar = pixel count). The white ring and the ps label are always per-pixel medians and
  do not change with weighting.
- Photon weighting changes the colour-scale magnitude (e.g. kidney vmax goes from 170 px to
  5.3e4 photons); the peak position only moves for samples with many low-photon pixels.

Outputs: `out/figs/<cube>_phasor.png` / `.pdf`.

## Quick start

```bash
# stage 1: solve p_IRF
python3 scripts/solve_pirf.py --ref data/nadh_ref.sdt --ch 0 --tau 0.434 \
        --b auto --bins 64 --out out/pirf.npz

# stage 2: apply to cubes (--cube may be repeated)
python3 scripts/apply_pirf.py --pirf out/pirf.npz \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --out out/corrected --block 0 --b auto --min-photons auto --tau-mode discrete

# self-check
python3 scripts/verify_pipeline.py --ref data/nadh_ref.sdt \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --tau 0.434 --b auto --ch 0 --workdir /tmp/verify
```

With the bundled reference sample the outputs should match these values bit for bit:

```
p_ref  = +0.498374+0.787869i
p_true = +0.963477+0.164626i
p_IRF  = +0.638353+0.708662i   |p|=0.953780   t0=1667.4 ps   t_peak=1759.0 ps
```

## Parameters

### stage 1 `solve_pirf.py`

| Option | Meaning |
|---|---|
| `--ref` | Reference sample `.sdt`. It must be single-exponential with a known τ, acquired at the **same wavelength, routing channel, repetition rate and count rate** as the sample. A multi-exponential reference folds its own heterogeneity into `p_IRF`. |
| `--ch` | Routing channel index (0-based). In the same file, ch0 and ch2 can differ by 270 ps in t0 and 20 % in τ; picking the wrong one means using the wrong IRF. |
| `--tau` | True lifetime of the reference (ns). This is an **input assumption, not a fit**; the code uses it to build `h_k=e^(−kΔT/τ)` and hence `p_true`. |
| `--b` | Background per fine channel (counts/ch), or `auto`. `auto` = mean of the −0.6 ns window before the peak (falls back to −0.3 ns when the sample is short) after clipping at the 99.9th percentile. |
| `--bins` | Number of phasor grid points; must divide the number of fine channels. Omitted = native 4096. Sets `ΔT = n/bins · dt` and `ω = 2π/T`. |
| `--out` | Output npz: `p_irf / p_ref / p_true / y_coarse / meta` (meta holds md5, bins, τ, b, t0, t_peak, ω, T). |

### stage 2 `apply_pirf.py`

| Option | Meaning |
|---|---|
| `--pirf` | The stage 1 npz — the only source of `p_IRF`; it is never re-solved. |
| `--cube` | Image `.sdt`, may be repeated. Must be 3-D `(H,W,bins)`, and its `T` must be within 0.02 ns of the npz `T`. |
| `--block` | Which block to use as the image. In multi-block files usually only block 0 is `(512,512,256)`. |
| `--b` | Background per pixel. `auto` = median of the first 3 bins (a different rule from stage 1's `auto`). |
| `--min-photons` | Mask threshold in photons. `auto` = median photon count over non-zero pixels. |
| `--tau-mode` | `discrete` (default, see below) or `continuous` (continuous formula, matches earlier analyses). |
| `--out` | Output directory: one npz per cube (`G_raw/S_raw/G/S/tau_ph_ps/r/photons/mask/tau_mode`) plus `summary.csv`. |

## The τφ convention

`--tau-mode discrete` (default) builds a τ–angle lookup table from the discrete phasor model
and inverts it by interpolation, so the result is grid-independent (64 vs 256 bins differ by
≤2 ps). The coarser the grid and the shorter the lifetime, the more the continuous formula
`τφ = tan(½·atan2(S, G−0.5))/ω` departs from discrete sampling (21 % low at 0.434 ns with 64
bins, 3.3 % low at 2.9 ns). `--tau-mode continuous` keeps that continuous solution for
compatibility with earlier analyses; `G/S/r/mask` are identical in both modes.

## Acceptance criteria

Whether a solved `p_IRF` can be trusted comes down to three checks:

1. `|p_IRF|` close to 1 — the narrower the IRF, the closer. The bundled reference gives
   `|p|=0.9538`, equivalent Gaussian width `σ_eq=612 ps`.
2. Reference and sample measured under the same conditions: same wavelength, routing channel,
   repetition rate and count rate; the reference must be a single-exponential dye of known
   lifetime. This package's baseline is NADH (500 µM, 800 nm, ch0, τ_ref = 434 ps).
3. Consistency within a group: solve each data set at the same wavelength and channel
   separately; `|p_IRF|` should vary by <2 % and `t0` by <50 ps.

## Usage notes

- One `.sdt` may contain several routing curves; select the one you used with `--ch` (the
  bundled reference data uses ch0).
- Solving the reference and solving samples must use the same `--bins`.
- `t0` is shifted by the peak difference: `t0_data = tpk_data + (t0_std − tpk_std)`, which
  assumes the reference and sample IRFs have the same shape.
- Stage 2 `--b auto` uses the first 3 bins; if there is a scatter tail before the peak, set
  `--b` manually.

## Verification

```bash
python3 scripts/verify_pipeline.py --ref data/nadh_ref.sdt \
        --cube data/kidney-lbtene-fiber-highphoto.sdt \
        --cube data/kidney-aki-lbtene-fiber-highphoto.sdt \
        --tau 0.434 --b auto --ch 0 --workdir /tmp/verify
```

Coverage: `p_IRF` recovery under circular convolution, cross-grid deviation, error handling for
invalid parameters, the identity `p_IRF·p_true=p_ref`, per-pixel division self-consistency, and
mask/geometry agreement.

## Data

`data/` holds three Becker & Hickl `.sdt` files shipped with the package so the baseline values
above can be reproduced bit for bit (33 MB):

| File | Content | Purpose | md5 |
|---|---|---|---|
| `nadh_ref.sdt` | NADH, 500 µM, 800 nm, ch0 | stage 1 reference | `4894addb…` |
| `kidney-lbtene-fiber-highphoto.sdt` | kidney tissue cube, 512×512×64 | stage 2 example | `5640218a…` |
| `kidney-aki-lbtene-fiber-highphoto.sdt` | AKI group cube, 512×512×64 | stage 2 example | `af6d7ec2…` |

The two tissue cubes only exercise the algorithm; they do not support any biological conclusion
(group labels are never used in the code). With your own data, the reference and samples must
share **wavelength, routing channel, repetition rate and count rate**, and `--ch` / `--tau` /
`--b` must match your acquisition settings.

## Cross-platform

- Linux / WSL / Windows all work. `plot_phasor.py` looks for Arial in the order
  Windows → macOS → Linux and falls back to DejaVu Sans with a warning (layout size unchanged,
  glyph widths differ slightly).
- Both panels (raw / corrected) share one `LogNorm`, so colour scales are directly comparable.
- Measured: Linux + Python 3.12 and Windows 11 + Python 3.12 both give 15/15 PASS, with
  identical numbers (`p_IRF=+0.638353+0.708662i`, τφ 2995.4 / 3360.2 ps).

## Citation

If you use this tool in a paper or report, please cite the software (use the tag you actually
ran):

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

GB/T 7714: dorian98Y. flim-pirf: p_IRF phasor correction for FLIM (version 1.0.0) [CP/OL].
2026-11-30 [2026-11-30]. https://github.com/dorian98Y/flim-pirf.

## License

Code is **Apache-2.0**, see `LICENSE` (includes an explicit patent grant; keep `NOTICE` when
redistributing, and mark modified files). The experimental data under `data/` is licensed only
for reproducing the results of this package; contact the author for other uses.
