#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 dorian98Y
"""Stage 1/2 — 从已知寿命的参考样品解出仪器相量 p_IRF。

输入：一个 .sdt（参考样品，单指数、寿命已知）
输出：一个 .npz（p_IRF + 它成立的条件：网格、τ、b、时间原点）

  p_ref  = Σ y_k e^{iωkΔT} / Σ y_k
  p_true = Σ h_k e^{iωkΔT} / Σ h_k,   h_k = e^{-kΔT/τ_ref}
  p_IRF  = p_ref / p_true

契约：--ref/--out/--ch/--tau/--b 全部必填，无默认值；--bins 省略时用文件自身 bin 数。

例：
  python3 solve_pirf.py --ref nadh.sdt --ch 0 --tau 0.434 --b auto --out pirf.npz
  python3 solve_pirf.py --ref nadh.sdt --ch 0 --tau 0.434 --b 8.0 --bins 64 --out pirf.npz
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np


# Windows 控制台（cp936）无法编码 '−'、'ω' 等字符：改成替换而不是抛异常
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(errors='replace')
    except Exception:
        pass


def load_sdt(path, ch):
    import sdtfile
    s = sdtfile.SdtFile(path)
    t = np.asarray(s.times[0], float) * 1e9        # ns, bin 起点
    d = np.asarray(s.data[0], float)
    nch = d.shape[0] if d.ndim >= 2 else 1
    if not 0 <= ch < nch:
        sys.exit(f'--ch {ch} 越界：该文件有 {nch} 个路由通道')
    y = d[ch] if d.ndim >= 2 else d
    return np.asarray(y, float), float(np.median(np.diff(t)))


def estimate_bg(t, y):
    """脉冲前窗的截尾均值；稀疏计数下中位数为 0，不能用。"""
    pk = int(np.argmax(np.convolve(y, np.ones(9) / 9, mode='same')))
    pre = t < (t[pk] - 0.6)
    if pre.sum() < max(3, 0.02 * t.size):
        pre = t < (t[pk] - 0.3)
    v = y[pre]
    return float(np.clip(v, 0, np.percentile(v, 99.9)).mean())


def solve(y_fine, dt, bins, b, tau):
    """核心。bins=None → 用文件原生 bin 数。返回 p_ref/p_true/p_IRF 与网格量。"""
    y_fine = np.asarray(y_fine, float)
    n = y_fine.size
    if bins is None:
        bins = n
    if bins < 2:
        raise ValueError('bins 必须 ≥ 2')
    if n % bins:
        raise ValueError(f'{n} 个细通道不能被 bins={bins} 整除')
    y = np.maximum(y_fine - b, 0.0)
    if y.sum() <= 0:
        raise ValueError('扣背景后总计数为 0：b 太大')
    grp = n // bins
    yc = y.reshape(bins, grp).sum(1)
    dT = grp * dt
    k = np.arange(bins)
    tc = k * dT                                     # bin 起点（与 h 同约定）
    w = 2 * np.pi / (bins * dT)
    e = np.exp(1j * w * tc)
    p_ref = complex((yc * e).sum() / yc.sum())
    h = np.exp(-k * dT / tau)
    p_true = complex((h * e).sum() / h.sum())
    p_irf = p_ref / p_true
    return dict(p_ref=p_ref, p_true=p_true, p_irf=p_irf, y_coarse=yc, bins=bins,
                dT=dT, T=bins * dT, omega=w, t=tc,
                t0=float(np.angle(p_irf) / w), t_peak=float(tc[int(yc.argmax())]))


def main():
    ap = argparse.ArgumentParser(description='解 p_IRF（stage 1）')
    ap.add_argument('--ref', required=True, help='参考样品 .sdt')
    ap.add_argument('--out', required=True, help='输出 .npz')
    ap.add_argument('--ch', required=True, type=int, help='路由通道')
    ap.add_argument('--tau', required=True, type=float, help='参考寿命 ns（单指数）')
    ap.add_argument('--b', required=True, help='"auto" 或 counts/细通道')
    ap.add_argument('--bins', type=int, default=None,
                    help='相量网格；省略则用文件自身的 bin 数')
    a = ap.parse_args()

    if not os.path.exists(a.ref):
        sys.exit(f'找不到 --ref: {a.ref}')
    if a.tau <= 0:
        sys.exit('--tau 必须为正')
    y0, dt = load_sdt(a.ref, a.ch)
    t = np.arange(y0.size) * dt
    b = estimate_bg(t, y0) if a.b == 'auto' else float(a.b)
    if b < 0:
        sys.exit('--b 不能为负')

    try:
        r = solve(y0, dt, a.bins, b, a.tau)
    except ValueError as e:
        sys.exit(str(e))

    print(f'ref  {os.path.basename(a.ref)}  ch{a.ch}  n={y0.size}  dt={dt*1000:.4f} ps  '
          f'Σ={r["y_coarse"].sum():.0f}')
    print(f'grid {r["bins"]} × {r["dT"]*1000:.4f} ps   T={r["T"]:.4f} ns   ω={r["omega"]:.4f} rad/ns')
    print(f'b    {b:.3f}/ch  ({a.b})      τ_ref {a.tau*1000:.1f} ps')
    print(f'p_ref  = {r["p_ref"].real:+.6f}{r["p_ref"].imag:+.6f}i  |p|={abs(r["p_ref"]):.6f}')
    print(f'p_true = {r["p_true"].real:+.6f}{r["p_true"].imag:+.6f}i  |p|={abs(r["p_true"]):.6f}')
    print(f'p_IRF  = {r["p_irf"].real:+.6f}{r["p_irf"].imag:+.6f}i  |p|={abs(r["p_irf"]):.6f}  '
          f'arg={np.degrees(np.angle(r["p_irf"])):+.3f}°  t0={r["t0"]*1000:.1f} ps  '
          f't_peak={r["t_peak"]*1000:.1f} ps')

    with open(a.ref, 'rb') as f:
        md5 = hashlib.md5(f.read()).hexdigest()
    meta = dict(source=os.path.abspath(a.ref), md5=md5, ch=a.ch, bins=r['bins'],
                dt_ps=dt * 1000, dT_ns=r['dT'], T_ns=r['T'], omega=r['omega'],
                tau_ref_ns=a.tau, b_per_fine_ch=b, t_peak_ns=r['t_peak'],
                t0_std_ns=r['t0'], n_counts=float(r['y_coarse'].sum()),
                p_irf=f'{r["p_irf"].real:+.9f}{r["p_irf"].imag:+.9f}i')
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    np.savez_compressed(a.out, p_irf=r['p_irf'], p_ref=r['p_ref'], p_true=r['p_true'],
                        y_coarse=r['y_coarse'], meta=json.dumps(meta, ensure_ascii=False))
    print(f'-> {a.out}')


if __name__ == '__main__':
    main()
