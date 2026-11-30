#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 dorian98Y
"""Stage 2/2 — 用 p_IRF 对 cube 做逐像素相量校正。

输入：solve_pirf.py 产出的 .npz + 一个或多个 cube .sdt
输出：每个 cube 一个 .npz（G/S/τ/r/mask）+ 一个 summary.csv

契约：所有可变量都必须显式给出，没有默认值；几何量（bin 数、dt、T、block 形状）
      一律从文件读。时间原点按峰位差平移：
        t0,data = t_peak,data + (t0,std − t_peak,std)
      p_IRF,data = |p_IRF| · exp(i·ω·t0,data)

例：
  python3 apply_pirf.py --pirf pirf.npz --cube a.sdt --cube b.sdt \
      --out corrected --block 0 --b auto --min-photons auto
"""
import argparse
import csv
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


def load_cube(path, block):
    import sdtfile
    s = sdtfile.SdtFile(path)
    shapes = [np.shape(b) for b in s.data]
    d = np.asarray(s.data[block], float)
    if d.ndim != 3:
        sys.exit(f'block {block} 形状 {d.shape} 不是 (H, W, bins)；可选：{shapes}')
    t = np.asarray(s.times[0], float) * 1e9
    return d, t


def tau_lut(dT, w, lo=0.02, hi=20.0, n=4000):
    """离散指数相量的 τ–角度查找表。

    角度取「相对半圆中心 (0.5,0) 的角」，与 apply_pirf 原有的
    τφ = tan(½·atan2(S, G−0.5))/ω 同一定义；换成离散模型后即为
    τφ 在粗网格上的正确反演（单指数点与公式完全对应，离弧点按同一角度规则）。
    """
    taus = np.logspace(np.log10(lo), np.log10(hi), n)
    r = np.exp(-dT / taus)
    p = (1 - r) / (1 - r * np.exp(1j * w * dT))
    return taus, np.arctan2(p.imag, p.real - 0.5)


def main():
    ap = argparse.ArgumentParser(description='应用 p_IRF（stage 2）')
    ap.add_argument('--pirf', required=True, help='solve_pirf.py 的 npz')
    ap.add_argument('--cube', required=True, action='append', help='可重复')
    ap.add_argument('--out', required=True, help='输出目录')
    ap.add_argument('--block', required=True, type=int, help='cube 的图像 block 序号')
    ap.add_argument('--b', required=True, help='"auto" 或 counts/细通道')
    ap.add_argument('--min-photons', required=True,
                    help='"auto" 或整数（mask 阈值，光子数）')
    ap.add_argument('--tau-mode', choices=('discrete', 'continuous'), default='discrete',
                    help='τφ 还原方式。discrete（默认）= 在离散相量模型下反演，与网格无关；'
                         'continuous = 旧的 tan(½atan2(S,G−0.5))/ω，粗网格下对短寿命偏低')
    a = ap.parse_args()

    z = np.load(a.pirf, allow_pickle=False)
    meta = json.loads(str(z['meta']))
    p_irf = complex(z['p_irf'])
    w_ref = float(meta['omega'])
    T_ref = float(meta['T_ns'])
    t0_std = float(meta['t0_std_ns'])
    tpk_std = float(meta['t_peak_ns'])
    print(f"p_IRF = {p_irf.real:+.6f}{p_irf.imag:+.6f}i  |p|={abs(p_irf):.6f}  "
          f"arg={np.degrees(np.angle(p_irf)):+.3f}°  t0_std={t0_std*1000:.1f} ps")
    print(f"来源 {os.path.basename(meta['source'])}  md5={meta['md5'][:8]}  "
          f"grid={meta['bins']}  τ={meta['tau_ref_ns']*1000:.1f} ps  b={meta['b_per_fine_ch']:.2f}")

    os.makedirs(a.out, exist_ok=True)
    rows = []
    for path in a.cube:
        if not os.path.exists(path):
            sys.exit(f'找不到 --cube: {path}')
        d, t = load_cube(path, a.block)
        nb = d.shape[-1]
        dt = float(np.median(np.diff(t)))
        T = nb * dt
        if abs(T - T_ref) > 0.02:
            sys.exit(f'{os.path.basename(path)}: T={T:.4f} ns 与 p_IRF 的 {T_ref:.4f} ns 不符')
        w = 2 * np.pi / T

        tot = d.sum((0, 1))
        tpk = float(t[int(tot.argmax())])
        t0_data = tpk + (t0_std - tpk_std)
        p_irf_data = abs(p_irf) * np.exp(1j * w * t0_data)

        q = d.sum(2)
        thr = np.median(q[q > 0]) if a.min_photons == 'auto' else float(a.min_photons)
        mask = q >= thr
        y = d[mask].astype(float)
        b = float(np.median(y[:, :3])) if a.b == 'auto' else float(a.b)
        y = y - b
        k = np.arange(nb)
        ph = np.exp(1j * w * k * dt)
        pm = (y * ph).sum(1) / y.sum(1)
        pc = pm / p_irf_data

        taus_lut, phi_lut = tau_lut(dt, w)

        def stats(p, mode):
            r = np.abs(p - 0.5)
            if mode == 'continuous':
                tau = np.tan(0.5 * np.arctan2(p.imag, p.real - 0.5)) / w
            else:
                tau = np.interp(np.arctan2(p.imag, p.real - 0.5), phi_lut, taus_lut)
            return r, tau

        r_raw, tau_raw = stats(pm, a.tau_mode)
        r, tau = stats(pc, a.tau_mode)
        print(f"\n{os.path.basename(path)}  {d.shape}  dt={dt*1000:.3f} ps  T={T:.4f} ns  "
              f"b={b:.2f}  t_peak={tpk*1000:.0f} ps  t0_data={t0_data*1000:.0f} ps  "
              f"mask={mask.sum()} px (≥{thr:.0f})")
        print(f"   raw       r={np.median(r_raw):.4f}  arc外={100*np.mean(r_raw>0.5):5.1f}%  "
              f"τφ={np.median(tau_raw)*1000:7.1f} ps")
        print(f"   corrected r={np.median(r):.4f}  arc外={100*np.mean(r>0.5):5.1f}%  "
              f"τφ={np.median(tau)*1000:7.1f} ps")

        H, W = d.shape[:2]

        def put(v):
            m = np.full(H * W, np.nan, dtype=np.float32)
            m[mask.ravel()] = v.astype(np.float32)
            return m.reshape(H, W)

        stem = os.path.splitext(os.path.basename(path))[0]
        fout = os.path.join(a.out, f'{stem}_pirf.npz')
        np.savez_compressed(fout, G_raw=put(pm.real), S_raw=put(pm.imag),
                            G=put(pc.real), S=put(pc.imag),
                            tau_ph_ps=put(tau * 1000), r=put(r),
                            photons=put(q[mask]), mask=mask,
                            p_irf=p_irf_data, t0_data_ps=t0_data * 1000,
                            omega=w, bins=nb, dt_ps=dt * 1000,
                            threshold=thr, b=b, tau_mode=a.tau_mode)
        print(f"   -> {fout}")
        rows.append(dict(file=os.path.basename(path), block=a.block, shape=str(d.shape),
                         dt_ps=round(dt * 1000, 4), bins=nb, t_peak_ps=round(tpk * 1000, 1),
                         t0_data_ps=round(t0_data * 1000, 1), b=round(b, 3),
                         mask_px=int(mask.sum()), threshold=round(float(thr), 1),
                         r_raw=round(float(np.median(r_raw)), 4),
                         r_corr=round(float(np.median(r)), 4),
                         arc_out_raw_pct=round(100 * float(np.mean(r_raw > 0.5)), 2),
                         arc_out_corr_pct=round(100 * float(np.mean(r > 0.5)), 2),
                         tau_raw_ps=round(float(np.median(tau_raw)) * 1000, 1),
                         tau_corr_ps=round(float(np.median(tau)) * 1000, 1),
                         tau_mode=a.tau_mode,
                         p_irf=f'{p_irf_data.real:+.6f}{p_irf_data.imag:+.6f}i'))

    csv_path = os.path.join(a.out, 'summary.csv')
    with open(csv_path, 'w', newline='') as f:
        rw = csv.DictWriter(f, fieldnames=list(rows[0]))
        rw.writeheader()
        rw.writerows(rows)
    print(f'\n-> {csv_path}')


if __name__ == '__main__':
    main()
