#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 dorian98Y
"""相图输出（stage 3）：原始 vs p_IRF 修正后

图元与配色沿用组里既有的相量密度图（FLIM_Exports/animal_hist/plot_phasor_density.py）：
白→青→深蓝的对数密度、灰色虚线通用半圆、沿弧的 τ 标注、白圈标出中位相量点。
唐组规格：单面板 9×9 cm、Arial 轴标题 14 pt 粗、刻度 13 pt 朝外、无网格无总标题。

用法
  python3 plot_phasor.py --indir out/corrected --out out/figs
  python3 plot_phasor.py --npz a_pirf.npz --npz b_pirf.npz --out figs

输入是 apply_pirf.py 产出的 *_pirf.npz（含每像素 G_raw/S_raw/G/S）。
输出每个 npz 一张双联图：<stem>_phasor.png (300 dpi) + .pdf (矢量)。
"""
import argparse
import glob
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.ticker import FixedLocator, AutoMinorLocator

CM = 1 / 2.54

# 蓝色系密度色标（与既有相量图同一组 hex）
CMAP = LinearSegmentedColormap.from_list(
    'tang_density', ['#FFFFFF', '#D6EFF3', '#7FD8E4', '#00BCD4', '#0E6E86', '#1a3a5c'], N=256)
NB = 130                       # 二维直方图格数

# 版面（cm）：两个 9×9 面板 + 共用色条
PW = PH = 9.0
LEFT, GAP, CBGAP, CBW, RIGHT = 2.15, 1.55, 0.90, 0.32, 2.45
BOT, TOP = 1.75, 1.55
FIG_W = LEFT + 2 * PW + GAP + CBGAP + CBW + RIGHT
FIG_H = BOT + PH + TOP


ARIAL_CANDIDATES = (
    # Windows（含 WSL 下访问 C: 盘）
    '/mnt/c/Windows/Fonts/arial.ttf', '/mnt/c/Windows/Fonts/arialbd.ttf',
    'C:/Windows/Fonts/arial.ttf', 'C:/Windows/Fonts/arialbd.ttf',
    # macOS
    '/Library/Fonts/Arial.ttf', '/System/Library/Fonts/Supplemental/Arial.ttf',
    # Linux（Wine / 手动安装 / Liberation Sans 为 Arial 度量兼容替身）
    os.path.expanduser('~/.fonts/arial.ttf'),
    '/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf',
    '/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf',
)


def setup_style():
    """加载 Arial；找不到就退回 DejaVu Sans 并明确告警，不静默换字体。"""
    for f in ARIAL_CANDIDATES:
        if os.path.exists(f):
            fm.fontManager.addfont(f)
    names = {f.name for f in fm.fontManager.ttflist}
    if 'Arial' not in names:
        print('  [warn] 未找到 Arial，图中文字用 DejaVu Sans（版面尺寸不变，字宽略有差异）')
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
        'mathtext.default': 'regular',
        'axes.labelsize': 14, 'axes.labelweight': 'bold',
        'xtick.labelsize': 13, 'ytick.labelsize': 13,
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'xtick.top': False, 'ytick.right': False,
        'xtick.major.size': 4, 'ytick.major.size': 4,
        'xtick.minor.size': 2.5, 'ytick.minor.size': 2.5,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
    })


def layer(fig, x_cm, y_cm, w_cm=PW, h_cm=PH):
    W, H = fig.get_size_inches() / CM
    return fig.add_axes([x_cm / W, y_cm / H, w_cm / W, h_cm / H])


def auto_range(a, lo_q=0.1, hi_q=99.9, pad=0.012):
    lo, hi = np.percentile(a, lo_q), np.percentile(a, hi_q)
    return lo - pad * (hi - lo) - 0.008, hi + pad * (hi - lo) + 0.008


def limits(Gr, Sr, Gc, Sc):
    """两栏共用范围：覆盖两组数据的 99.9%，再取整到 0.02。"""
    g0 = min(auto_range(Gr)[0], auto_range(Gc)[0])
    g1 = max(auto_range(Gr)[1], auto_range(Gc)[1])
    s0 = min(auto_range(Sr)[0], auto_range(Sc)[0])
    s1 = max(auto_range(Sr)[1], auto_range(Sc)[1])
    g0, g1 = np.floor(g0 * 50) / 50, np.ceil(g1 * 50) / 50
    s0, s1 = np.floor(s0 * 50) / 50, np.ceil(s1 * 50) / 50
    return (g0, g1), (s0, s1)


def tau_xy(tau, omega):
    """单指数寿命在 (G,S) 上的位置。"""
    wt = omega * tau
    return 1 / (1 + wt ** 2), wt / (1 + wt ** 2)


def draw(ax, G, S, xl, yl, norm, omega, mark=None, W=None):
    """在 ax 上画密度相图。norm 由调用方建好、两栏共用（否则两栏色标不可比）。"""
    if W is None:
        H, xe, ye = np.histogram2d(G, S, bins=[NB, NB], range=[list(xl), list(yl)])
    else:
        H, xe, ye = np.histogram2d(G, S, bins=[NB, NB], range=[list(xl), list(yl)],
                                   weights=W)
    pc = ax.pcolormesh(xe, ye, np.ma.masked_where(H <= 0, H).T, cmap=CMAP,
                       norm=norm, shading='auto',
                       rasterized=True, zorder=2)

    th = np.linspace(0, np.pi, 900)
    gc, sc = 0.5 + 0.5 * np.cos(th), 0.5 * np.sin(th)
    vis = (gc >= xl[0]) & (gc <= xl[1]) & (sc >= yl[0]) & (sc <= yl[1])
    ax.plot(gc[vis], sc[vis], '--', color='#555555', lw=1.0, dashes=(5, 4), zorder=4)

    for tau in (1, 2, 3, 4, 5, 6):
        gg, ss = tau_xy(tau, omega)
        vx, vy = gg - 0.5, ss                       # 由圆心指向弧上该点
        n = float(np.hypot(vx, vy)) or 1.0
        lx, ly = 0.5 + 0.545 * vx / n, 0.545 * vy / n    # 落在弧外侧，避开压在弧上的云
        if xl[0] + 0.015 < lx < xl[1] - 0.045 and yl[0] + 0.02 < ly < yl[1] - 0.02:
            ax.text(lx, ly, f'{tau} ns', fontsize=13, color='#333333',
                    ha='center', va='bottom', zorder=7)

    if mark is not None:
        mG, mS, tau_ps = mark
        ax.plot(mG, mS, marker='o', markersize=9, markerfacecolor='none',
                markeredgecolor='white', markeredgewidth=1.4, zorder=6)
        if np.isfinite(tau_ps):
            ax.annotate(f'{tau_ps:.0f} ps', (mG, mS), xytext=(9, -18),
                        textcoords='offset points', fontsize=13, color='white', zorder=6,
                        bbox=dict(facecolor='#1a3a5c', edgecolor='none', alpha=0.85, pad=1.6))

    ax.set_xlim(*xl)
    ax.set_ylim(*yl)
    xmaj = [round(v, 1) for v in np.arange(np.ceil(xl[0] * 10) / 10, xl[1], 0.1)
            if xl[0] + 0.03 < v < xl[1] - 0.03]
    ax.xaxis.set_major_locator(FixedLocator(xmaj))
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ymaj = [round(v, 2) for v in np.arange(np.ceil(yl[0] * 20) / 20, yl[1], 0.05)
            if yl[0] + 0.015 < v < yl[1] - 0.015]
    ax.yaxis.set_major_locator(FixedLocator(ymaj))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(axis='both', which='major', direction='out', length=4, width=0.6, pad=4)
    ax.tick_params(axis='both', which='minor', direction='out', length=2.5, width=0.5)
    return pc, norm.vmax


def make_figure(npz_path, out_dir, weight='photons'):
    z = np.load(npz_path)
    omega = float(z['omega'])
    m_r = np.isfinite(z['G_raw']) & np.isfinite(z['S_raw'])
    m_c = np.isfinite(z['G']) & np.isfinite(z['S'])
    Gr, Sr = z['G_raw'][m_r], z['S_raw'][m_r]
    Gc, Sc = z['G'][m_c], z['S'][m_c]
    Wr = z['photons'][m_r] if weight == 'photons' else None
    Wc = z['photons'][m_c] if weight == 'photons' else None

    xl, yl = limits(Gr, Sr, Gc, Sc)
    print(f'  范围 G {xl[0]:+.2f}…{xl[1]:+.2f}   S {yl[0]:.2f}…{yl[1]:.2f}')
    for nm, a, lim in (('G_raw', Gr, xl), ('S_raw', Sr, yl), ('G', Gc, xl), ('S', Sc, yl)):
        out = float(np.mean((a < lim[0]) | (a > lim[1])))
        print(f'  {nm:6s} 出框 {100*out:.3f}%')

    if Wr is None:
        Hr, _, _ = np.histogram2d(Gr, Sr, bins=[NB, NB], range=[list(xl), list(yl)])
        Hc, _, _ = np.histogram2d(Gc, Sc, bins=[NB, NB], range=[list(xl), list(yl)])
    else:
        Hr, _, _ = np.histogram2d(Gr, Sr, bins=[NB, NB], range=[list(xl), list(yl)],
                                  weights=Wr)
        Hc, _, _ = np.histogram2d(Gc, Sc, bins=[NB, NB], range=[list(xl), list(yl)],
                                  weights=Wc)
    vmax = float(max(np.percentile(Hr[Hr > 0], 99.5), np.percentile(Hc[Hc > 0], 99.5)))
    norm = LogNorm(vmin=1, vmax=vmax)          # 两栏共用，色标才可对读

    taus = z['tau_ph_ps'][m_c]
    mark_c = (float(np.median(Gc)), float(np.median(Sc)), float(np.median(taus)))
    mark_r = (float(np.median(Gr)), float(np.median(Sr)), float('nan'))

    fig = plt.figure(figsize=(FIG_W * CM, FIG_H * CM), facecolor='white')
    ax1 = layer(fig, LEFT, BOT)
    ax2 = layer(fig, LEFT + PW + GAP, BOT)
    cax = fig.add_axes([(LEFT + 2 * PW + GAP + CBGAP) / FIG_W, BOT / FIG_H,
                        CBW / FIG_W, PH / FIG_H])

    pc, _ = draw(ax1, Gr, Sr, xl, yl, norm, omega, mark_r, Wr)
    draw(ax2, Gc, Sc, xl, yl, norm, omega, mark_c, Wc)

    ax1.set_xlabel('G')
    ax1.set_ylabel('S')
    ax2.set_xlabel('G')

    for ax, lab in ((ax1, '(a)  Raw'), (ax2, '(b)  p$_{IRF}$ corrected')):
        ax.text(0.0, 1.035, lab, transform=ax.transAxes, fontsize=14, fontweight='bold',
                ha='left', va='bottom')

    cb = fig.colorbar(pc, cax=cax)
    cb.set_label('Photons per bin (log)' if weight == 'photons' else 'Pixels per bin (log)',
                 fontsize=14, fontweight='bold')
    cb.ax.tick_params(labelsize=13, direction='out', length=3, width=0.6, pad=3)
    cb.outline.set_linewidth(0.6)

    stem = os.path.splitext(os.path.basename(npz_path))[0]
    if stem.endswith('_pirf'):
        stem = stem[:-5]
    os.makedirs(out_dir, exist_ok=True)
    png = os.path.join(out_dir, f'{stem}_phasor.png')
    pdf = os.path.join(out_dir, f'{stem}_phasor.pdf')
    fig.savefig(png, dpi=300, facecolor='white', edgecolor='none')
    fig.savefig(pdf, facecolor='white', edgecolor='none')
    plt.close(fig)
    print(f'  -> {png}\n  -> {pdf}   (vmax={pc.norm.vmax:.0f})')
    return png


def main():
    ap = argparse.ArgumentParser(description='相图：原始 vs p_IRF 修正后（蓝色密度，组内风格）')
    ap.add_argument('--npz', action='append', default=[], help='apply_pirf 的输出 npz，可重复')
    ap.add_argument('--indir', help='在该目录下找 *_pirf.npz')
    ap.add_argument('--out', default='figs', help='输出目录（默认 figs）')
    ap.add_argument('--weight', choices=('pixels', 'photons'), default='photons',
                    help='密度加权：pixels=每像素等权（旧口径），photons=按该像素总光子数加权（默认）')
    a = ap.parse_args()

    files = list(a.npz)
    if a.indir:
        files += sorted(glob.glob(os.path.join(a.indir, '*_pirf.npz')))
    if not files:
        sys.exit('没有输入：给 --npz 或 --indir（需先跑 apply_pirf.py）')

    setup_style()
    for f in files:
        if not os.path.exists(f):
            sys.exit(f'找不到 {f}')
        print(os.path.basename(f))
        make_figure(f, a.out, a.weight)
    print(f'\n{len(files)} 张相图 -> {a.out}')


if __name__ == '__main__':
    main()
