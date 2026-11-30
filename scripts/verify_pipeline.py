#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 dorian98Y
"""验证 solve_pirf / apply_pirf 的契约与数值（可独立跑，不需要改动被测代码）。

四类检查
  A 合成自检      已知 IRF + 已知 τ，看 p_IRF 能否被还原（无文件依赖）
  B 参考数值      真实 NADH 上解出的 p_IRF 是否等于已核对的数
  C 应用数值      两个 cube 的校正后 r/弧外/τφ 是否等于已核对的数
  D 契约负测试    缺参数 / 非法 bins / 负 τ 必须非零退出，且不能静默用默认值

用法：
  python3 verify_pipeline.py --ref ../data/nadh_ref.sdt \
      --cube ../data/kidney-lbtene-fiber-highphoto.sdt \
      --cube ../data/kidney-aki-lbtene-fiber-highphoto.sdt \
      --tau 0.434 --b auto --ch 0 --workdir /tmp/verify_pirf
"""
import argparse
import csv
import hashlib
import locale
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from solve_pirf import solve                      # noqa: E402

PY = sys.executable
SOLVE = os.path.join(HERE, 'solve_pirf.py')
APPLY = os.path.join(HERE, 'apply_pirf.py')

# 已核对过的基准（来自 2026-11-12 的 PDF 复现与两路交叉验证）
MD5_NADH = '4894addb6f198e867c6ab1880ffc612e'
EXPECT_PIRF_64 = complex(0.667310, 0.711016)      # --bins 64 --b 8.0 --tau 0.472
EXPECT_PIRF_434 = complex(0.638353, 0.708662)     # --bins 64 --b 3.78 --tau 0.434
EXPECT_APPLY = {'kidney-lbtene-fiber-highphoto.sdt': (0.4266, 5.3, 2995),
                'kidney-aki-lbtene-fiber-highphoto.sdt': (0.4557, 15.8, 3360)}
# τφ 基准为 apply_pirf.py 默认 --tau-mode discrete 的值（离散反演）；
# 旧口径 continuous 对应 2899 / 3264 ps，r 与 arc% 两种口径相同。

results = []


# Windows 控制台（cp936）无法编码 '−'、'ω' 等字符：改成替换而不是抛异常
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(errors='replace')
    except Exception:
        pass


def check(name, fn, tol=''):
    try:
        detail = fn() or ''
        results.append((name, True, detail))
        print(f'  PASS  {name}  {detail}  {tol}')
    except AssertionError as e:
        results.append((name, False, str(e)))
        print(f'  FAIL  {name}  {e}')
    except Exception as e:                          # noqa: BLE001
        results.append((name, False, f'{type(e).__name__}: {e}'))
        print(f'  ERROR {name}  {type(e).__name__}: {e}')


def run(script, *args):
    """跑子脚本并按控制台当前编码解码。

    Windows 上不能用 text=True 让 subprocess 自己挑编码：父进程在 cp936 控制台里
    解 UTF-8 子进程输出会抛 UnicodeDecodeError，stderr 变成 None，后面的字符串
    拼接就报 TypeError。这里统一读字节、用本地编码 decoded(errors='replace')。
    """
    p = subprocess.run([PY, script, *args], capture_output=True)

    def dec(b):
        # 子进程可能被 PYTHONIOENCODING 强制 UTF-8，也可能按控制台用 cp936；
        # 先试 UTF-8，再退回本地编码，最后才 replace。
        for enc in ('utf-8', locale.getpreferredencoding(False) or '', 'gbk'):
            if not enc:
                continue
            try:
                return b.decode(enc)
            except UnicodeDecodeError:
                continue
        return b.decode('utf-8', 'replace')

    return subprocess.CompletedProcess(p.args, p.returncode,
                                       dec(p.stdout), dec(p.stderr))


def parse_pirf(stdout):
    m = re.search(r'p_IRF\s*=\s*([+-][\d.]+)([+-][\d.]+)i', stdout)
    if not m:
        raise AssertionError(f'stdout 里没有 p_IRF：{stdout[-300:]}')
    return complex(float(m.group(1)), float(m.group(2)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True)
    ap.add_argument('--cube', action='append', required=True)
    ap.add_argument('--tau', type=float, required=True)
    ap.add_argument('--b', required=True)
    ap.add_argument('--ch', type=int, required=True)
    ap.add_argument('--workdir', default=None)
    a = ap.parse_args()

    wd = a.workdir or tempfile.mkdtemp(prefix='verify_pirf_')
    os.makedirs(wd, exist_ok=True)
    print(f'workdir {wd}\n')

    # ---------- A 合成自检 ----------
    print('A 合成自检（已知 IRF，64 格）')
    tau_true = 2.0

    def circconv(a, b):
        return np.real(np.fft.ifft(np.fft.fft(a) * np.fft.fft(b)))

    def phasor_of(arr, dT):
        kk = np.arange(arr.size)
        w = 2 * np.pi / (arr.size * dT)
        return complex((arr * np.exp(1j * w * kk * dT)).sum() / arr.sum())

    def a1a():
        """代数自检：同一网格上的圆周卷积，p_IRF 必须被精确还原。"""
        nb, dT = 64, 0.1954436
        kk = np.arange(nb)
        g = np.exp(-0.5 * ((kk - 10) / 0.7) ** 2)
        y = circconv(g, np.exp(-kk * dT / tau_true))
        r = solve(y, dT, nb, 0.0, tau_true)
        d = abs(r['p_irf'] - phasor_of(g, dT))
        assert d < 1e-9, f'|Δp|={d:.2e} 超过 1e-9'
        return f'|Δp|={d:.2e}'
    check('A1a p_IRF 还原（64 格圆周卷积）', a1a, 'tol 1e-9')

    def a1b():
        """物理自检：4096 细通道圆周卷积，同网格还原。"""
        n, dt = 4096, 0.0030538
        t = np.arange(n) * dt
        irf = np.exp(-0.5 * ((t - 2.0) / 0.12) ** 2)
        y = circconv(irf, np.exp(-t / tau_true))
        r = solve(y, dt, n, 0.0, tau_true)
        d = abs(r['p_irf'] - phasor_of(irf, dt))
        assert d < 1e-9, f'|Δp|={d:.2e} 超过 1e-9'
        return f'|Δp|={d:.2e}'
    check('A1b p_IRF 还原（4096 细通道）', a1b, 'tol 1e-9')

    def a1c():
        """跨网格偏差：4096 细通道数据压到 64 格解，量化并给出上界。"""
        n, dt = 4096, 0.0030538
        t = np.arange(n) * dt
        irf = np.exp(-0.5 * ((t - 2.0) / 0.12) ** 2)
        y = circconv(irf, np.exp(-t / tau_true))
        r = solve(y, dt, 64, 0.0, tau_true)
        g64 = irf.reshape(64, n // 64).sum(1)
        d = abs(r['p_irf'] - phasor_of(g64, dt * (n // 64)))
        assert d < 8e-2, f'|Δp|={d:.2e} 超过 8e-2（跨网格偏差比预期大）'
        return f'|Δp|={d:.2e}（粗格化固有偏差）'
    check('A1c 跨网格偏差在界内', a1c, 'tol <8e-2')

    def demo():
        kk = np.arange(64)
        dT = 0.1954436
        g = np.exp(-0.5 * ((kk - 10) / 0.7) ** 2)
        return circconv(g, np.exp(-kk * dT / tau_true)), dT

    def a2():
        y, dT = demo()
        try:
            solve(y, dT, 63, 0.0, tau_true)
        except ValueError as e:
            assert '整除' in str(e), f'错误信息不对：{e}'
            return '非法 bins 抛 ValueError'
        raise AssertionError('非法 bins 没有报错')
    check('A2 非法 bins 拒绝', a2)

    def a3():
        y, dT = demo()
        try:
            solve(y, dT, 64, 1e9, tau_true)
        except ValueError as e:
            assert 'b 太大' in str(e), f'错误信息不对：{e}'
            return 'b 过大被拒'
        raise AssertionError('b 过大没有报错')
    check('A3 背景过大拒绝', a3)

    # ---------- B 参考数值 ----------
    print('\nB 参考数值（真实 NADH）')
    md5 = hashlib.md5(open(a.ref, 'rb').read()).hexdigest()
    is_std = (md5 == MD5_NADH)
    if not is_std:
        print(f'  SKIP  输入 md5={md5[:8]} 不是已冻结的 NADH，跳过数值断言')

    def b1():
        out = os.path.join(wd, 'pirf_pdf.npz')
        p = run(SOLVE, '--ref', a.ref, '--ch', str(a.ch), '--tau', '0.472',
                '--b', '8.0', '--bins', '64', '--out', out)
        assert p.returncode == 0, p.stderr[-300:]
        got = parse_pirf(p.stdout)
        if is_std:
            d = abs(got - EXPECT_PIRF_64)
            assert d < 1e-4, f'{got} vs {EXPECT_PIRF_64}, |Δ|={d:.2e}'
            return f'{got.real:+.6f}{got.imag:+.6f}i  |Δ|={d:.2e}'
        return f'{got.real:+.6f}{got.imag:+.6f}i（非标准输入，仅记录）'
    check('B1 PDF 口径复现', b1, 'tol |Δ|<1e-4')

    def b2():
        out = os.path.join(wd, 'pirf_user.npz')
        p = run(SOLVE, '--ref', a.ref, '--ch', str(a.ch), '--tau', str(a.tau),
                '--b', str(a.b), '--bins', '64', '--out', out)
        assert p.returncode == 0, p.stderr[-300:]
        got = parse_pirf(p.stdout)
        if is_std:
            d = abs(got - EXPECT_PIRF_434)
            assert d < 1e-4, f'{got} vs {EXPECT_PIRF_434}, |Δ|={d:.2e}'
            return f'{got.real:+.6f}{got.imag:+.6f}i  |Δ|={d:.2e}'
        return f'{got.real:+.6f}{got.imag:+.6f}i（非标准输入，仅记录）'
    check('B2 本次口径（τ=434, b=auto）', b2, 'tol |Δ|<1e-4')

    def b3():
        z = np.load(os.path.join(wd, 'pirf_user.npz'))
        p, pt, pr = complex(z['p_irf']), complex(z['p_true']), complex(z['p_ref'])
        d = abs(p * pt - pr)
        assert d < 1e-12, f'p_irf·p_true 与 p_ref 差 {d:.2e}'
        return f'p_irf·p_true − p_ref = {d:.2e}'
    check('B3 恒等式 p_IRF·p_true=p_ref', b3)

    # ---------- C 应用数值 ----------
    print('\nC 应用数值（cube 校正）')
    outdir = os.path.join(wd, 'corrected')

    def c1():
        args = [APPLY, '--pirf', os.path.join(wd, 'pirf_user.npz'),
                '--out', outdir, '--block', '0', '--b', 'auto', '--min-photons', 'auto']
        for c in a.cube:
            args += ['--cube', c]
        p = run(*args)
        assert p.returncode == 0, p.stderr[-400:]
        with open(os.path.join(outdir, 'summary.csv')) as f:
            rows = list(csv.DictReader(f))
        assert len(rows) == len(a.cube), f'应有 {len(a.cube)} 行，得到 {len(rows)}'
        lines = []
        for r in rows:
            name = r['file']
            if name in EXPECT_APPLY:
                er, ea, et = EXPECT_APPLY[name]
                gr, ga, gt = float(r['r_corr']), float(r['arc_out_corr_pct']), float(r['tau_corr_ps'])
                assert abs(gr - er) < 5e-4, f'{name} r {gr} vs {er}'
                assert abs(ga - ea) < 0.2, f'{name} 弧外 {ga} vs {ea}'
                assert abs(gt - et) < 5, f'{name} τφ {gt} vs {et}'
                lines.append(f'{name}: r={gr:.4f} 弧外={ga:.1f}% τφ={gt:.0f} ps')
            else:
                lines.append(f'{name}: r={r["r_corr"]}（未登记基准，仅记录）')
        return ' | '.join(lines)
    check('C1 两个 cube 的校正结果', c1, 'tol r<5e-4, τφ<5 ps')

    def cube_npz(idx=0):
        stem = os.path.splitext(os.path.basename(a.cube[idx]))[0]
        return os.path.join(outdir, f'{stem}_pirf.npz')

    def c2():
        npz = cube_npz(0)
        z = np.load(npz)
        pm = z['G_raw'] + 1j * z['S_raw']
        pc = z['G'] + 1j * z['S']
        p_irf = complex(z['p_irf'])
        m = z['mask']
        d = np.nanmax(np.abs(pc[m] * p_irf - pm[m]))
        assert d < 1e-6, f'逐像素 p_corr·p_IRF 与 p_meas 最大差 {d:.2e}'
        return f'max|p_corr·p_IRF − p_meas| = {d:.2e}'
    check('C2 逐像素除法自洽', c2)

    def c3():
        z = np.load(cube_npz(0))
        m = z['mask']
        assert int(m.sum()) == 131540, f'mask={int(m.sum())}，应为 131540'
        assert z['bins'] == 64 and abs(float(z['dt_ps']) - 195.44) < 0.01
        return f'mask={int(m.sum())} px, bins={int(z["bins"])}, dt={float(z["dt_ps"]):.2f} ps'
    check('C3 几何量与 mask 一致', c3)

    # ---------- D 契约负测试 ----------
    print('\nD 契约负测试（缺参必须非零退出）')

    def d1():
        p = run(SOLVE, '--ref', a.ref, '--out', os.path.join(wd, 'x.npz'),
                '--ch', '0', '--b', 'auto')
        assert p.returncode == 2, f'缺 --tau 时 rc={p.returncode}（应为 2）'
        return 'rc=2'
    check('D1 缺 --tau 报错', d1)

    def d2():
        p = run(SOLVE, '--ref', a.ref, '--out', os.path.join(wd, 'x.npz'),
                '--ch', '0', '--tau', '0.434', '--b', 'auto', '--bins', '63')
        assert p.returncode != 0, f'非法 bins 时 rc={p.returncode}'
        assert '整除' in (p.stdout + p.stderr), '没有给出原因'
        return f'rc={p.returncode}，原因已打印'
    check('D2 非法 --bins 报错', d2)

    def d3():
        p = run(SOLVE, '--ref', a.ref, '--out', os.path.join(wd, 'x.npz'),
                '--ch', '0', '--tau', '-1', '--b', 'auto')
        assert p.returncode != 0, f'负 τ 时 rc={p.returncode}'
        return f'rc={p.returncode}'
    check('D3 负 --tau 报错', d3)

    def d4():
        p = run(APPLY, '--pirf', os.path.join(wd, 'pirf_user.npz'),
                '--cube', a.cube[0], '--out', outdir, '--b', 'auto',
                '--min-photons', 'auto')
        assert p.returncode == 2, f'缺 --block 时 rc={p.returncode}（应为 2）'
        return 'rc=2'
    check('D4 缺 --block 报错', d4)

    # ---------- 汇总 ----------
    ok = sum(1 for _, s, _ in results if s)
    print(f'\n{ok}/{len(results)} PASS')
    for name, s, detail in results:
        if not s:
            print(f'  FAIL {name}: {detail}')
    return 0 if ok == len(results) else 1


if __name__ == '__main__':
    sys.exit(main())
