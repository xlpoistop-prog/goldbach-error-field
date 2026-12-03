#!/usr/bin/env python3
"""功率谱定位：信号在窄带 f=1/210, 1/2310，还是低频宽带？
用法: python3 diag3.py
"""
import numpy as np, glob

a = np.concatenate([np.load(f) for f in sorted(glob.glob('cmw_12000_*.npy'))])
a = a[np.argsort(a[:, 0])]
e = a[:, 1]; n = len(e)
x = e - e.mean()
P = np.abs(np.fft.rfft(x)) ** 2
f = np.fft.rfftfreq(n, d=2.0)          # N 步长 2 ⟹ 频率单位 1/N
med = np.median(P); df = 1.0 / (n * 2)
print(f"n={n}  df={df:.2e}  中位功率={med:.3e}")

print("\n=== 滞后对应的窄线 ===")
print(f"{'lag':>6} {'期望j':>7} {'峰j*':>7} {'f*':>10} {'1/f*':>9} {'峰/中位':>9} {'半高宽(格)':>11} {'Δf':>10}")
for lag in (210, 420, 2310, 4620):
    j0 = int(round((1.0 / lag) * n * 2))
    lo, hi = max(1, j0 - 40), min(len(P) - 1, j0 + 41)
    js = lo + int(np.argmax(P[lo:hi]))          # 真局部极大
    pk = P[js]; half = pk / 2.0
    a1 = js
    while a1 > 1 and P[a1] > half: a1 -= 1
    b1 = js
    while b1 < len(P) - 1 and P[b1] > half: b1 += 1
    print(f"{lag:6d} {j0:7d} {js:7d} {f[js]:10.3e} {1/f[js]:9.1f} {pk/med:9.1f} {b1-a1:11d} {(b1-a1)*df:10.2e}")

print("\n=== 总功率最集中的前 10 个峰（宽带背景）===")
idx = np.argsort(P[1:])[::-1][:10] + 1
print(f"{'秩':>3} {'f':>10} {'周期(N单位)':>12} {'功率/中位':>10}")
for r, i in enumerate(idx, 1):
    print(f"{r:3d} {f[i]:10.3e} {2/f[i]:12.1f} {P[i]/med:10.1f}")

tot = P[1:].sum()
for lag in (210, 2310):
    j0 = int(round((1.0 / lag) * n * 2))
    lo, hi = max(1, j0 - 40), min(len(P) - 1, j0 + 41)
    js = lo + int(np.argmax(P[lo:hi]))
    print(f"\nlag={lag}: 峰所在格占全谱功率的 {100*P[js]/tot:.3f}%")
