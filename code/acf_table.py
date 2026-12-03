#!/usr/bin/env python3
"""复现论文 §5.10 / §5.10.1 的滞后相关表。

数据: cmw_12000_*.npy  (N, eps(N)) 共 10^5 行, N ∈ [12000, 211998]
用法: python3 acf_table.py
"""
import numpy as np
import glob

# ---------- 数据 ----------
files = sorted(glob.glob('cmw_12000_*.npy'))
assert files, "缺少 cmw_12000_*.npy"
arr = np.concatenate([np.load(f) for f in files])
arr = arr[np.argsort(arr[:, 0])]
N = arr[:, 0].astype(np.int64)
eps = arr[:, 1]
idx = {int(n): i for i, n in enumerate(N)}
z = (eps - eps.mean()) / eps.std()

print(f"数据: {len(N)} 行, N ∈ [{N.min()}, {N.max()}], 步长 {np.diff(N).min()}")


def acf(d):
    """滞后 d（N 的差，不是索引差）的自相关。"""
    pairs = [(idx[int(n)], idx[int(n + d)]) for n in N if n + d in idx]
    if len(pairs) < 500:
        return None, 0
    i, j = np.array(pairs).T
    return float((z[i] * z[j]).mean()), len(pairs)


def omega_small(k, ps=(2, 3, 5, 7, 11)):
    """k 能被前五个素数中的几个整除。"""
    return sum(1 for p in ps if k % p == 0)


# ---------- §5.10 表：滞后 vs 自相关 ----------
print("\n=== §5.10: 滞后相关（论文值在括号里）===")
paper_a = {2: -0.0010, 4: -0.0077, 10: -0.0204, 20: -0.0124,
           210: +0.0645, 420: +0.0574, 630: +0.0606, 840: +0.0703,
           1050: +0.0409, 1260: +0.0580, 1470: +0.0485, 2100: +0.0649}
print(f"{'lag':>6} {'重算':>9} {'论文':>9} {'判定':>4}")
for d in [2, 4, 10, 20, 210, 420, 630, 840, 1050, 1260, 1470, 2100]:
    c, npair = acf(d)
    p = paper_a[d]
    ok = '✓' if abs(c - p) < 0.0015 else '✗'
    print(f"{d:6d} {c:+9.4f} {p:+9.4f} {ok:>4}")

# ---------- §5.10.1 表：小素数结构 ----------
print("\n=== §5.10.1: 同尺度对照（ω = 小素数因子个数）===")
paper_b = {3000: -0.015, 4000: -0.006, 2500: -0.004, 3500: -0.005,
           3200: -0.017, 3600: +0.007, 4200: +0.061,
           210: +0.065, 2100: +0.065, 2310: +0.117,
           4620: +0.129, 6930: +0.091, 9240: +0.090}
print(f"{'lag':>6} {'ω':>3} {'重算':>9} {'论文':>9} {'判定':>4}")
for d in [3000, 4000, 2500, 3500, 3200, 3600, 4200,
          210, 2100, 2310, 4620, 6930, 9240]:
    c, _ = acf(d)
    p = paper_b[d]
    ok = '✓' if abs(c - p) < 0.0015 else '✗'
    print(f"{d:6d} {omega_small(d):3d} {c:+9.4f} {p:+9.4f} {ok:>4}")

# ---------- 按 ω 分组 ----------
print("\n=== 按 ω_{2,3,5,7,11} 分组的均值（论文: ~0 / −0.013 / ~0 / +0.064 / +0.107）===")
groups = {1: [2, 4, 8], 2: [6, 10, 12, 14, 20, 22, 100, 200, 2500, 4000, 5000, 3200],
          3: [30, 42, 70, 3000, 3500, 2400, 2600, 2800, 3600, 4800],
          4: [210, 2100, 4200], 5: [2310, 4620, 6930, 9240]}
for w in sorted(groups):
    vals = [acf(d)[0] for d in groups[w]]
    vals = [v for v in vals if v is not None]
    print(f"  ω={w}: {len(vals):2d} 个滞后, 均值 = {np.mean(vals):+.4f}")
