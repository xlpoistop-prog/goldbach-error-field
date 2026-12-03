import numpy as np, glob
from math import log
all=np.concatenate([np.load(f) for f in sorted(glob.glob('cmw_12000_*.npy'))])
all=all[np.argsort(all[:,0])]
N=all[:,0].astype(np.int64); eps=all[:,1]
print(f"数据 {len(N)} 行, N∈[{N.min()},{N.max()}], 步长 2")

# ---------- 1. 功率谱 ----------
x=eps-eps.mean()
P=np.abs(np.fft.rfft(x))**2
f=np.fft.rfftfreq(len(x), d=2.0)      # 频率按 N 计（单位 1/N）
print(f"\n=== 1. 功率谱 |rfft(eps)|² ===  长度 {len(P)}")
# 前 10 个峰
idx=np.argsort(P[1:])[::-1][:10]+1
print(f"{'秩':>3} {'频率f':>12} {'1/f':>10} {'功率':>14} {'功率/中位':>9}")
for r,i in enumerate(idx,1):
    print(f"{r:3d} {f[i]:12.3e} {1/f[i]:10.1f} {P[i]:14.4e} {P[i]/np.median(P):9.1f}")
# 看 lag 210/2310 对应的频率
for lag in (210,2310):
    f0=1.0/lag
    k=int(round(f0*(len(x)*2)))
    print(f"\nlag={lag}: 对应频率 f=1/{lag}={f0:.3e}, 索引 {k}")
    lo,hi=max(1,k-3),min(len(P)-1,k+4)
    print(f"  附近功率: {P[lo:hi].max():.3e}  中位功率: {np.median(P):.3e}  比: {P[lo:hi].max()/np.median(P):.1f}")
# 半高宽
for lag in (210,2310):
    f0=1.0/lag; k=int(round(f0*(len(x)*2)))
    pk=P[k]; half=pk/2
    a=k
    while a>1 and P[a]>half: a-=1
    b=k
    while b<len(P)-1 and P[b]>half: b+=1
    print(f"lag={lag}: 峰高 {pk:.3e}, 半高宽 {(b-a)*2:.0f} 个 N 单位 = {b-a:.0f} 索引")
