import numpy as np, glob
from math import log
all=np.concatenate([np.load(f) for f in sorted(glob.glob('cmw_12000_*.npy'))])
all=all[np.argsort(all[:,0])]
N=all[:,0].astype(np.int64); eps=all[:,1]
idx={int(n):i for i,n in enumerate(N)}

def acf_range(lo,hi,d):
    sel=(N>=lo)&(N<=hi); n=N[sel]; v=eps[sel]
    z=(v-v.mean())/v.std()
    I={int(x):i for i,x in enumerate(n)}
    pr=[(I[int(x)],I[int(x)+d]) for x in n if int(x)+d in I]
    if len(pr)<300: return None
    i,j=np.array(pr).T
    return float((z[i]*z[j]).mean()), len(pr)

print("=== 2a. 按 N 切片 ===")
print(f"{'切片':>20} {'lag210':>10} {'lag2310':>10} {'n(210)':>8}")
for lo,hi in [(12000,32000),(60000,80000),(120000,140000),(150000,170000),(180000,200000)]:
    a=acf_range(lo,hi,210); b=acf_range(lo,hi,2310)
    print(f"[{lo:6d},{hi:6d}] {a[0]:+10.4f} {b[0]:+10.4f} {a[1]:8d}" if a and b else f"[{lo},{hi}] 数据不足")

print("\n=== 2b. lag = m·210 扫描（全窗）===")
print(f"{'m':>4} {'lag':>7} {'corr':>9}")
for m in [1,2,3,5,10,20,30,50,70,100,150,200]:
    r=acf_range(12000,211998,m*210)
    if r: print(f"{m:4d} {m*210:7d} {r[0]:+9.4f}")
    else: print(f"{m:4d} {m*210:7d} 配对不足")

print("\n=== 2c. 按 gcd(N,210) 分组（lag 210）===")
from math import gcd
pr=[(idx[int(n)],idx[int(n)+210]) for n in N if int(n)+210 in idx]
i,j=np.array(pr).T
nn=N[i]
g=np.array([gcd(int(x),210) for x in nn])
z=(eps-eps.mean())/eps.std()
print(f"{'gcd':>6} {'对数':>7} {'该组 corr':>10} {'贡献占比':>9}")
tot=float(np.mean(z[i]*z[j]))
for G in sorted(set(g.tolist())):
    s=g==G
    c=float(np.mean(z[i][s]*z[j][s]))
    print(f"{G:6d} {s.sum():7d} {c:+10.4f} {s.sum()/len(g)*100:8.1f}%")
print(f"总计 {len(g)} 对, corr = {tot:+.4f}")
