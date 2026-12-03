import numpy as np, glob
from math import log, gcd
all=np.concatenate([np.load(f) for f in sorted(glob.glob('cmw_12000_*.npy'))])
all=all[np.argsort(all[:,0])]
N=all[:,0].astype(np.int64); eps=all[:,1]
NMAX=int(2*N.max()//3)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
print(f"数据 {len(eps)} 点, 筛到 {NMAX}")
# 前缀：按 mod 210 分 48 个既约类
Q=210
units=[a for a in range(Q) if gcd(a,Q)==1]
print(f"Q=210 的既约类: {len(units)} 个")
pref={}
for a in units:
    m=np.zeros(NMAX+1,dtype=np.int32)
    idx=np.nonzero(sv)[0]
    sel=idx[idx%Q==a]
    m[sel]=1
    pref[a]=np.cumsum(m)
def allowed_mass(n):
    """[n/3, 2n/3] 内 n 和 N-n 都对 210 互素的素数个数"""
    lo=int(n//3); hi=int(2*n//3)
    Na=int(n)%Q
    tot=0
    for a in units:
        if gcd((Na-a)%Q, Q)!=1: continue
        tot+=pref[a][hi+1]-pref[a][lo]
    return tot
def fQ(n):
    f=1.0
    for p in (2,3,5,7):
        if n%p!=0: f*=(p-2)/(p-1)
    return f
print("计算 Δ_A...")
piv=np.cumsum(sv.astype(np.int64))          # 素数个数的前缀
A=np.full(len(N), np.nan)
for i in range(len(N)):
    n=int(N[i]); lo=int(n//3); hi=int(2*n//3)
    tot=int(piv[hi+1]-piv[lo])
    if tot<50: continue
    Na=n%Q; m=0
    for a in units:
        if gcd((Na-a)%Q,Q)!=1: continue
        m+=int(pref[a][hi+1]-pref[a][lo])
    exp=fQ(n)*tot
    A[i]=(m-exp)/np.sqrt(max(exp,1.0))

ok=np.isfinite(A)
print(f"有效点 {ok.sum()}")
z=(eps-eps.mean())/eps.std()
Am=A[ok]-A[ok].mean(); Am=Am/Am.std()
print(f"corr(ε, Δ_A) = {float((z[ok]*Am).mean()):+.4f}")
Amat=np.vstack([Am,np.ones(ok.sum())]).T
b=np.linalg.lstsq(Amat,z[ok],rcond=None)[0]; res=z[ok]-Amat@b
print(f"回归 R² = {1-res.var()/z[ok].var():.4f}")
print(f"\n扣除 Δ_A 后的滞后相关（在同一子样本上）:")
idx={int(n):i for i,n in enumerate(N)}
sub=np.zeros(len(z)); sub[ok]=res
for lag in (210,2310):
    pr=[(idx[int(n)],idx[int(n)+lag]) for i,n in enumerate(N) if ok[i] and int(n)+lag in idx and ok[idx[int(n)+lag]]]
    ii,jj=np.array(pr).T
    c0=float((z[ii]*z[jj]).mean()); c1=float((sub[ii]*sub[jj]).mean())
    print(f"  lag {lag}: 原始 {c0:+.4f}  扣 Δ_A 后 {c1:+.4f}  ({len(pr)} 对)")
