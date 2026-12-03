import numpy as np, glob
from math import log

# ---------- 数据 ----------
all=np.concatenate([np.load(f) for f in sorted(glob.glob('cmw_12000_*.npy'))])
all=all[np.argsort(all[:,0])]
N=all[:,0].astype(np.int64); eps=all[:,1]
idx={int(n):i for i,n in enumerate(N)}
z=(eps-eps.mean())/eps.std()
print(f"数据 {len(N)} 行, N ∈ [{N.min()}, {N.max()}]")

# ---------- Lambda 与前缀和 ----------
NMAX=int(2*N.max()//3)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)

def prefix(q):
    """每类 a mod q 的加权素数质量前缀和（用 Lambda，含素数幂）。"""
    P=np.zeros((q,NMAX+1))
    for a in range(q):
        mask=np.zeros(NMAX+1)
        nz=np.nonzero(lam)[0]
        sel=nz[nz%q==a]
        mask[sel]=lam[sel]
        P[a]=np.cumsum(mask)
    return P

def window_mass(P,q,N):
    """[N/3, 2N/3] 里每类的质量。"""
    lo=int(N//3); hi=int(2*N//3)
    return P[:,hi+1]-P[:,lo]

for q in (3,5,7):
    P=prefix(q)
    D=np.zeros(len(N))       # Delta_{N mod q}(N)
    Dm=np.zeros(len(N))      # 类均值的偏差
    for i,n in enumerate(N):
        m=window_mass(P,q,int(n))
        a=int(n)%q
        if a==0: D[i]=np.nan; continue
        mu=m[1:].mean()
        D[i]=m[a]-mu
    ok=np.isfinite(D)
    # 回归 eps ~ D
    A=np.vstack([D[ok],np.ones(ok.sum())]).T
    b=np.linalg.lstsq(A,z[ok],rcond=None)[0]
    res=z[ok]-A@b
    R2=1-res.var()/z[ok].var()
    print(f"\nq={q}: R²(eps ~ Δ_{{N mod q}}) = {R2:.4f}   n={ok.sum()}")
    # 残差的 ACF(210)
    sub=ok.copy()
    zi=np.full(len(z),np.nan); zi[sub]=res
    def acf(d):
        pr=[(i,idx[int(n)+d]) for i,n in enumerate(N) if sub[i] and int(n)+d in idx and sub[idx[int(n)+d]]]
        if len(pr)<500: return None
        ii,jj=np.array(pr).T
        v=zi[sub]; v=(v-v.mean())/v.std()
        # 用全局索引
        zz=np.zeros(len(z)); zz[sub]=v
        return float(np.mean([zz[a]*zz[b] for a,b in pr]))
    for d in (210,2310):
        orig,_=None,None
        pr=[(i,idx[int(n)+d]) for i,n in enumerate(N) if int(n)+d in idx]
        if len(pr)>500:
            ii,jj=np.array(pr).T
            c0=float((z[ii]*z[jj]).mean())
        else: c0=None
        c1=acf(d)
        print(f"   lag {d}: 原始 {c0:+.4f}  扣 Δ 后 {c1:+.4f}" if c0 is not None and c1 is not None else f"   lag {d}: 数据不足")
