import numpy as np
from math import log
NMAX=400000
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
C2=1.0
for p in [i for i in range(3,200000) if all(i%q for q in range(2,int(i**0.5)+1))]:
    C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def Y(N):
    k=np.arange(0,N//2+1)
    a=lam[0:N//2+1]*phi(k/N); b=lam[N-k]*phi((N-k)/N)
    return s2(N)*N*CP-(2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1]))
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
N0=12000; M=4000
Ns=np.array([N0+2*i for i in range(M)])
Y1=zs(np.array([Y(int(N)) for N in Ns]))
rng=np.random.default_rng(2024)
print(f"M={M}  i.i.d.-置换 sd 与 块自举 sd 对比")
for k in [2,3,6]:
    Yk=zs(np.array([Y(int(k*N)) for N in Ns]))
    c0=float((Y1*Yk).mean())
    # i.i.d. 置换
    null=np.array([float((Y1*rng.permutation(Yk)).mean()) for _ in range(300)])
    # 块自举
    boot=[]; B=100
    nb=M//B
    for _ in range(400):
        starts=rng.integers(0,M-B,nb)
        idx=np.concatenate([np.arange(s,s+B) for s in starts])[:M]
        a=Y1[idx]; b=Yk[idx]
        boot.append(float(((a-a.mean())/a.std()*(b-b.mean())/b.std()).mean()))
    boot=np.array(boot)
    print(f"  k={k}: c={c0:+.4f}   置换sd={null.std():.4f}   块自举sd={boot.std():.4f}   "
          f"→ 真实显著性 {abs(c0)/boot.std():.1f}σ (不是 {abs(c0)/null.std():.1f}σ)",flush=True)
