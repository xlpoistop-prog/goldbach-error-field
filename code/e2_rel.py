import sys, numpy as np
from math import log
N0=int(sys.argv[1]); M=int(sys.argv[2]); REL=1.3
NMAX=int(4*REL*N0)+10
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
lo=N0; hi=int(REL*N0)
allN=np.arange(lo+ (lo%2), hi, 2)
if len(allN)>M:
    idx=np.linspace(0,len(allN)-1,M).astype(int); Ns=allN[idx]
else:
    Ns=allN
M=len(Ns)
Y1=zs(np.array([Y(int(N)) for N in Ns]))
rng=np.random.default_rng(9)
out=[]
for k in [2,3]:
    Yk=zs(np.array([Y(int(k*N)) for N in Ns]))
    c=float((Y1*Yk).mean())
    B=max(10,M//20); nb=M//B
    boot=[]
    for _ in range(150):
        st=rng.integers(0,M-B,nb); idx=np.concatenate([np.arange(s,s+B) for s in st])[:M]
        a=Y1[idx]; b=Yk[idx]
        boot.append(float(((a-a.mean())/a.std()*(b-b.mean())/b.std()).mean()))
    out.append(f"c({k})={c:+.4f}±{np.std(boot):.4f}")
print(f"N0={N0:7d} relwin=[{lo},{hi}] M={M:5d}  "+"  ".join(out),flush=True)
