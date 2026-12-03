import sys, numpy as np
from math import log
k=int(sys.argv[1])
NMAX=15*40000+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
pre=np.concatenate(([0.0],np.cumsum(lam)))
def S(N):
    a=N//3; b=2*N//3
    return float(pre[b]-pre[a]) - (b-a)
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
N0=12000; M=6000
Ns=np.array([N0+2*i for i in range(M)])
s=zs(np.array([S(int(N)) for N in Ns])); sk=zs(np.array([S(int(k*N)) for N in Ns]))
h=M//2
print(f"k={k:2d}  corr={float((s*sk).mean()):+.4f}  split=({float((s[:h]*sk[:h]).mean()):+.3f},{float((s[h:]*sk[h:]).mean()):+.3f})")
