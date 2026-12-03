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
out=[]
for N0,M in [(12000,4000),(12000,8000),(30000,4000)]:
    Ns=np.array([N0+2*i for i in range(M)])
    s=np.array([S(int(N)) for N in Ns]); sk=np.array([S(int(k*N)) for N in Ns])
    h=M//2
    c=float((zs(s)*zs(sk)).mean())
    ca=float((zs(s[:h])*zs(sk[:h])).mean()); cb=float((zs(s[h:])*zs(sk[h:])).mean())
    out.append(f"k={k:2d} N0={N0:6d} M={M:5d}  corr(S(N),S({k}N)) = {c:+.4f}   split=({ca:+.3f},{cb:+.3f})")
print("\n".join(out))
