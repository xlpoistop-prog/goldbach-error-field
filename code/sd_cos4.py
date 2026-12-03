import numpy as np, sys
from math import log, pi
N0=int(sys.argv[1]); M=int(sys.argv[2])
NMAX=4*N0+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
def phi(u):
    t=np.cos(np.pi*(u-0.5)/(1/3))**2*0+np.cos(3*np.pi*(u-0.5))**2
    return np.where((u>=1/3)&(u<=2/3),t,0.0)
CPHI=0.125
C2=1.0
for p in [i for i in range(3,200000) if all(i%q for q in range(2,int(i**0.5)+1))]:
    C2*=(1-1/(p-1)**2)
def s2(n0):
    s=2*C2; n=n0; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def G(N):
    k=np.arange(0,N//2+1)
    a=lam[0:N//2+1]*phi(k/N); b=lam[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
Ns=np.arange(N0,N0+2*M,2)
eps=np.array([(s2(int(N))*N*CPHI-G(int(N)))/(s2(int(N))*N*CPHI) for N in Ns])
print(f"cos⁴ 权重  N0={N0} M={len(Ns)}  sd(ε)={eps.std():.5f}  mean={eps.mean():+.2e}  ΣG/Σmain={1-eps.mean():.4f}")
