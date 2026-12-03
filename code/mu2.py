import sys, numpy as np
from math import log
N0=int(sys.argv[1]); M=int(sys.argv[2])
NMAX=6*(N0+2*M)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
PR=[int(p) for p in np.nonzero(sv)[0]]
f=np.ones(NMAX+1,dtype=np.float64)
for p in PR:
    p2=p*p
    if p2>NMAX: break
    f[p2::p2]=0.0
f[0]=0.0
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
def C(N):
    k=np.arange(0,N//2+1)
    a=f[0:N//2+1]*phi(k/N); b=f[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
BASE=1.0
for p in PR:
    pp=float(p*p)
    BASE*=pp*(pp-2.0)/((pp-1.0)**2)
def s_mu2(N):
    s=BASE; n=N; d=2
    while d*d<=n:
        if n%d==0:
            pp=float(d*d); cnt=0
            while n%d==0: n//=d; cnt+=1
            if cnt>=2: s*= (pp-1.0)/(pp-2.0)
        d+=1
    if n>1:
        pp=float(n*n); s*=(pp-1.0)/(pp-2.0)
    return s
CP=256.0/630.0
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=[N0+2*i for i in range(M)]
val=np.array([C(N) for N in Ns]); main=np.array([s_mu2(N)*N*CP*(6.0/np.pi**2)**2 for N in Ns])
print(f"|mu| sanity: C/(𝔖_μ² N cφ) = {val.sum()/main.sum():.5f}")
Y=main-val; Z=zs(Y)
for k in [2,3]:
    vk=np.array([C(k*N) for N in Ns]); mk=np.array([s_mu2(k*N)*k*N*CP*(6.0/np.pi**2)**2 for N in Ns])
    print(f"|mu| c({k}) = {float((Z*zs(mk-vk)).mean()):+.4f}",flush=True)
