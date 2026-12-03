import numpy as np
from math import log
NMAX=15*40000+10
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
def parts(N):
    ok=np.arange(1,N)
    a=lam[ok]*phi(ok/N)*lam[N-ok]*phi((N-ok)/N)
    mid=len(a)//2
    return float(a[:mid].sum()), float(a[mid:].sum())
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
N0=12000; M=3000
Ns=np.array([N0+2*i for i in range(M)])
t0=np.array([s2(int(N))*N*CP for N in Ns])
lo=np.array([parts(int(N))[0] for N in Ns]); hi=np.array([parts(int(N))[1] for N in Ns])
tot=lo+hi
print(f"M={M}  sanity total={tot.sum()/t0.sum():.5f} lo={lo.sum()/(t0.sum()/2):.5f} hi={hi.sum()/(t0.sum()/2):.5f}")
for k in [2,3,6]:
    tk=np.array([s2(int(k*N))*k*N*CP for N in Ns])
    lok=np.array([parts(int(k*N))[0] for N in Ns]); hik=np.array([parts(int(k*N))[1] for N in Ns])
    c_all=float((zs(t0-tot)*zs(tk-lok-hik)).mean())
    c_lo =float((zs(t0/2-lo)*zs(tk/2-lok)).mean())
    c_hi =float((zs(t0/2-hi)*zs(tk/2-hik)).mean())
    c_x  =float((zs(t0/2-lo)*zs(tk/2-hik)).mean())
    print(f"k={k}: 全={c_all:+.4f}  下半={c_lo:+.4f}  上半={c_hi:+.4f}  交叉={c_x:+.4f}",flush=True)
