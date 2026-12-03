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
idx=np.arange(NMAX+1,dtype=np.float64)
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
    a=lam[0:N//2+1]*phi(k/N)
    b=lam[N-k]*phi((N-k)/N)
    return s2(N)*N*CP-(2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1]))
N0=12000; M=2500
Ns=np.array([N0+2*i for i in range(M)])
AS=[1,2,3]; KS=[2,3,4,5,6]
need=sorted(set(a*k for a in AS for k in KS))
print("series needed:",need,flush=True)
Yv={m:np.array([Y(int(m*N)) for N in Ns]) for m in [1]+need}
print("computed",flush=True)
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
print(f"\n{'':>4}"+"".join(f"{'k='+str(k):>9}" for k in KS))
for a in AS:
    row=[]
    for k in KS:
        c=float((zs(Yv[a])*zs(Yv[a*k])).mean())
        row.append(f"{c:+9.4f}")
    print(f"a={a:<3}"+"".join(row),flush=True)
print(f"\n噪声≈{1/np.sqrt(M):.4f}   M={M}")
