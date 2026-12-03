import numpy as np
from math import log
N0=8000; M=900; k=2
NMAX=k*(N0+2*M)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
J=1<<17
def contrib(N):
    n=np.arange(N+1); u=n/N
    w=np.where((u>0)&(u<1),16*u*u*(1-u)*(1-u),0.0)
    S=np.fft.rfft(lam[:N+1]*w,J)
    j=np.arange(len(S))
    c=(2.0/J)*np.real(S*S*np.exp(2j*np.pi*j*N/J)); c[0]/=2; c[-1]/=2
    return c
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
CP=256.0/630.0
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=[N0+2*i for i in range(M)]
G1=np.zeros(M); Gk=np.zeros(M); cum1={jc:np.zeros(M) for jc in [1,10,100,1000,5000,20000,65537]}; cumk={jc:np.zeros(M) for jc in cum1}
for idx,N in enumerate(Ns):
    c1=contrib(N); ck=contrib(k*N)
    G1[idx]=c1.sum(); Gk[idx]=ck.sum()
    for jc in cum1:
        cum1[jc][idx]=c1[:jc].sum(); cumk[jc][idx]=ck[:jc].sum()
main1=np.array([s2(N)*N*CP for N in Ns]); maink=np.array([s2(k*N)*k*N*CP for N in Ns])
e1=main1-G1; ek=maink-Gk
print(f"M={M} 噪声={1/np.sqrt(M):.4f}  全误差相关 c(k)={float((zs(e1)*zs(ek)).mean()):+.4f}")
print(f"\n{'截断 jc':>10} {'保留的低频方差占比':>18} {'保留部分与 e(kN) 的相关':>24}")
for jc in [1,10,100,1000,5000,20000,65537]:
    part1=main1-cum1[jc]     # 与 e1 同构：主项 - 低频部分
    frac=part1.var()/e1.var()
    print(f"{jc:10d} {frac:18.4f} {float((zs(part1)*zs(ek)).mean()):+24.4f}",flush=True)
