# [SUPERSEDED by tern_np2.py] 多项式展开在 N~1e5 上有灾难性精度损失（FFT 误差 1e18 ≫ 真值 1e6）。
# 仅保留作反面记录；任何结论请用 tern_np2.py / tern_solid.py。
import numpy as np, time
from math import log
NMAX=200000
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX:
        lam[pk]=lp; pk*=int(p)
n=np.arange(NMAX+1,dtype=np.float64)
A={e: lam*(n**e) for e in (2,3,4)}
def conv(a,b):
    L=len(a)+len(b)-1
    nfft=1<<(L-1).bit_length()
    fa=np.fft.rfft(a,nfft); fb=np.fft.rfft(b,nfft)
    return np.fft.irfft(fa*fb,nfft)[:L]
from itertools import combinations_with_replacement
T={}
t0=time.time()
for tri in combinations_with_replacement((2,3,4),3):
    T[tri]=conv(conv(A[tri[0]],A[tri[1]]),A[tri[2]])[:NMAX+1]
print("triple convs: %.1f s"%(time.time()-t0),flush=True)
TERM=[(2,2,1.0),(3,1,-2.0),(4,0,1.0)]
def R3w(N):
    s=0.0
    for e1,p1,k1 in TERM:
        for e2,p2,k2 in TERM:
            for e3,p3,k3 in TERM:
                s+=k1*k2*k3*(N**(p1+p2+p3))*T[tuple(sorted((e1,e2,e3)))][N]
    return 4096.0*s/(N**12)
PROD_ALL=1.0
pr=[i for i in range(2,300000) if all(i%q for q in range(2,int(i**0.5)+1))]
for p in pr: PROD_ALL*=p*(p*p-3*p+3)/((p-1)**3)
def s3(N):
    prod=PROD_ALL; n_=N; d=2
    while d*d<=n_:
        if n_%d==0:
            prod=prod/(d*(d*d-3*d+3)/((d-1)**3))*(d*(d-2)/((d-1)**2))
            while n_%d==0: n_//=d
        d+=1
    if n_>1: prod=prod/(n_*(n_*n_-3*n_+3)/((n_-1)**3))*(n_*(n_-2)/((n_-1)**2))
    return prod
I3=0.06089148946087299
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
def corr(a,b): return float((a*b).mean())
N0=4000; CNT=700
Ns=[N0+1+2*i for i in range(CNT)]
main=np.array([s3(N)*N*N*I3 for N in Ns]); val=np.array([R3w(N) for N in Ns])
print("M=%d noise~%.4f"%(CNT,1/np.sqrt(CNT)),flush=True)
print("ternary sanity = %.5f"%(val.sum()/main.sum()),flush=True)
Z=zs(main-val)
for k in [3,5]:
    mk=np.array([s3(k*N)*(k*N)**2*I3 for N in Ns]); vk=np.array([R3w(k*N) for N in Ns])
    print("ternary c(%d) = %+.4f"%(k,corr(Z,zs(mk-vk))),flush=True)
# 二元同权重对照 (偶数)
def R2w(N):
    tot=0.0
    idx=np.nonzero(lam[:N//2])[0]
    m=N-idx
    ok=lam[m]>0
    idx=idx[ok]; m=m[ok]
    u=idx/N; v=m/N
    tot=np.sum(lam[idx]*lam[m]*16*u*u*(1-u)*(1-u)*16*v*v*(1-v)*(1-v))
    return 2*tot
C2=1.0
for p in pr:
    if p>2: C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n_=N; d=2
    while d*d<=n_:
        if n_%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n_%d==0: n_//=d
        d+=1
    if n_>2: s*=(n_-1)/(n_-2)
    return s
CP=256.0/630.0
Ns2=[2*N for N in Ns]
Yb=np.array([s2(N)*N*CP-R2w(N) for N in Ns2]); Zb=zs(Yb)
print("binary sanity = %.5f"%(np.sum([R2w(N) for N in Ns2])/np.sum([s2(N)*N*CP for N in Ns2])),flush=True)
for k in [3]:
    Yk=np.array([s2(k*N)*k*N*CP-R2w(k*N) for N in Ns2])
    print("binary c(%d) = %+.4f"%(k,corr(Zb,zs(Yk))),flush=True)
