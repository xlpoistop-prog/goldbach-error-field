import numpy as np, time
from math import log
NMAX=200000
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
def phi(u): 
    t=16*u*u*(1-u)*(1-u)
    return np.where((u>0)&(u<1),t,0.0)
def conv(a):
    L=2*len(a)-1; nfft=1<<(L-1).bit_length()
    f=np.fft.rfft(a,nfft); return np.fft.irfft(f*f,nfft)[:L]
def R3w(N):
    a=lam[:N+1]*phi(np.arange(N+1)/N)
    c=conv(a)
    return float(np.dot(a, c[N::-1][:N+1]))
def R2w(N):
    a=lam[:N+1]*phi(np.arange(N+1)/N)
    idx=np.arange(0,N//2+1)
    m=N-idx
    return (2*float(np.dot(a[:N//2],a[m][:-1]))+float(a[N//2]*a[m][-1]))
I3=0.06089148946087299
pr=[i for i in range(2,300000) if all(i%q for q in range(2,int(i**0.5)+1))]
PROD_ALL=1.0
for p in pr: PROD_ALL*=p*(p*p-3*p+3)/((p-1)**3)
def s3(N):
    prod=PROD_ALL; n=N; d=2
    while d*d<=n:
        if n%d==0:
            prod=prod/(d*(d*d-3*d+3)/((d-1)**3))*(d*(d-2)/((d-1)**2))
            while n%d==0: n//=d
        d+=1
    if n>1: prod=prod/(n*(n*n-3*n+3)/((n-1)**3))*(n*(n-2)/((n-1)**2))
    return prod
C2=1.0
for p in pr:
    if p>2: C2*=(1-1/(p-1)**2)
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
def corr(a,b): return float((a*b).mean())
N0=4000; CNT=700
t0=time.time()
Ns=[N0+1+2*i for i in range(CNT)]
main=np.array([s3(N)*N*N*I3 for N in Ns]); val=np.array([R3w(N) for N in Ns])
print("ternary compute: %.1f s"%(time.time()-t0))
print("M=%d noise~%.4f"%(CNT,1/np.sqrt(CNT)))
print("ternary sanity = %.5f"%(val.sum()/main.sum()))
Z=zs(main-val)
for k in [3,5]:
    mk=np.array([s3(k*N)*(k*N)**2*I3 for N in Ns]); vk=np.array([R3w(k*N) for N in Ns])
    print("ternary c(%d) = %+.4f"%(k,float((Z*zs(mk-vk)).mean())))
# 二元同权重 (偶数)
Ns2=[2*N for N in Ns]
t0=time.time()
Yb=np.array([s2(N)*N*CP-R2w(N) for N in Ns2])
print("binary compute: %.1f s"%(time.time()-t0))
print("binary sanity = %.5f"%(np.sum([R2w(N) for N in Ns2])/np.sum([s2(N)*N*CP for N in Ns2])))
Zb=zs(Yb)
for k in [3]:
    Yk=np.array([s2(k*N)*k*N*CP-R2w(k*N) for N in Ns2])
    print("binary c(%d) = %+.4f"%(k,float((Zb*zs(Yk)).mean())))
