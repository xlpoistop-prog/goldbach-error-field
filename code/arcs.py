import numpy as np
from math import log
N0=8000; M=900; k=2; Q=64
NMAX=k*(N0+2*M)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
J=1<<17
def bestrat(a,Q):
    # 连分数, 返回 (q, delta)
    x=a; p0,p1=0,1; q0,q1=1,0
    best=None
    for _ in range(60):
        fl=int(np.floor(x))
        p2=fl*p1+p0; q2=fl*q1+q0
        if q2>Q: break
        p0,p1=p1,p2; q0,q1=q1,q2
        if q2>0:
            d=abs(a-p2/q2)
            if best is None or d<best[1]: best=(q2,d)
        rem=x-fl
        if rem==0: break
        x=1.0/rem
    if best is None:
        # q=1 近似
        best=(1,abs(a-round(a)))
    return best
js=np.arange(J//2+1); al=js/J
cls=np.zeros(len(js),dtype=int); qs=np.zeros(len(js),dtype=int)
for i,a in enumerate(al):
    q,d=bestrat(float(a),Q)
    qs[i]=q
    cls[i]=1 if (q>=1 and d<=1.0/(q*N0)) else 0
print("major bins:",cls.sum(),"minor bins:",len(cls)-cls.sum(),flush=True)
print("q 分布 (前):",np.bincount(qs[cls==0])[1:12],flush=True)
def contrib(N):
    n=np.arange(N+1); u=n/N
    w=np.where((u>0)&(u<1),16*u*u*(1-u)*(1-u),0.0)
    S=np.fft.rfft(lam[:N+1]*w,J)
    c=(2.0/J)*np.real(S*S*np.exp(2j*np.pi*js*N/J)); c[0]/=2; c[-1]/=2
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
Ns=[N0+2*i for i in range(M)]
maj=np.zeros(M); tot=np.zeros(M)
for idx,N in enumerate(Ns):
    c=contrib(N); tot[idx]=c.sum(); maj[idx]=c[cls==1].sum()
main=np.array([s2(N)*N*CP for N in Ns])
print(f"\n主项检查: major sum / main = {maj.sum()/main.sum():.4f}")
print(f"         major 与 main 的相关 = {np.corrcoef(maj,main)[0,1]:.4f}")
print(f"         误差 = main-tot, std={ (main-tot).std():.3f}")
print(f"         minor 部分 = tot-maj, std={ (tot-maj).std():.3f}")
print(f"         (main-maj) std = {(main-maj).std():.3f}")
