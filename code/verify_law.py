import sys, numpy as np
from math import log
N0=int(sys.argv[1]); M=int(sys.argv[2]); KMAX=int(sys.argv[3])
NMAX=KMAX*2*(N0+2*M)+10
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
def Y(N):
    k=np.arange(0,N//2+1)
    a=lam[0:N//2+1]*phi(k/N); b=lam[N-k]*phi((N-k)/N)
    return s2(N)*N*CP-(2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1]))
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=np.array([N0+2*i for i in range(M)])
Y1=zs(np.array([Y(int(N)) for N in Ns]))
cs=[]
for k in range(2,KMAX+1):
    cs.append(float((Y1*zs(np.array([Y(int(k*N)) for N in Ns]))).mean()))
cs=np.array(cs); ks=np.arange(2,KMAX+1)
def om(k):
    n=int(k); d=2; s=0; sq=True
    while d*d<=n:
        if n%d==0:
            s+=1
            if n%(d*d)==0: sq=False
            while n%d==0: n//=d
        d+=1
    if n>1: s+=1
    return s,sq
mu=np.array([ ((-1)**om(k)[0]) if om(k)[1] else 0 for k in ks])
om_=np.array([om(k)[0] for k in ks])
best=None
for a in np.arange(0.05,0.45,0.0005):
    pred=mu*(a**om_); e=((cs-pred)**2).sum()
    if best is None or e<best[0]: best=(e,a)
a=best[1]; pred=mu*(a**om_)
res=cs-pred
print(f"N0={N0:7d} M={M:5d} KMAX={KMAX:2d}  alpha={a:.4f}  R={np.corrcoef(pred,cs)[0,1]:.3f}  "
      f"rms={np.sqrt((res**2).mean()):.4f}  noise={1/np.sqrt(M):.4f}  "
      f"sqfree_rms={np.sqrt((res[mu!=0]**2).mean()):.4f}  nonsq_mean={res[mu==0].mean():+.4f}")
np.save(f'c_{N0}.npy',cs)
