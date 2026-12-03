import sys, numpy as np
from math import log
N0=int(sys.argv[1]); M=int(sys.argv[2]); KIND=sys.argv[3]
NMAX=6*(N0+2*M)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
if KIND=='LAM':
    f=np.zeros(NMAX+1)
    for p in np.nonzero(sv)[0]:
        pk=int(p); lp=log(int(p))
        while pk<=NMAX: f[pk]=lp; pk*=int(p)
else:                       # |mu| : 平方自由指示
    f=np.ones(NMAX+1)
    for p in np.nonzero(sv)[0]:
        p2=int(p)*int(p)
        if p2>NMAX: break
        f[p2::p2]=0.0
    f[0]=0.0
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
def C(N):
    k=np.arange(0,N//2+1)
    a=f[0:N//2+1]*phi(k/N); b=f[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=np.array([N0+2*i for i in range(M)])
C1=np.array([C(int(N)) for N in Ns])
def smooth(v,w=401):
    ker=np.ones(w)/w
    return np.convolve(v,ker,'same')
R1=C1-smooth(C1)
Z1=zs(R1)
out=[]
for k in [2,3]:
    Ck=np.array([C(int(k*N)) for N in Ns])
    Rk=Ck-smooth(Ck)
    out.append(f"c({k})={float((Z1*zs(Rk)).mean()):+.4f}")
print(f"{KIND:4s} N0={N0} M={M}  "+"  ".join(out)+f"   均值={C1.mean():.1f}",flush=True)
