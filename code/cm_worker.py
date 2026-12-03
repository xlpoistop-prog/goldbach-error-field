import numpy as np, sys
from math import log
N0=int(sys.argv[1]); M=int(sys.argv[2]); part=int(sys.argv[3]); NP=int(sys.argv[4])
NMAX=int(4*N0+4*M)+10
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
def G(N):
    k=np.arange(0,N//2+1)
    a=lam[0:N//2+1]*phi(k/N); b=lam[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
Ns=np.arange(N0,N0+2*M,2)[part::NP]
out=[]
for N in Ns:
    m=s2(int(N))*N*CP
    out.append((int(N), (m-G(int(N)))/m))
np.save(f'cmw_{N0}_{part}.npy',np.array(out))
print(f"part {part}/{NP} done {len(out)}",flush=True)
