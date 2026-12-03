import sys, numpy as np
from math import log
k=int(sys.argv[1]); X=600000
sv=np.ones(X+1,dtype=bool); sv[:2]=False
for i in range(2,int(X**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(X+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=X: lam[pk]=lp; pk*=int(p)
n2=1<<(2*X-1).bit_length()
f=np.fft.rfft(lam,n=n2); ac=np.fft.irfft(f*np.conj(f),n2)[:X//2+1]
pr=[i for i in range(2,200000) if all(i%q for q in range(2,int(i**0.5)+1))]
C2=1.0
for p in pr:
    if p>2: C2*=(1-1/(p-1)**2)
def S(h):
    s=2*C2; n=h; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
H=X//2; hh=np.arange(2,H+1,2)
F=ac[hh]-np.array([S(int(h)) for h in hh])*X
def det(v,w=201):
    sm=np.convolve(v,np.ones(w)/w,'same'); return v-sm
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
sel=hh*k<=H
a=zs(det(F)[sel]); b=zs(det(ac[(hh*k)[sel]]-np.array([S(int(h*k)) for h in hh[sel]])*X))[0]
bb=zs(det(ac[(hh*k)[sel]]-np.array([S(int(h*k)) for h in hh[sel]])*X))
h=len(a)//2
za=zs(det(F)[sel]); 
print(f"k={k:2d} 去趋势 corr = {float((za*bb).mean()):+.4f}   分半=({float((za[:h]*bb[:h]).mean()):+.3f},{float((za[h:]*bb[h:]).mean()):+.3f})")
