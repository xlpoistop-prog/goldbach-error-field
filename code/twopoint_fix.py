import numpy as np, sys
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
f=np.fft.rfft(lam,n=n2); ac=np.fft.irfft(f*np.conj(f),n2)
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
C=ac[hh]
main_old=np.array([S(int(h)) for h in hh])*X
main_new=np.array([S(int(h))*(X-int(h)) for h in hh])
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
sel=hh*k<=H
Ck=ac[(hh*k)[sel]]
for tag,mk in [("旧 (S·X)",main_old),("新 (S·(X−h))",main_new)]:
    F=C-mk; Fk=Ck-np.array([S(int(h*k))*((X-int(h*k)) if tag.startswith("新") else X) for h in hh[sel]])
    a,b=zs(F[sel]),zs(Fk)
    print(f"k={k:2d} {tag:12s}: corr = {float((a*b).mean()):+.4f}   E[F] 量级 = {np.abs(F[sel]).mean():.3e}")
