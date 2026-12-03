import numpy as np
from math import log
NMAX=60000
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
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
N0=12000; M=4000
Ns=np.arange(N0,N0+2*M,2)
eps=np.array([(s2(int(N))*N*CP-G(int(N)))/(s2(int(N))*N*CP) for N in Ns])
eps2=np.array([(s2(2*int(N))*2*N*CP-G(2*int(N)))/(s2(2*int(N))*2*N*CP) for N in Ns])
print(f"原始 c(2) = {float((zs(eps)*zs(eps2)).mean()):+.4f}")
for mod in [2,6,30,210,2310]:
    if mod>2*M+2: print(f"mod {mod}: 窗口不够"); continue
    a=eps.copy(); b=eps2.copy()
    for m in range(mod):
        sel=(Ns%mod)==m; sel2=((2*Ns)%mod)==m
        if sel.sum()<3 or sel2.sum()<3: continue
        a[sel]-=a[sel].mean(); b[sel2]-=b[sel2].mean()
    print(f"扣掉 N mod {mod:4d} 的类均值后: c(2) = {float((zs(a)*zs(b)).mean()):+.4f}")
# 只用同一余数类 (N 与 2N 同 mod 2310)
for mod in [210,2310]:
    sel=((Ns%mod)==((2*Ns)%mod))
    if sel.sum()<50: print(f"mod {mod}: 同类样本 {sel.sum()} 太少"); continue
    print(f"只用 (N ≡ 2N mod {mod}) 的 {sel.sum()} 个样本: c(2) = {float((zs(eps[sel])*zs(eps2[sel])).mean()):+.4f}")
