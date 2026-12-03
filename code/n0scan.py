# [BUGGY] 计算的是 eps(LAG*N)，即乘性相关 c(LAG)，不是加法滞后 LAG 的自相关。
# 它曾被我用来读'记忆随 N0 的开关'，那个读法已撤回。正确的滞后扫描见 acf_table.py。
import numpy as np, sys
from math import log
N0=int(sys.argv[1]); M=2000; LAG=210
NMAX=int(LAG*(N0+2*M))+10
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
def s2(n0):
    s=2*C2; n=n0; d=2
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
def eps(N):
    m=s2(N)*N*CP; return (m-G(N))/m
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=np.arange(N0,N0+2*M,2)
e1=zs(np.array([eps(int(N)) for N in Ns]))
ek=zs(np.array([eps(LAG*int(N)) for N in Ns]))
print(f"N0={N0:6d}  ACF(210)={float((e1*ek).mean()):+.4f}",flush=True)
