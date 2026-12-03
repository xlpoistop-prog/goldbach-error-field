import math
from math import log, cos, pi
NMAX=60000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
lam={}
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
C2=1.0
for p in (i for i in range(3,100000)):
    if all(p%q for q in range(2,int(p**0.5)+1)): C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
M=100001; SC=300000.0
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
def ph(u):
    i=int((u-1/3)*SC)
    return PHI2[i] if 0<=i<M else 0.0
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
N0=20000; M_=12; p=2
tot4=0.0; totmm=0.0; deg={}
for N in range(N0,N0+2*M_,2):
    lo1,hi1=N/3,2*N/3; lo2,hi2=p*N/3,2*p*N/3
    A=[(n,lam[n]) for n in lam if lo1<n<hi1]
    B=[(n,lam[n]) for n in lam if lo2<n<hi2]
    S=0.0; D={}
    for n,a in A:
        m=N-n
        if m not in lam: continue
        w1=ph(n/N)*ph(m/N)
        for nn,b in B:
            mm=p*N-nn
            if mm not in lam: continue
            t=a*lam[m]*b*lam[mm]*w1*ph(nn/(p*N))*ph(mm/(p*N))
            S+=t
            if nn==n: D['n=n\'' ]=D.get("n=n'",0.0)+t
            elif nn==m: D["n'=m"]=D.get("n'=m",0.0)+t
    tot4+=S/(N*p*N)
    totmm+=CPHI*sing(N)*CPHI*sing(p*N)
    for k,v in D.items(): deg[k]=deg.get(k,0.0)+v/(N*p*N)
d1=deg.get("n=n'",0.0); d2=deg.get("n'=m",0.0)
print("N0=%d, 12 个偶数, p=%d"%(N0,p))
print("Sigma 四重和/(N*pN) = %.6f"%tot4)
print("Sigma main*main    = %.6f"%totmm)
print("比值 = %.6f"%(tot4/totmm))
print("退化类 n'=n 贡献 = %.6f"%d1)
print("退化类 n'=m 贡献 = %.6f"%d2)
print("退化类合计 = %.6f (%.2f%% of total)"%(d1+d2,100*(d1+d2)/tot4))
