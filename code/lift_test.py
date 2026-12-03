import math
from math import log, cos, pi, gcd
N0,N1=10000,20000
lam={}
for i in range(2,N1+2):
    if i not in lam:
        if all(i%q for q in range(2,int(i**0.5)+1)):
            pk=i
            while pk<=N1+1:
                lam[pk]=math.log(i); pk*=i
PP=[(n,lam[n]) for n in sorted(lam) if n>=2]
C2=1.0
for p in range(3,200000):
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
HALF=1.0/6.0
def phi2(u):
    t=(u-0.5)/HALF
    return 0.0 if abs(t)>=1 else cos(pi*t/2)**8
cphi=sum(phi2((1/3)+i*(1/3)/400000) for i in range(400001))*((1/3)/400000)
import math as m
def omega(N):
    c=0; n=N; d=2
    while d*d<=n:
        if n%d==0:
            c+=1
            while n%d==0: n//=d
        d+=1
    if n>1: c+=1
    return c
Ns=list(range(N0,N1+1,2))
E=[];W=[];SS=[]
for N in Ns:
    s=0.0
    for n,l in PP:
        if n>=N//2: break
        if gcd(n,N)!=1: continue
        mm=N-n
        lm=lam.get(mm)
        if lm: s+=l*lm*phi2(n/N)
    G=2*s/N
    E.append(cphi*sing(N)-G); W.append(omega(N)); SS.append(sing(N))
me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
Z=[(x-me)/sd for x in E]
print(f"M={len(Ns)}  mean={me:+.5f}  sd={sd:.5f}")
print(f"skew={sum(z**3 for z in Z)/len(Z):+.3f}  kurt={sum(z**4 for z in Z)/len(Z):.3f} (正态=3)  max|z|={max(abs(z) for z in Z):.2f}")
print("\n自相关 (lag 单位 = 2, 噪声水平 ~%.3f):"%(1/len(Z)**0.5))
for lag in [1,2,3,5,8,13,21,34]:
    c=sum(Z[i]*Z[i+lag] for i in range(len(Z)-lag))/(len(Z)-lag)
    print(f"  lag {lag:3d}: {c:+.4f}")
om=[omega(N) for N in Ns]
mo=sum(om)/len(om); sdo=(sum((x-mo)**2 for x in om)/len(om))**0.5
cov=sum((Z[i])*((om[i]-mo)/sdo) for i in range(len(Z)))/len(Z)
print(f"\ncorr(误差, ω(N)) = {cov:+.4f}")
