import math
from math import log, cos, pi, gcd
NMAX=260000
lam={}
for i in range(2,NMAX+1):
    if i not in lam:
        if all(i%q for q in range(2,int(i**0.5)+1)):
            pk=i
            while pk<=NMAX: lam[pk]=math.log(i); pk*=i
PP=[(n,lam[n]) for n in sorted(lam)]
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
cphi=sum(phi2(1/3+i*(1/3)/200000) for i in range(200001))*((1/3)/200000)

# 先验证奇异级数归一化（无权重、全 n）
for N in [100000, 262144]:
    s=0.0
    for n,l in PP:
        if n>=N: break
        lm=lam.get(N-n)
        if lm: s+=l*lm
    print(f"N={N}: ΣΛΛ={s:.1f}  𝔖(N)·N={sing(N)*N:.1f}  比值={s/(sing(N)*N):.4f}")
print()
def stats(Na,Nb):
    Ns=list(range(Na,Nb+1,2)); E=[]
    sub=[p for p,l in PP if p<Nb//2]
    for N in Ns:
        s=0.0
        for n in sub:
            if n>=N//2: break
            lm=lam.get(N-n)
            if lm: s+=lam[n]*lm*phi2(n/N)
        E.append(cphi*sing(N)-2*s/N)
    me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
    a=[E[i] for i,N in enumerate(Ns) if N%3==0]; b=[E[i] for i,N in enumerate(Ns) if N%3!=0]
    ma=sum(a)/len(a)-me; mb=sum(b)/len(b)-me
    return len(Ns),me,sd,ma,mb,(ma-mb)/sd
print(f"{'range':>16} {'M':>5} {'sd':>9} {'3|N 偏差':>11} {'3∤N 偏差':>11} {'差/sd':>8}")
for Na,Nb in [(10000,16000),(100000,106000),(200000,206000)]:
    M,me,sd,ma,mb,d=stats(Na,Nb)
    print(f"{Na}-{Nb:>7} {M:5d} {sd:9.5f} {ma:+11.5f} {mb:+11.5f} {d:+8.3f}")
