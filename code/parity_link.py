import math
from math import log
exec(open('deficit_scale.py').read().split('I4=0.091146')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
# 筛出 Omega (计重数) 和 mu
NMAX2=320000
Om=[0]*(NMAX2+1); mu=[1]*(NMAX2+1)
spf=list(range(NMAX2+1))
for i in range(2,NMAX2+1):
    if spf[i]==i:
        for j in range(i,NMAX2+1,i):
            if spf[j]==j: spf[j]=i
for n in range(2,NMAX2+1):
    m=n; om=0; squarefree=True
    while m>1:
        p=spf[m]; c=0
        while m%p==0: m//=p; c+=1
        om+=c
        if c>1: squarefree=False
    Om[n]=om
    mu[n]=0 if not squarefree else (-1)**om
N0=12000; cnt=20000
Ns=[N0+2*i for i in range(cnt)]
print("计算 Y(N)...",flush=True)
Y=[(CPHI*sing(N)-G(N))/sig(N) for N in Ns]
Z=zs(Y)
lv=[(-1)**Om[N] for N in Ns]
muN=[mu[N] for N in Ns]
print(f"M={cnt}  噪声≈{1/math.sqrt(cnt):.4f}")
print(f"\ncorr( Y(N), λ(N) )  = {corr(Z, zs(lv)):+.4f}")
sq=[i for i in range(cnt) if muN[i]!=0]
print(f"corr( Y(N), μ(N) )  (只用 squarefree, n={len(sq)}) = {corr(zs([Y[i] for i in sq]), zs([muN[i] for i in sq])):+.4f}")
# 归一化和检验
S=sum(l*y for l,y in zip(lv,Y))
print(f"\nΣ λ(N)Y(N) / √M = {S/math.sqrt(cnt):+.3f}   (随机预期 sd≈1)")
S2=sum(m*y for m,y in zip(muN,Y))
print(f"Σ μ(N)Y(N) / √M = {S2/math.sqrt(cnt):+.3f}")
# 分尺度
for N0b in [100000, 300000]:
    Nsb=[N0b+2*i for i in range(4000)]
    Yb=[(CPHI*sing(N)-G(N))/sig(N) for N in Nsb]
    lb=[(-1)**Om[N] for N in Nsb]
    print(f"N0={N0b}: corr(Y,λ) = {corr(zs(Yb),zs(lb)):+.4f}   ΣλY/√M = {sum(a*b for a,b in zip(lb,Yb))/math.sqrt(4000):+.3f}")
