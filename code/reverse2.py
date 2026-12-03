import math, random
from math import log, cos, pi
exec(open('reverse.py').read().split('N0=20000')[0])
def G(N):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
    return 2*tot/N
N0=20000; CNT=1400
E=[CPHI*sing(N)-G(N) for N in (N0+2*i for i in range(CNT))]
def emp(Z):
    m=sum(Z)/len(Z); sd=math.sqrt(sum((x-m)**2 for x in Z)/len(Z))
    return [(x-m)/sd for x in Z],m,sd
Z1,_,_=emp(E)
Nlist=[N0+2*i for i in range(CNT)]
cov={}
for k in [2,3,4]:
    Ek=[CPHI*sing(k*N)-G(k*N) for N in Nlist]
    Zk,_,_=emp(Ek)
    r=sum(a*b for a,b in zip(Z1,Zk))/len(Z1)
    cov[k]=r
print("经验归一化后的乘性关联:")
for k,r in cov.items(): print(f"  corr(z(N), z({k}N)) = {r:+.4f}   (噪声 {1/math.sqrt(CNT):.4f})")
# 对照: 随机配对
random.seed(11)
random.shuffle(Nlist)
Ek=[CPHI*sing(3*N)-G(3*N) for N in Nlist]
Zk,_,_=emp(Ek)
r=sum(a*b for a,b in zip(Z1,Zk))/len(Z1)
print(f"\n对照（打乱配对, k=3）: r = {r:+.4f}")
# 对照: 邻近 lag
for lag in [1,2,5]:
    r=sum(Z1[i]*Z1[i+lag] for i in range(CNT-lag))/(CNT-lag)
    print(f"对照（lag {lag} 自相关）: r = {r:+.4f}")
