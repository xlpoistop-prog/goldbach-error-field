import math
from math import log
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=12000; cnt=30000
Ns=[N0+2*i for i in range(cnt)]
print("主序列...",flush=True)
Z1=zs([(CPHI*sing(N)-G(N))/sig(N) for N in Ns])
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}",flush=True)
# (1) 分位检验 k=2
Z2=zs([(CPHI*sing(2*N)-G(2*N))/sig(2*N) for N in Ns])
order=sorted(range(cnt), key=lambda i: Z1[i])
Q=10; nq=cnt//Q
print("\n分位检验: E[Y(2N) | Y(N) 十分位]",flush=True)
print(f"{'分位':>4} {'Y(N) 均值':>10} {'Y(2N) 均值':>11}")
for q in range(Q):
    idx=order[q*nq:(q+1)*nq] if q<Q-1 else order[q*nq:]
    print(f"{q+1:4d} {sum(Z1[i] for i in idx)/len(idx):+10.3f} {sum(Z2[i] for i in idx)/len(idx):+11.3f}",flush=True)
# (2)(3) 更多 k
print("\n更多 k:",flush=True)
res={}
for k in [2,7,8,11,21]:
    Zk=zs([(CPHI*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
    res[k]=corr(Z1,Zk)
    print(f"  k={k:2d} (ω={1 if k in (2,7,8,11) else 2}): c = {res[k]:+.4f}",flush=True)
print(f"\nc(21) = {res[21]:+.4f}   c(3)c(7) 预测 ≈ {(-0.1296)*(-0.1568):+.4f}",flush=True)
