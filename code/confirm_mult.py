import math
from math import log
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0].replace('NMAX=2_000_000','NMAX=2_600_000'))
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=12000; cnt=40000
Ns=[N0+2*i for i in range(cnt)]
print("主序列...",flush=True)
Z1=zs([(CPHI*sing(N)-G(N))/sig(N) for N in Ns])
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}",flush=True)
res={}
for k in [2,3,5,10,15,25]:
    Zk=zs([(CPHI*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
    res[k]=corr(Z1,Zk)
    print(f"  k={k:2d}: c = {res[k]:+.4f}",flush=True)
print("\n乘性检验:")
for (a,b,ab) in [(2,5,10),(3,5,15),(5,5,25)]:
    print(f"  c({ab}) = {res[ab]:+.4f}   c({a})c({b}) = {res[a]*res[b]:+.4f}   差 {res[ab]-res[a]*res[b]:+.4f}")
