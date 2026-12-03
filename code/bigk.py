import math
from math import log
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=12000; cnt=3000
Ns=[N0+2*i for i in range(cnt)]
print("计算主序列...",flush=True)
Z1=zs([(CPHI*sing(N)-G(N))/sig(N) for N in Ns])
print(f"M={cnt}, 噪声≈{1/math.sqrt(cnt):.3f}",flush=True)
res={}
for k in [2,3,4,5,6,7,8,9,10,11,12,15]:
    Zk=zs([(CPHI*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
    res[k]=corr(Z1,Zk)
    print(f"  k={k:2d}: c = {res[k]:+.4f}",flush=True)
import json
json.dump(res, open('ck.json','w'))
print("\n因子分解检验:")
for k in [6,10,12,15]:
    if k in res:
        ps={6:(2,3),10:(2,5),12:(3,4),15:(3,5)}[k]
        a,b=ps
        pred=res.get(a,0)*res.get(b,0)
        print(f"  c({k}) = {res[k]:+.4f}   c({a})c({b}) = {pred:+.4f}   差 {res[k]-pred:+.4f}")
