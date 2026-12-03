import math
from math import log
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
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
for k in [2,3,6]:
    Zk=zs([(CPHI*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
    res[k]=corr(Z1,Zk)
    print(f"  k={k}: c = {res[k]:+.4f}",flush=True)
print(f"\nc(2)c(3) = {res[2]*res[3]:+.4f}")
print(f"模型A(乘性)预测 c(6)={res[2]*res[3]:+.4f}   模型B预测 c(6)=0")
print(f"实测 c(6) = {res[6]:+.4f}")
