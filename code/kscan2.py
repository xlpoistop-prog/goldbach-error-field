import math
exec(open('kscan.py').read().split('N0=20000')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zser(vals): 
    m=sum(vals)/len(vals); sd=math.sqrt(sum((x-m)**2 for x in vals)/len(vals))
    return [(x-m)/sd for x in vals]
N0=20000; cnt=900
Ns=[N0+2*i for i in range(cnt)]
E=[err(N) for N in Ns]
# 模型归一化
Z1=zser([err(N)/sig(N) for N in Ns])
# 对照: 完全随机重排 Z1 的零分布
import random
random.seed(5)
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
print(f"{'k':>3} {'r(kN)':>8} {'r(kN+2)':>9} {'r(kN)/对照':>11}")
for k in [2,3,4,5,6,7,8,9,10,12,15]:
    if k*max(Ns)>NMAX-2: continue
    Zk=zser([err(k*N)/sig(k*N) for N in Ns])
    Zs=zser([err(k*N+2)/sig(k*N+2) for N in Ns])
    r=corr(Z1,Zk); rs=corr(Z1,Zs)
    print(f"{k:3d} {r:+8.4f} {rs:+9.4f} {r-rs:+11.4f}")
print("\n零分布 (打乱 Z1, k=2, 200 次):")
Zk=zser([err(2*N)/sig(2*N) for N in Ns])
null=[]
for b in range(200):
    p=Z1[:]; random.shuffle(p); null.append(corr(p,Zk))
m=sum(null)/len(null); sd=math.sqrt(sum((x-m)**2 for x in null)/len(null))
print(f"  mean={m:+.4f} sd={sd:.4f}")
EOF=False
