import math, random
exec(open('kscan2.py').read().split('print(f"{')[0])
PR=[3,5,7,11,13]
def cls(N):
    v=0
    for i,p in enumerate(PR):
        if N%p==0: v|=1<<i
    return v
N0=20000; cnt=5000
Ns=[N0+2*i for i in range(cnt)]
print("计算中...",flush=True)
E=[err(N)/sig(N) for N in Ns]
from collections import defaultdict
g=defaultdict(list)
for N,e in zip(Ns,E): g[cls(N)].append(e)
mu={c:sum(v)/len(v) for c,v in g.items()}
R=[E[i]-mu[cls(Ns[i])] for i in range(cnt)]
def zs(v): 
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
Z1=zs(R)
print(f"样本 {cnt}, 类别数 {len(g)}, 每类平均 {cnt/len(g):.0f}")
print(f"{'k':>3} {'原始 r':>8} {'交互扣局部后 r':>16}")
for k in [2,3,5,11,6,10]:
    if k*max(Ns)>NMAX-2: continue
    Ek=[err(k*N)/sig(k*N) for N in Ns]
    Zk=zs(Ek)
    r0=sum(a*b for a,b in zip(zs(E),zs(Ek)))/len(E)   # 原始（未去类均值）
    gk=defaultdict(list)
    for N,e in zip(Ns,Ek): gk[cls(N)].append(e)     # 用 N 的类, 因为类结构来自 N
    mk={c:sum(v)/len(v) for c,v in gk.items()}
    Rk=[Ek[i]-mk[cls(Ns[i])] for i in range(cnt)]
    Zk2=zs(Rk)
    r1=sum(a*b for a,b in zip(Z1,Zk2))/len(Z1)
    print(f"{k:3d} {r0:+8.4f} {r1:+16.4f}")
