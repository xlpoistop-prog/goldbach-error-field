import math
from math import log, cos, pi, gcd
exec(open('lift_test.py').read().split('Ns=list')[0])
Ns=list(range(N0,N1+1,2))
E=[];SS=[]
for N in Ns:
    s=0.0
    for n,l in PP:
        if n>=N//2: break
        if gcd(n,N)!=1: continue
        lm=lam.get(N-n)
        if lm: s+=l*lm*phi2(n/N)
    E.append(cphi*sing(N)-2*s/N); SS.append(sing(N))
me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
Z=[(x-me)/sd for x in E]
print(f"总体: mean={me:+.5f} sd={sd:.5f}  (sd/sing 均值 = {sd/(sum(SS)/len(SS)):.5f})")
print("\n按小素数可分性分组:")
for p in [3,5,7,11,13]:
    a=[Z[i] for i,N in enumerate(Ns) if N%p==0]
    b=[Z[i] for i,N in enumerate(Ns) if N%p!=0]
    if a and b:
        print(f"  p={p:3d}:  可整除 mean={sum(a)/len(a):+.3f} (n={len(a)})   不可整除 mean={sum(b)/len(b):+.3f}")
print("\n按 ω(N) 分组:")
from collections import defaultdict
g=defaultdict(list)
for i,N in enumerate(Ns): g[omega(N)].append(Z[i])
for k in sorted(g): print(f"  ω={k}: mean={sum(g[k])/len(g[k]):+.3f} (n={len(g[k])})")
print("\n全自相关 lag 1..60 (噪声 ~%.3f):"%(1/len(Z)**0.5))
out=[]
for lag in range(1,61):
    c=sum(Z[i]*Z[i+lag] for i in range(len(Z)-lag))/(len(Z)-lag)
    out.append((lag,c))
big=[(l,c) for l,c in out if abs(c)>3/len(Z)**0.5]
print("  超过 3σ 的:", ", ".join(f"lag{l}(ΔN={2*l}) {c:+.3f}" for l,c in big))
