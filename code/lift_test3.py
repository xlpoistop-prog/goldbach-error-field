import math
from math import log, cos, pi, gcd
exec(open('lift_test.py').read().split('Ns=list')[0])
Ns=list(range(N0,N1+1,2))
res={}
for tag in ['restricted','all']:
    E=[]
    for N in Ns:
        s=0.0
        for n,l in PP:
            if n>=N//2: break
            if tag=='restricted' and gcd(n,N)!=1: continue
            lm=lam.get(N-n)
            if lm: s+=l*lm*phi2(n/N)
        E.append(cphi*sing(N)-2*s/N)
    res[tag]=E
for tag,E in res.items():
    me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
    Z=[(x-me)/sd for x in E]
    print(f"\n[{tag}] mean={me:+.5f} sd={sd:.5f}")
    for p in [3,5,7]:
        a=[Z[i] for i,N in enumerate(Ns) if N%p==0]; b=[Z[i] for i,N in enumerate(Ns) if N%p!=0]
        print(f"   p={p}: 可整除 {sum(a)/len(a):+.3f}   不可 {sum(b)/len(b):+.3f}   差 {sum(a)/len(a)-sum(b)/len(b):+.3f}")
    c3=[E[i] for i,N in enumerate(Ns) if N%3==0]; c3n=[E[i] for i,N in enumerate(Ns) if N%3!=0]
    print(f"   绝对偏差: {sum(c3)/len(c3):+.6f} vs {sum(c3n)/len(c3n):+.6f}")
