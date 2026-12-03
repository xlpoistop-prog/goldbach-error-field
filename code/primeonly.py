import math
from math import log
exec(open('deficit_scale.py').read().split('I4=0.091146')[0])
I4=0.091146
primes=[n for n in pp if all(n%q for q in range(2,int(n**0.5)+1))]
lamP={p:log(p) for p in primes}
M=100001; SC=300000.0
P=[math.cos(math.pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
CP=s*h/3
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
def GP(N):
    tot=0.0; half=N//2
    for n in primes:
        if n>=half: break
        lm=lamP.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lamP[n]*lm*P[idx]
    return 2*tot/N
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
N0=12000; cnt=15000
Ns=[N0+2*i for i in range(cnt)]
print(f"只数素数 (无素幂), M={cnt}",flush=True)
Z1=zs([(CP*sing(N)-GP(N))/sig(N) for N in Ns])
for k in [2,3]:
    Z2=zs([(CP*sing(k*N)-GP(k*N))/sig(k*N) for N in Ns])
    print(f"  c({k}) = {corr(Z1,Z2):+.4f}",flush=True)
