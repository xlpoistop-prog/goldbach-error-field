import math
from math import log, cos, pi
src=open('deficit_scale.py').read().replace('NMAX=2_000_000','NMAX=3_300_000').split('M=100001; SC=300000.0')[0]
exec(src)
M=100001; SC=300000.0
P=[cos(pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
CP=s*h/3
def G(N):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*P[idx]
    return 2*tot/N
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
for N0,cnt in [(100000,3000),(1000000,2000)]:
    Ns=[N0+2*i for i in range(cnt)]
    Z1=zs([(CP*sing(N)-G(N))/sig(N) for N in Ns])
    out=[]
    for k in [2,3]:
        Zk=zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
        out.append(f"k={k}:{corr(Z1,Zk):+.4f}")
    print(f"N0={N0:8d} M={cnt}: " + "  ".join(out),flush=True)
