import math
from math import log, cos, pi
src=open('deficit_scale.py').read().replace('NMAX=2_000_000','NMAX=2_800_000').split('M=100001; SC=300000.0')[0]
exec(src)
M=100001; SC=300000.0
P=[cos(pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
CP=s*h/3
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def G(N):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*P[idx]
    return 2*tot/N
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
print("固定相对窗口 [N0, 1.3N0]",flush=True)
print(f"{'N0':>9} {'样本':>6} {'c(2)':>9} {'噪声':>7}",flush=True)
for N0,target in [(12000,1800),(50000,3000),(200000,3000),(1000000,2000)]:
    allN=list(range(N0,N0+int(0.3*N0)+1,2))
    if len(allN)>target:
        step=len(allN)/target
        Ns=[allN[int(i*step)] for i in range(target)]
    else:
        Ns=allN
    Z1=zs([(CP*sing(N)-G(N))/sig(N) for N in Ns])
    Z2=zs([(CP*sing(2*N)-G(2*N))/sig(2*N) for N in Ns])
    print(f"{N0:9d} {len(Ns):6d} {corr(Z1,Z2):+9.4f} {1/math.sqrt(len(Ns)):7.4f}",flush=True)
