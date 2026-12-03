import math
from math import log, cos, pi
exec(open('deficit_scale.py').read().split('I4=0.091146')[0])
I4=0.091146
M=100001; SC=300000.0
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
def build(a):
    half=(1-2*a)/2
    P=[0.0]*M
    for i in range(M):
        u=1/3+(2/3-1/3)*i/(M-1)      # 用标准网格, 再按 u 求值
        t=(u-0.5)/half
        P[i]=cos(pi*t/2)**4 if abs(t)<1 else 0.0
    h=(1/3)/(M-1); s=0.0
    for i in range(M):
        w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
    return P, s*h/3
def makeG(P):
    def G(N):
        tot=0.0; half=N//2
        for n in pp:
            if n>=half: break
            lm=lam.get(N-n)
            if lm:
                idx=int((n/N-1/3)*SC)
                if 0<=idx<M: tot+=lam[n]*lm*P[idx]
        return 2*tot/N
    return G
N0=12000; cnt=15000
Ns=[N0+2*i for i in range(cnt)]
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}",flush=True)
for a in [1/3, 1/4, 2/5]:
    P,CP=build(a)
    G=makeG(P)
    def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
    Z1=zs([(CP*sing(N)-G(N))/sig(N) for N in Ns])
    Z2=zs([(CP*sing(2*N)-G(2*N))/sig(2*N) for N in Ns])
    print(f"  支撑[{a:.3f},{1-a:.3f}] c_phi={CP:.4f}: c(2)={corr(Z1,Z2):+.4f}",flush=True)
