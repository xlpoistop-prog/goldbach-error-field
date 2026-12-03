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
        u=1/3+(2/3-1/3)*i/(M-1)
        t=(u-0.5)/half
        P[i]=cos(pi*t/2)**4 if abs(t)<1 else 0.0
    h=(1/3)/(M-1); s=0.0
    for i in range(M):
        w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
    return P, s*h/3
N0=12000; cnt=8000
Ns=[N0+2*i for i in range(cnt)]
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}")
print(f"{'支撑':>16} {'c_phi':>8} {'c(2)':>8} {'c(3)':>8}")
for a in [1/3, 0.25, 0.15, 0.10, 0.05, 0.02]:
    P,CP=build(a)
    def G(N):
        tot=0.0; half=N//2
        for n in pp:
            if n>=half: break
            lm=lam.get(N-n)
            if lm:
                idx=int((n/N-1/3)*SC)
                if 0<=idx<M: tot+=lam[n]*lm*P[idx]
        return 2*tot/N
    def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
    Z1=zs([(CP*sing(N)-G(N))/sig(N) for N in Ns])
    out=[]
    for k in [2,3]:
        Z2=zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
        out.append(corr(Z1,Z2))
    print(f"[{a:.2f},{1-a:.2f}]      {CP:8.4f} {out[0]:+8.4f} {out[1]:+8.4f}")
