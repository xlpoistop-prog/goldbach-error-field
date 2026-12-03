import numpy as np, sys
from math import log, cos, pi
exec(open('deficit_scale.py').read().split('I4=0.091146')[0])
I4=0.091146
M=100001
def build(a):
    u=a+(1-2*a)*np.arange(M)/(M-1)
    P=np.cos(np.pi*(u-0.5)/((1-2*a)/2)/2)**4          # cos^4 on [a,1-a]
    h=(1-2*a)/(M-1)
    w=np.ones(M); w[1:-1:2]=4; w[2:-1:2]=2
    return P, float(np.sum(w*P)*h/3)
N0=12000; cnt=4000
Ns=[N0+2*i for i in range(cnt)]
print(f"{'a':>5} {'c_φ(新)':>9} {'c(2)':>9} {'c(3)':>9}")
for a in [1/3,0.25,0.15,0.10,0.05,0.02]:
    P,CP=build(a)
    def G(N):
        tot=0.0; half=N//2
        for n in pp:
            if n>=half: break
            lm=lam.get(N-n)
            if lm:
                idx=int((n/N-a)/((1-2*a)/(M-1))+0.5)
                if 0<=idx<M: tot+=lam[n]*lm*P[idx]
        return 2*tot/N
    def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
    def zs(v):
        m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
    Z1=zs([(CP*sing(N)-G(N))/sig(N) for N in Ns])
    out=[]
    for k in [2,3]:
        Z2=zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
        out.append(sum(x*y for x,y in zip(Z1,Z2))/len(Z1))
    print(f"{a:5.2f} {CP:9.5f} {out[0]:+9.4f} {out[1]:+9.4f}",flush=True)
