import math
from math import log, cos, pi
exec(open('deficit_scale.py').read().split('I4=0.091146')[0])
I4=0.091146
M=100001; SC=300000.0
P=[cos(pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
CP=s*h/3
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
N0=12000; cnt=12000
Ns=[N0+2*i for i in range(cnt)]
Z={}
for k in [1,2,3,4,6,8,12]:
    Z[k]=zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}")
print("比率 4  (f(4) 应一致):")
print(f"  corr(Y(N), Y(4N))  = {corr(Z[1],Z[4]):+.4f}")
print(f"  corr(Y(2N),Y(8N))  = {corr(Z[2],Z[8]):+.4f}")
print("比率 6  (f(6) 应一致):")
print(f"  corr(Y(N), Y(6N))  = {corr(Z[1],Z[6]):+.4f}")
print(f"  corr(Y(2N),Y(12N)) = {corr(Z[2],Z[12]):+.4f}")
