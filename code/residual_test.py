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
N0=12000; cnt=15000
Ns=[N0+2*i for i in range(cnt)]
Z={}
for k in [1,2,3,4,6]:
    Z[k]=zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
c={k:corr(Z[1],Z[k]) for k in [2,3,4,6]}
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}")
print(f"载荷: c(2)={c[2]:+.4f} c(3)={c[3]:+.4f} c(4)={c[4]:+.4f} c(6)={c[6]:+.4f}")
eps={k:[Z[k][i]-c[k]*Z[1][i] for i in range(cnt)] for k in [2,3,4,6]}
print("\n残差方差 (应 = 1−c²):")
for k in [2,3,4,6]:
    v=sum(x*x for x in eps[k])/cnt
    print(f"  k={k}: var={v:.4f}   1−c²={1-c[k]**2:.4f}")
print("\n残差互相关 (单因子模型预测 ≈ 0):")
ks=[2,3,4,6]
for i in range(len(ks)):
    for j in range(i+1,len(ks)):
        a,b=ks[i],ks[j]
        print(f"  corr(ε_{a}, ε_{b}) = {corr(zs(eps[a]),zs(eps[b])):+.4f}")
