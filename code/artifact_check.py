import math
from math import log, sqrt
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=12000; cnt=3000
Ns=[N0+2*i for i in range(cnt)]
Eraw=[CPHI*sing(N)-G(N) for N in Ns]
print("检查 1: 误差与 sqrt(S) 的相关")
mS=zs([sqrt(sing(N)) for N in Ns])
print("  corr(e, sqrt(S)) = %+.4f"%corr(zs(Eraw),mS))
print("  corr(e/sigma, sqrt(S)) = %+.4f"%corr(zs([Eraw[i]/sig(Ns[i]) for i in range(cnt)]),mS))
# 回归掉 sqrt(S)
def resid(y,x):
    n=len(y); mx=sum(x)/n; my=sum(y)/n
    b=sum((x[i]-mx)*(y[i]-my) for i in range(n))/sum((x[i]-mx)**2 for i in range(n))
    a=my-b*mx
    return [y[i]-a-b*x[i] for i in range(n)]
x=[sqrt(sing(N)) for N in Ns]
Z_sig=zs([Eraw[i]/sig(Ns[i]) for i in range(cnt)])
Z_const=zs(Eraw)
Z_reg=zs(resid(Z_sig,x))
print("\n检查 2: 三种归一化下的 c(k)")
print(f"{'k':>3} {'σ(N) 归一化':>12} {'常数归一化':>11} {'回归√𝔖后':>11}")
for k in [2,3,4,6,9,12]:
    E2=[CPHI*sing(k*N)-G(k*N) for N in Ns]
    c1=corr(Z_sig, zs([E2[i]/sig(k*Ns[i]) for i in range(cnt)]))
    c2=corr(Z_const, zs(E2))
    y2=[E2[i]/sig(k*Ns[i]) for i in range(cnt)]
    c3=corr(Z_reg, zs(resid(y2,[sqrt(sing(k*N)) for N in Ns])))
    print(f"{k:3d} {c1:+12.4f} {c2:+11.4f} {c3:+11.4f}")
