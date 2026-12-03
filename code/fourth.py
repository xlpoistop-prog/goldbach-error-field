# [NO RESULT] 支撑区间选择使 lhs 恒为 0，未检验任何恒等式。
import math, cmath
from math import log, pi
X0,X1=2000,4000
sv=bytearray([1])*(X1+1); sv[0]=sv[1]=0
for i in range(2,int(X1**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,X1+1,i)))
lam={}
for p in (i for i in range(2,X1+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=X1: lam[pk]=lp; pk*=p
ns=[n for n in lam if X0<=n<=X1]
# R(N) = sum_{n+m=N} Lambda Lambda,  n,m in [X0,X1]
R={}
for n in ns:
    for m in ns:
        N=n+m; R[N]=R.get(N,0.0)+lam[n]*lam[m]
p=2
lhs=sum(R[N]*R.get(p*N,0.0) for N in R)
# 右边: Xeff * ∫|S(b)|^2|S(pb)|^2 db, 用网格
K=8192
def S(b):
    return sum(lam[n]*cmath.exp(2j*pi*n*b) for n in ns)
val=0.0
for k in range(K):
    b=k/K
    s1=S(b); s2=S((p*b)%1)
    val+=abs(s1)**2*abs(s2)**2
val/=K
print(f"直接求和 Σ_N R(N)R(2N) = {lhs:.1f}")
print(f"右边 Σ_N 1 × ∫ = {val:.1f}   （Σ_N 的个数 ≈ {max(R)-min(R)+1}）")
print(f"比值 = {lhs/val:.4f}")
