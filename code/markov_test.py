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
KS=[1,2,3,4,6]
Z={k:zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns]) for k in KS}
n=len(KS)
Cm=[[corr(Z[a],Z[b]) for b in KS] for a in KS]
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}")
print("相关矩阵:")
print("      " + "".join(f"{k:>9d}" for k in KS))
for i,a in enumerate(KS):
    print(f"{a:>4d}  " + "".join(f"{Cm[i][j]:+9.4f}" for j in range(n)))
# 求逆
A=[row[:]+[1.0 if i==j else 0.0 for j in range(n)] for i,row in enumerate(Cm)]
for c in range(n):
    p=max(range(c,n), key=lambda r: abs(A[r][c]))
    A[c],A[p]=A[p],A[c]
    d=A[c][c]
    A[c]=[x/d for x in A[c]]
    for r in range(n):
        if r!=c:
            f=A[r][c]
            A[r]=[A[r][x]-f*A[c][x] for x in range(2*n)]
Pm=[[A[i][n+j] for j in range(n)] for i in range(n)]
print("\n偏相关 -P_ij/sqrt(P_ii P_jj)  (马尔可夫预测: 分离集给出的偏相关应为 0):")
def pc(i,j):
    return -Pm[i][j]/math.sqrt(Pm[i][i]*Pm[j][j])
lab={i:KS[i] for i in range(n)}
print(f"  rho(Y(N),Y(4N) | 其余)   = {pc(0,3):+.4f}   ← 链 N→2N→4N")
print(f"  rho(Y(N),Y(6N) | 其余)   = {pc(0,4):+.4f}   ← 格")
print(f"  rho(Y(2N),Y(4N)| 其余)   = {pc(1,3):+.4f}")
print(f"  rho(Y(2N),Y(6N)| 其余)   = {pc(1,4):+.4f}")
print(f"  rho(Y(3N),Y(6N)| 其余)   = {pc(2,4):+.4f}")
print(f"  rho(Y(N),Y(2N) | 其余)   = {pc(0,1):+.4f}")
