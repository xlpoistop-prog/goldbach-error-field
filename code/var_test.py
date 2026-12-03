import math
from math import log, cos, pi
NMAX=1_060_000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
lam={}
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=sorted(lam)
C2=1.0
for p in (i for i in range(3,300000)):
    if all(p%q for q in range(2,int(p**0.5)+1)): C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
M=100001; SC=300000.0; k=2
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**(2*k) for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
LE=[0.0]*(M//2+1); LE2=[0.0]*(M//2+1)
for i in range(M//2+1):
    pass
# 阿基米德积分 ∫φ⁴ (数值)
PHI4=[cos(pi*(-1+2*i/(M-1))/2)**(4*k) for i in range(M)]
s4=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s4+=w*PHI4[i]
I4=s4*h/3
Na=1000000; cnt=1500
groups={}
for N in range(Na,Na+2*cnt,2):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
    e=CPHI*sing(N)-2*tot/N
    key=(N%3==0)
    groups.setdefault(key,[]).append(e)
print(f"c_φ={CPHI:.6f}  ∫φ⁴={I4:.6f}")
for key in [True,False]:
    E=groups[key]; me=sum(E)/len(E)
    sd=(sum((x-me)**2 for x in E)/len(E))**0.5
    S=1.7604*(2.0 if key else 1.0)
    print(f"3|N={key}: n={len(E):4d}  𝔖={S:.3f}  sd={sd:.6f}  sd/√𝔖={sd/math.sqrt(S):.6f}")
E3=groups[True]; E0=groups[False]
m3=sum(E3)/len(E3); m0=sum(E0)/len(E0)
s3=(sum((x-m3)**2 for x in E3)/len(E3))**0.5; s0=(sum((x-m0)**2 for x in E0)/len(E0))**0.5
print(f"\nsd 比 (3|N : 3∤N) = {s3/s0:.3f}    朴素模型预测 √2 = 1.414")
print(f"若与 𝔖 无关，预测 1.000")
