import math
from math import log
NMAX=60000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
PRIMES=[i for i in range(2,300000) if all(i%q for q in range(2,int(i**0.5)+1))]
lam={}
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=sorted(lam)
PROD_ALL=1.0
for p in PRIMES: PROD_ALL*=p*(p*p-3*p+3)/((p-1)**3)
def s3full(N):
    prod=PROD_ALL; n=N; d=2
    while d*d<=n:
        if n%d==0:
            prod=prod/(d*(d*d-3*d+3)/((d-1)**3))*(d*(d-2)/((d-1)**2))
            while n%d==0: n//=d
        d+=1
    if n>1: prod=prod/(n*(n*n-3*n+3)/((n-1)**3))*(n*(n-2)/((n-1)**2))
    return prod
C2=1.0
for p in PRIMES:
    if p>2: C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
# R2 表: n+m <= 2*NMAX
L2=8*NMAX
R2=[0.0]*(L2+1)
P2=[n for n in pp if n<=L2]
for n in P2:
    ln=lam[n]
    for m in P2:
        s=n+m
        if s>L2: break
        R2[s]+=ln*lam[m]
def R3(N):
    t=0.0
    for m in pp:
        if m>=N: break
        t+=lam[m]*R2[N-m]
    return t
print("sanity:")
print(f"  二元 N=20000: R2={R2[20000]:.1f}  𝔖₂N={s2(20000)*20000:.1f}  ratio={R2[20000]/(s2(20000)*20000):.4f}")
for N in [20001,20003]:
    r=R3(N); m=s3full(N)*N*N/2
    print(f"  三元 N={N}: R3={r:.1f}  𝔖₃N²/2={m:.1f}  ratio={r/m:.4f}")
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=20000; CNT=800
# 二元无权重
Ns=[N0+2*i for i in range(CNT)]
Yb=[s2(N)*N-R2[N] for N in Ns]
Zb=zs(Yb)
print("\n二元(无权重) 乘性相关:")
for k in [2,3,5]:
    Yk=[s2(k*N)*k*N-R2[k*N] for N in Ns]
    print(f"  c({k}) = {corr(Zb,zs(Yk)):+.4f}")
# 三元, N 奇, k 奇
Ns3=[N0+1+2*i for i in range(CNT)]
Y3=[s3full(N)*N*N/2-R3(N) for N in Ns3]
Z3=zs(Y3)
print("\n三元(无权重) 乘性相关:")
for k in [3,5,7]:
    Yk=[s3full(k*N)*(k*N)**2/2-R3(k*N) for N in Ns3]
    print(f"  c({k}) = {corr(Z3,zs(Yk)):+.4f}")
