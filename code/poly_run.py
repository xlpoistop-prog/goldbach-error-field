# [SUPERSEDED by tern_np2.py / tern_solid.py] s3() 缺 ∏_{p∤N}，且把奇数 N 喂给二元计数。
# 其输出（c(3)=+0.4527）是假信号，勿引用。
import math
from math import log
from itertools import combinations_with_replacement
NMAX=15600
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
lam=[0.0]*(NMAX+1)
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=[n for n in range(2,NMAX+1) if lam[n]>0]
def conv(u,v,nmax):
    out=[0.0]*(nmax+1)
    for i,a in enumerate(u):
        if a==0: continue
        lim=nmax-i
        if lim<0: break
        for j in range(lim+1):
            b=v[j]
            if b: out[i+j]+=a*b
    return out
A={e:[0.0]*(NMAX+1) for e in (2,3,4)}
for n in pp:
    ne=n*n
    for e in (2,3,4):
        A[e][n]=lam[n]*ne; ne*=n
T={}
for tri in combinations_with_replacement((2,3,4),3):
    T[tri]=conv(conv(A[tri[0]],A[tri[1]],NMAX),A[tri[2]],NMAX)
print("triples done",flush=True)
TERM=[(2,2,1.0),(3,1,-2.0),(4,0,1.0)]
def R3w(N):
    s=0.0
    for e1,p1,k1 in TERM:
        for e2,p2,k2 in TERM:
            for e3,p3,k3 in TERM:
                s+=k1*k2*k3*(N**(p1+p2+p3))*T[tuple(sorted((e1,e2,e3)))][N]
    return 4096.0*s/(N**12)
I3=0.06089148948549447
C2=1.0
for p in (i for i in range(3,200000) if all(p%q for q in range(2,int(p**0.5)+1))): C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def s3(N):
    prod=1.0; n=N; d=2
    while d*d<=n:
        if n%d==0:
            prod*=(d-2)/((d-1)**2)
            while n%d==0: n//=d
        d+=1
    if n>1: prod*=(n-2)/((n-1)**2)
    return prod
PHI2=[0.0]*(NMAX+1)
for n in range(NMAX+1):
    u=n/1.0
# 二元: phi(u)=16u^2(1-u)^2, 用 n/N
def phiu(u):
    if u<=0 or u>=1: return 0.0
    t=16*u*u*(1-u)*(1-u)
    return t
CPHI=256.0/630.0
def R2w(N):
    tot=0.0
    for n in pp:
        if n>=N//2: break
        m=N-n
        if lam[m]>0:
            tot+=lam[n]*lam[m]*phiu(n/N)*phiu(m/N)
    return 2*tot
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=3500; CNT=750
Ns=[N0+1+2*i for i in range(CNT)]
print(f"M={CNT} 噪声≈{1/math.sqrt(CNT):.4f}",flush=True)
Yb=[s2(N)*N*CPHI-R2w(N) for N in Ns]
Zb=zs(Yb)
for k in [3,5]:
    Yk=[s2(k*N)*k*N*CPHI-R2w(k*N) for N in Ns]
    print(f"二元 poly 权重 c({k}) = {corr(Zb,zs(Yk)):+.4f}",flush=True)
Y3=[s3(N)*N*N*I3-R3w(N) for N in Ns]
print(f"  三元 sanity: R3/(𝔖₃N²I₃) 均值 = {sum(R3w(N) for N in Ns)/sum(s3(N)*N*N*I3 for N in Ns):.4f}",flush=True)
Z3=zs(Y3)
for k in [3,5]:
    Yk=[s3(k*N)*(k*N)**2*I3-R3w(k*N) for N in Ns]
    print(f"三元 poly 权重 c({k}) = {corr(Z3,zs(Yk)):+.4f}",flush=True)
