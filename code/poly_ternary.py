import math
from math import log
NMAX=15000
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
        for j,b in enumerate(v[:lim+1]):
            if b: out[i+j]+=a*b
    return out
A={e:[0.0]*(NMAX+1) for e in (2,3,4)}
for n in pp:
    for e in (2,3,4): A[e][n]=lam[n]*(n**e)
# 三元卷积 T[e1][e2][e3]
from itertools import combinations_with_replacement
T={}
for tri in combinations_with_replacement((2,3,4),3):
    c12=conv(A[tri[0]],A[tri[1]],NMAX)
    T[tri]=conv(c12,A[tri[2]],NMAX)
    print("triple",tri,"done",flush=True)
def R3w(N):
    s=0.0
    for c in [(2,2,2),(1,3),(2,3,4)]: pass
    for (e1,p1,k1) in [(2,2,1.0),(3,1,-2.0),(4,0,1.0)]:
        for (e2,p2,k2) in [(2,2,1.0),(3,1,-2.0),(4,0,1.0)]:
            for (e3,p3,k3) in [(2,2,1.0),(3,1,-2.0),(4,0,1.0)]:
                key=tuple(sorted((e1,e2,e3)))
                s+=k1*k2*k3*(N**(p1+p2+p3))*T[key][N]
    return 16.0**3*s/(N**12)
# 主项
def I3():
    m=400; tot=0.0
    def phi(u): return 16*u*u*(1-u)*(1-u) if 0<u<1 else 0.0
    h=1.0/m
    for i in range(m+1):
        u=i*h; wu=1 if i in (0,m) else (4 if i%2 else 2)
        for j in range(m+1-i):
            v=j*h; wv=1 if j in (0,m-i) else (4 if j%2 else 2)
            tot+=wu*wv*phi(u)*phi(v)*phi(1-u-v)
    return tot*h*h/9
I3v=I3(); print("I3 =",I3v, flush=True)
C2=1.0
for p in (i for i in range(3,200000) if all(p%q for q in range(2,int(p**0.5)+1))): C2*=(1-1/(p-1)**2)
def s3(N):
    prod=1.0; n=N; d=2
    while d*d<=n:
        if n%d==0:
            prod*=(d-2)/((d-1)**2)
            while n%d==0: n//=d
        d+=1
    if n>1: prod*=(n-2)/((n-1)**2)
    return prod
# 先验证 R3w 的正确性 (暴力三元)
def brute(N):
    s=0.0
    for n1 in pp:
        if n1>=N: break
        for n2 in pp:
            n3=N-n1-n2
            if n3<2: break
            if lam[n3]>0:
                s+=lam[n1]*lam[n2]*lam[n3]*(16*(n1/N)**2*(1-n1/N)**2)*(16*(n2/N)**2*(1-n2/N)**2)*(16*(n3/N)**2*(1-n3/N)**2)
    return s
print("\n验证 (卷积 vs 暴力):")
for N in [4001, 4003]:
    print(f"  N={N}: conv={R3w(N):.6e}  brute={brute(N):.6e}  ratio={R3w(N)/brute(N):.10f}")
