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
TERM=[(2,2,1.0),(3,1,-2.0),(4,0,1.0)]
def R3w(N):
    s=0.0
    for e1,p1,k1 in TERM:
        for e2,p2,k2 in TERM:
            for e3,p3,k3 in TERM:
                s+=k1*k2*k3*(N**(p1+p2+p3))*T[tuple(sorted((e1,e2,e3)))][N]
    return 4096.0*s/(N**12)
PROD_ALL=1.0
for p in (i for i in range(2,300000) if all(p%q for q in range(2,int(p**0.5)+1))):
    PROD_ALL*=p*(p*p-3*p+3)/((p-1)**3)
def s3(N):
    prod=PROD_ALL; n=N; d=2
    while d*d<=n:
        if n%d==0:
            prod=prod/(d*(d*d-3*d+3)/((d-1)**3))*(d*(d-2)/((d-1)**2))
            while n%d==0: n//=d
        d+=1
    if n>1: prod=prod/(n*(n*n-3*n+3)/((n-1)**3))*(n*(n-2)/((n-1)**2))
    return prod
I3=0.06089148946087299
print(f"PROD_ALL={PROD_ALL:.6f}  I3={I3:.8f}")
print(f"{'N':>6} {'R3w':>14} {'𝔖₃N²I₃':>13} {'ratio':>8} {'𝔖₃':>8}")
for N in [4001,4003,4005,4007,4009,4011,4013]:
    r=R3w(N); m=s3(N)*N*N*I3
    print(f"{N:6d} {r:14.1f} {m:13.1f} {r/m:8.4f} {s3(N):8.4f}")

def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=3600; CNT=700
Ns=[N0+1+2*i for i in range(CNT)]
main=[s3(N)*N*N*I3 for N in Ns]
val=[R3w(N) for N in Ns]
print("M=%d  noise~%.4f"%(CNT,1/math.sqrt(CNT)))
print("sanity ratio = %.5f"%(sum(val)/sum(main)))
Z=zs([main[i]-val[i] for i in range(CNT)])
for k in [3]:
    mk=[s3(k*N)*(k*N)**2*I3 for N in Ns]
    vk=[R3w(k*N) for N in Ns]
    print("ternary c(%d) = %+.4f"%(k,corr(Z,zs([mk[i]-vk[i] for i in range(CNT)]))))
