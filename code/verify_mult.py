import math, random
from math import log, cos, pi
NMAX=600000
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
CPHI=s*h/3; I4=0.091146
def G(N):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
    return 2*tot/N
def err(N): return CPHI*sing(N)-G(N)
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def test(N0,cnt,ks):
    Ns=[N0+2*i for i in range(cnt)]
    Z=[err(N)/sig(N) for N in Ns]
    m=sum(Z)/len(Z); sd=math.sqrt(sum((x-m)**2 for x in Z)/len(Z)); Z=[(x-m)/sd for x in Z]
    out={}
    for kk in ks:
        Zk=[err(kk*N)/sig(kk*N) for N in Ns]
        mk=sum(Zk)/len(Zk); sdk=math.sqrt(sum((x-mk)**2 for x in Zk)/len(Zk)); Zk=[(x-mk)/sdk for x in Zk]
        r=sum(a*b for a,b in zip(Z,Zk))/len(Z)
        out[kk]=r
    return out,len(Z)
print("窗口 / k : 相关系数")
for N0,cnt in [(20000,900),(100000,700),(300000,400)]:
    o,n=test(N0,cnt,[2,3,5])
    print(f"  N0={N0:6d} (n={n}): " + "  ".join(f"k={k}:{v:+.3f}" for k,v in o.items()))
print("\n拆半检验 (N0=20000, k=2):")
Ns=[20000+2*i for i in range(900)]
Z=[err(N)/sig(N) for N in Ns]
m=sum(Z)/len(Z); sd=math.sqrt(sum((x-m)**2 for x in Z)/len(Z)); Z=[(x-m)/sd for x in Z]
Zk=[err(2*N)/sig(2*N) for N in Ns]
mk=sum(Zk)/len(Zk); sdk=math.sqrt(sum((x-mk)**2 for x in Zk)/len(Zk)); Zk=[(x-mk)/sdk for x in Zk]
for part,sl in [("前半",slice(0,450)),("后半",slice(450,900))]:
    a,b=zs(Z[sl]),zs(Zk[sl])
    r=sum(x*y for x,y in zip(a,b))/len(a)
    print(f"  {part}: r={r:+.3f}")
