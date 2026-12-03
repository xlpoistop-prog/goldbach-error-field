import math
from math import log, cos, pi
NMAX=700000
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
M=100001; SC=300000.0; kk=2
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**(2*kk) for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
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
def norm(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
N0=20000; cnt=600
Ns=[N0+2*i for i in range(cnt)]
Z1=norm([err(N) for N in Ns])
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.3f}")
print(f"{'k':>4} {'r(kN)':>8} {'r(kN+2)':>9} {'Δ':>7}")
res={}
for k in [2,3,4,5,6,7,8,9,10,12,15,20,24,30]:
    if k*max(Ns)>NMAX-2: continue
    Zk=norm([err(k*N) for N in Ns])
    Zs=norm([err(k*N+2) for N in Ns])
    r=sum(a*b for a,b in zip(Z1,Zk))/len(Z1)
    rs=sum(a*b for a,b in zip(Z1,Zs))/len(Z1)
    res[k]=(r,rs)
    print(f"{k:4d} {r:+8.3f} {rs:+9.3f} {r-rs:+7.3f}")
