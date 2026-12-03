import math
from math import log, cos, pi
NMAX=2_000_000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
lam={}
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=sorted(lam)
C2=1.0
for p in (i for i in range(3,400000)):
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
M=100001; SC=300000.0
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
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
print(f"c_phi={CPHI:.6f}")
print(f"{'N0':>9} {'M':>5} {'ΣGG/Σmm':>10} {'亏损':>9} {'log N':>7} {'亏损/logN':>10}")
for N0,cnt in [(20000,800),(100000,600),(500000,300),(1000000,200)]:
    Ns=[N0+2*i for i in range(cnt)]
    Gv=[G(N) for N in Ns]; Gp=[G(2*N) for N in Ns]
    mm=[CPHI*sing(N)*CPHI*sing(2*N) for N in Ns]
    SGG=sum(a*b for a,b in zip(Gv,Gp)); Smm=sum(mm)
    d=1-SGG/Smm
    print(f"{N0:9d} {cnt:5d} {SGG/Smm:10.6f} {d:9.5f} {log(N0):7.3f} {d/log(N0):10.6f}")
