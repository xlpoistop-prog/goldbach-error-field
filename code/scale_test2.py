import math
from math import log, cos, pi, gcd

HALF=1.0/6.0
def phi_w(u):
    t=(u-0.5)/HALF
    if abs(t)>=1: return 0.0
    return cos(pi*t/2)**4
def c_phi(m=200000):
    a,b=1/3,2/3; h=(b-a)/m
    s=sum((1 if i in (0,m) else (4 if i%2 else 2))*phi_w(a+i*h)**2 for i in range(m+1))
    return s*h/3
CPHI=c_phi()

MAXN=2000000
lam=[0.0]*(MAXN+1)
for i in range(2,MAXN+1):
    if lam[i]==0.0 and all(i%q for q in range(2,int(i**0.5)+1)):
        pk=i
        while pk<=MAXN:
            lam[pk]=math.log(i); pk*=i
C2=1.0
for p in range(3,20000):
    if all(p%q for q in range(2,int(p**0.5)+1)): C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            n//=d
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s

print(f"c_phi = {CPHI:.6f}")
print(f"{'N':>9} {'S(N)':>7} {'G(N)':>9} {'cphi*S':>9} {'err':>11} {'err/(sqrt(S/N)logN)':>22} {'err/delta':>10}")
out=[]
for N in [10000,50000,100000,200000,500000,1000000,1500000,2000000]:
    tot=0.0
    for n in range(1,N):
        a=lam[n]
        if a:
            b=lam[N-n]
            if b and gcd(n*(N-n),N)==1:
                tot+=a*b*phi_w(n/N)*phi_w((N-n)/N)
    G=tot/N; S=sing(N); MT=CPHI*S; err=MT-G
    scale=math.sqrt(S/N)*log(N); delta=scale*math.sqrt(log(N))
    out.append((N,err/scale,err/delta))
    print(f"{N:9d} {S:7.4f} {G:9.6f} {MT:9.6f} {err:+11.6f} {err/scale:+22.4f} {err/delta:+10.4f}")
print("\n|err|/(sqrt(S/N)logN):", ["%.3f"%abs(x[1]) for x in out])
print("|err|/delta_N        :", ["%.4f"%abs(x[2]) for x in out])
