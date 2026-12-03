import math
from math import log, exp, gcd

def phi_w(u):
    t=(u-0.5)*(6.0)
    if abs(t)>=1: return 0.0
    return exp(-1.0/(1.0-t*t))

def c_phi(m=200000):
    a,b=1/3,2/3; h=(b-a)/m; s=0.0
    for i in range(m+1):
        u=a+i*h; w=1 if i in (0,m) else (4 if i%2 else 2)
        s+=w*phi_w(u)**2
    return s*h/3
CPHI=c_phi()
MAXN=200000
lam=[0.0]*(MAXN+1)
for i in range(2,MAXN+1):
    if lam[i]==0.0:
        prime=all(i%q for q in range(2,int(i**0.5)+1))
        if prime:
            pk=i
            while pk<=MAXN:
                lam[pk]=math.log(i); pk*=i
C2=1.0
for p in range(3,5000):
    if all(p%q for q in range(2,int(p**0.5)+1)): C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2; d=2
    n=N
    while d*d<=n:
        if n%d==0:
            n//=d
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s

rows=[]
for N in [20000,30000,40000,50000,60000,80000,100000,120000,150000,180000,200000]:
    N = N if N%2==0 else N+1
    tot=0.0
    for n in range(1,N):
        a=lam[n]
        if a:
            b=lam[N-n]
            if b and gcd(n*(N-n),N)==1:
                tot+=a*b*phi_w(n/N)*phi_w((N-n)/N)
    G=tot/N; S=sing(N); MT=CPHI*S; err=MT-G
    scale=math.sqrt(S/N)*log(N)          # random-model scale
    delta=math.sqrt(S/N)*log(N)**1.5     # paper's delta_N
    rows.append((N,S,G,MT,err,err/scale,err/delta))

print(f"{'N':>8} {'S(N)':>7} {'G(N)':>10} {'cphi*S':>10} {'err':>11} {'err/scale':>10} {'err/delta':>10}")
for N,S,G,MT,err,r1,r2 in rows:
    print(f"{N:8d} {S:7.4f} {G:10.6f} {MT:10.6f} {err:+11.6f} {r1:+10.4f} {r2:+10.4f}")
import statistics
print("\n|err/scale| range: %.3f .. %.3f   (random-model scale is O(1) here)" % (min(abs(r[5]) for r in rows), max(abs(r[5]) for r in rows)))
print("|err/delta| range: %.4f .. %.4f  (all < 1 => Hypothesis R not contradicted)" % (min(abs(r[6]) for r in rows), max(abs(r[6]) for r in rows)))
