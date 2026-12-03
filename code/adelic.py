import math
from math import log, cos, pi, gcd

HALF=1.0/6.0
def phi_w(u):
    t=(u-0.5)/HALF
    return 0.0 if abs(t)>=1 else cos(pi*t/2)**4
CPHI=0.091146  # from earlier run

MAXN=500000
lam=[0.0]*(MAXN+1)
for i in range(2,MAXN+1):
    if lam[i]==0.0 and all(i%q for q in range(2,int(i**0.5)+1)):
        pk=i
        while pk<=MAXN:
            lam[pk]=math.log(i); pk*=i

# primes up to 200000 for the local product
P=[]
for i in range(2,200001):
    if all(i%q for q in range(2,int(i**0.5)+1)): P.append(i)

def S_formula(N):
    C2=1.0
    for p in P:
        if p>2: C2*=(1-1/(p-1)**2)
    s=2*C2
    n=N; d=2
    while d*d<=n:
        if n%d==0:
            n//=d
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s

def S_local(N):
    s=2.0  # delta_2 = 2
    for p in P:
        if p==2: continue
        s *= (p/(p-1) if N%p==0 else 1-1/(p-1)**2)
    return s

def G_of(N):
    tot=0.0
    for n in range(1,N):
        a=lam[n]
        if a:
            b=lam[N-n]
            if b and gcd(n*(N-n),N)==1:
                tot+=a*b*phi_w(n/N)*phi_w((N-n)/N)
    return tot/N

def D_of(N):
    return sum(lam[n]**2*phi_w(n/N)**2 for n in range(1,N) if math.gcd(n,N)==1)/N

print(f"{'N':>7} {'𝔖公式':>9} {'𝔖局部积':>9} {'G(N)':>9} {'cφ𝔖':>9} {'D(N)':>8} {'G/D':>8} {'需打败Fejér倍数':>14}")
for N in [210,2310,30030,100000,500000]:
    S1=S_formula(N); S2=S_local(N); G=G_of(N); D=D_of(N)
    print(f"{N:7d} {S1:9.5f} {S2:9.5f} {G:9.6f} {CPHI*S1:9.6f} {D:8.4f} {G/D:8.4f} {D/(S1):14.2f}")

print("\nD(N) 是 Fejér 能给的上界；G/D 说明真值离平凡界有多远。")
