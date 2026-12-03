import math
from math import exp

def phi_w(u):
    t=(u-0.5)/(1.0/6.0)
    if abs(t)>=1: return 0.0
    return exp(-1.0/(1.0-t*t))

def c_phi(m=400000):
    a,b=1/3,2/3; h=(b-a)/m; s=0.0
    for i in range(m+1):
        u=a+i*h; w=1 if i in (0,m) else (4 if i%2 else 2)
        s+=w*phi_w(u)**2
    return s*h/3
cphi=c_phi(); print("c_phi",cphi)

def primes_upto(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**0.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]

def sieve_lam(N):
    lam=[0.0]*(N+1); spf=list(range(N+1))
    ps=primes_upto(N)
    isp=[False]*(N+1)
    for p in ps: isp[p]=True
    for p in ps:
        pk=p
        while pk<=N:
            lam[pk]=math.log(p); pk*=p
    return lam,isp

P=primes_upto(200000)
C2=1.0
for p in P:
    if p>2: C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2
    for p in P:
        if p>2 and N%p==0: s*=(p-1)/(p-2)
        if p*p>N: pass
    # ensure all prime divisors covered (P only up to 200000)
    return s

for N in [30030, 55440, 100000, 131072]:
    lam,isp=sieve_lam(N)
    tot=0.0
    for n in range(1,N):
        m=N-n
        if lam[n] and lam[m] and math.gcd(n*m,N)==1:
            tot += lam[n]*lam[m]*phi_w(n/N)*phi_w(m/N)
    G=tot/N; MT=cphi*sing(N)
    print(f"N={N:7d}  S={sing(N):.5f}  G={G:.8f}  cphi*S={MT:.8f}  G/MT={G/MT:.6f}  diff={G-MT:+.6f}")
