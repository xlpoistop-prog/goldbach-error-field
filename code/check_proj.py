import math, cmath

def phi_w(u):
    t=(u-0.5)/(1.0/6.0)
    if abs(t)>=1: return 0.0
    return math.exp(-1.0/(1.0-t*t))

def sieve_lam(N):
    lam=[0.0]*(N+1)
    for i in range(2,N+1):
        if lam[i]==0.0:
            prime=True
            for q in range(2,int(i**0.5)+1):
                if i%q==0: prime=False;break
            if prime:
                pk=i
                while pk<=N:
                    lam[pk]=math.log(i); pk*=i
    return lam

def test(N):
    lam=sieve_lam(N)
    U=[u for u in range(N) if math.gcd(u,N)==1]
    order=len(U)
    gen=None
    for g in U:
        x=1; seen=set()
        for k in range(order):
            seen.add(x); x=(x*g)%N
        if len(seen)==order: gen=g; break
    assert gen, N
    tbl={}; x=1
    for k in range(order):
        tbl[x]=k; x=(x*gen)%N
    omega=cmath.exp(2j*math.pi/order)
    idx_m1=tbl[(N-1)%N]
    odd=[j for j in range(order) if abs(omega**(j*idx_m1)+1)<1e-9]
    P=0.0
    for j in odd:
        s=0j
        for n in range(1,N):
            if lam[n] and n in tbl:
                s+= lam[n]*cmath.exp(2j*math.pi*j*tbl[n]/order)*phi_w(n/N)
        P+=abs(s/math.sqrt(N))**2
    P=2.0/order*P
    D=sum(lam[n]**2*phi_w(n/N)**2 for n in range(1,N) if math.gcd(n,N)==1)/N
    G=sum(lam[n]*lam[N-n]*phi_w(n/N)*phi_w((N-n)/N) for n in range(1,N)
          if lam[n] and lam[N-n] and math.gcd(n*(N-n),N)==1)/N
    print(f"N={N:4d} oddchi={len(odd):3d}  G={G:.12f}  D={D:.12f}  P={P:.12f}  D-P={D-P:.12f}  resid={G-(D-P):+.2e}")

for N in [14,22,26,34,38,46,58,62]:
    test(N)
