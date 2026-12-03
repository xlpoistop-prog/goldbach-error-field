import math
from math import exp

def sieve_lam(N):
    lam=[0.0]*(N+1)
    isp=[True]*(N+1); isp[0]=isp[1]=False
    for i in range(2,N+1):
        if isp[i]:
            for j in range(i*i,N+1,i): isp[j]=False
            pk=i
            while pk<=N:
                lam[pk]=math.log(i); pk*=i
    return lam, isp

def phi_w(u):
    if u<=1/3 or u>=2/3: return 0.0
    return exp(-1.0/((u-1/3)*(2/3-u)))

Nw=200000
cphi=None
# numerical integral of phi^2 on [1/3,2/3] (Simpson)
def c_phi(m=200000):
    a,b=1/3,2/3; h=(b-a)/m; s=0.0
    for i in range(m+1):
        u=a+i*h; w=1 if i in (0,m) else (4 if i%2 else 2)
        s+=w*phi_w(u)**2
    return s*h/3
cphi=c_phi()
print("c_phi =", cphi)

def sing(N):
    C2=1.0
    # product over p>2
    for p in range(3,200000):
        if all(p%q for q in range(2,int(p**0.5)+1)):
            C2*= (1-1/(p-1)**2)
    s=2*C2
    for p in range(3,1000):
        if all(p%q for q in range(2,int(p**0.5)+1)) and N%p==0:
            s*= (p-1)/(p-2)
    return s

for N in [30030, 100000, 131072]:
    lam,isp=sieve_lam(N)
    tot=0.0
    for n in range(1,N):
        m=N-n
        if lam[n] and lam[m] and math.gcd(n*m,N)==1:
            tot += lam[n]*lam[m]*phi_w(n/N)*phi_w(m/N)
    G=tot/N
    print(f"N={N}  G(N)={G:.8f}   c_phi*S(N)={cphi*sing(N):.8f}   S(N)={sing(N):.5f}  ratio={G/(cphi*sing(N)):.6f}")
