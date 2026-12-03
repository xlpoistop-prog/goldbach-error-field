import cmath, math

B2=[1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6]  # B_2..B_14

def zeta(s, N=60, K=6):
    tot = sum(cmath.exp(-s*math.log(n)) for n in range(1,N))
    tot += N**(1-s)/(s-1) + 0.5*N**(-s)
    rise = 1.0+0j
    term = N**(-s)
    for k in range(1,K+1):
        m = 2*k-1
        # rising factorial (s)_{m} = s(s+1)...(s+m-1)
        rise = 1.0+0j
        for j in range(m):
            rise *= (s+j)
        tot += B2[k-1]/math.factorial(2*k)*rise*N**(-s-2*k+1)
    return tot

def lngamma(z):
    return (z-0.5)*cmath.log(z) - z + 0.5*math.log(2*math.pi) + 1/(12*z) - 1/(360*z**3) + 1/(1260*z**5) - 1/(1680*z**7)

def theta(t):
    return lngamma(0.25+0.5j*t).imag - 0.5*t*math.log(math.pi)

def Z(t):
    return (cmath.exp(1j*theta(t))*zeta(0.5+1j*t)).real

# sanity: check Z(14.134725) ~ 0
print("Z at known first zeros:", ["%.4f"%Z(g) for g in (14.134725,21.022040,25.010858,30.424876)])

zeros=[]; t=10.0; prev=Z(t); step=0.02
while len(zeros)<50 and t<200:
    t+=step; cur=Z(t)
    if prev*cur<0:
        a,b=t-step,t
        for _ in range(50):
            m=0.5*(a+b)
            if Z(a)*Z(m)<=0: b=m
            else: a=m
        zeros.append(0.5*(a+b))
    prev=cur
print("computed:", ["%.6f"%g for g in zeros[:6]])
print("expected:  ['14.134725','21.022040','25.010858','30.424876','32.935062','37.586178']")

def psi_direct(x):
    v=0.0
    for p in range(2,int(x)+1):
        if all(p%q for q in range(2,int(p**0.5)+1)):
            pk=p
            while pk<=x: v+=math.log(p); pk*=p
    return v

def psi_zeros(x,K):
    s=x-math.log(2*math.pi)
    if x>1: s-=0.5*math.log(1-1/x**2)
    for g in zeros[:K]:
        rho=0.5+1j*g
        s-=2*(x**rho/rho).real
    return s

x=30.5; true=psi_direct(x)
print(f"\npsi(30.5) exact = {true:.6f}")
print(f"{'K':>4} {'from zeros':>14} {'error':>10}")
for K in [1,2,3,5,8,12,20,30,40,50]:
    v=psi_zeros(x,K); print(f"{K:4d} {v:14.6f} {v-true:+10.6f}")
