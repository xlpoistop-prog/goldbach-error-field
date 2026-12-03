# [SUPERSEDED by zeta_exp2.py] 只含 Riemann-Siegel 主项，零点位置不准（14.5 vs 14.134725）。
import cmath, math

def lngamma_stirling(z):
    # complex log Gamma via Stirling
    return (z-0.5)*cmath.log(z) - z + 0.5*math.log(2*math.pi) + 1/(12*z) - 1/(360*z**3) + 1/(1260*z**5)

def theta(t):
    z = 0.25 + 0.5j*t
    return lngamma_stirling(z).imag - 0.5*t*math.log(math.pi)

def Z(t):
    N = int(math.sqrt(t/(2*math.pi)))
    th = theta(t)
    s = 0.0
    for n in range(1, N+1):
        s += math.cos(th - t*math.log(n))/math.sqrt(n)
    return 2*s

# find zeros by sign change on a grid
zeros=[]; t=6.0; prev=Z(t); step=0.05
while len(zeros)<40 and t<160:
    t+=step; cur=Z(t)
    if prev*cur<0:
        a,b=t-step,t
        for _ in range(60):
            m=0.5*(a+b)
            if Z(a)*Z(m)<=0: b=m
            else: a=m
        zeros.append(0.5*(a+b))
    prev=cur

print("first zeros:", ["%.6f"%g for g in zeros[:8]])
print("known:       ['14.134725', '21.022040', '25.010858', '30.424876', '32.935062', '37.586178', '40.918719', '43.327073']")

def psi(x):
    v=0.0
    for p in range(2, int(x)+1):
        if all(p%q for q in range(2,int(p**0.5)+1)):
            pk=p
            while pk<=x:
                v+=math.log(p); pk*=p
    return v

def psi_from_zeros(x, K):
    s = x - math.log(2*math.pi)
    if x>1: s -= 0.5*math.log(1-1/x**2) if x>1 else 0
    for g in zeros[:K]:
        rho = 0.5+1j*g
        s -= 2*( (x**rho/rho).real )
    return s

x=30.5; true=psi(x)
print(f"\npsi({x}) = {true:.6f}   (精确值)")
print(f"{'用前K个零点':>10} {'显式公式值':>14} {'误差':>10}")
for K in [1,2,3,5,8,12,20,30,40]:
    v=psi_from_zeros(x,K)
    print(f"{K:10d} {v:14.6f} {v-true:+10.6f}")
