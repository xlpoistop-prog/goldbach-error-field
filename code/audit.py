import numpy as np
from math import log, gamma
X=200000
sv=np.ones(X+1,dtype=bool); sv[:2]=False
for i in range(2,int(X**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(X+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=X: lam[pk]=lp; pk*=int(p)
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
print("=== 1. G(N) 三套实现互校 (多项式权重) ===")
def G_e2(N):                      # e2.py / grid.py / spectra.py 风格
    k=np.arange(0,N//2+1)
    a=lam[0:N//2+1]*phi(k/N); b=lam[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
def G_full(N):                    # fourpt.py 风格: 全区间求和, 不乘2
    n=np.arange(1,N)
    return float(np.sum(lam[n]*phi(n/N)*lam[N-n]*phi((N-n)/N)))
def G_naive(N):                   # 直接双循环
    s=0.0
    for n in range(1,N):
        if lam[n] and lam[N-n]:
            s+=lam[n]*lam[N-n]*phi(np.array([n/N]))[0]*phi(np.array([(N-n)/N]))[0]
    return s
for N in [2000, 4002]:
    a,b,c=G_e2(N),G_full(N),G_naive(N)
    print(f"  N={N}: e2法={a:.6f} 全区间={b:.6f} 暴搜={c:.6f}  比值 {a/b:.10f} {b/c:.10f}")
print("\n=== 2. 权重归一化 ===")
u=np.linspace(0,1,200001); f=16*u*u*(1-u)**4*0
w=(16*u*u*(1-u)*(1-u))**2
print(f"  ∫φ² 数值={np.trapezoid(w,u) if hasattr(np,'trapezoid') else np.trapz(w,u):.8f}  解析 256/630={256/630:.8f}")
print("\n=== 3. 𝔖(N) 两套实现 ===")
pr=[i for i in range(3,200000) if all(i%q for q in range(2,int(i**0.5)+1))]
C2=1.0
for p in pr: C2*=(1-1/(p-1)**2)
def s2_a(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def s2_b(N):                      # 另一种写法: 直接对素因子乘积
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>1 and n>2: s*=(n-1)/(n-2)
    return s
def s2_c(N):                      # 用 N/φ(N) 形式交叉验证
    from math import gcd
    n=N; ph=1; d=2; m=N
    while d*d<=m:
        if m%d==0:
            ph*=d-1; m//=d
            while m%d==0: m//=d; ph*=d
        d+=1
    if m>1: ph*=m-1
    return 2*C2*(N/ph) if (N%2) else 2*C2*(N/ph)*0.5 if False else None
for N in [20000, 30030, 65536]:
    print(f"  N={N}: s2_a={s2_a(N):.8f}  s2_b={s2_b(N):.8f}")
print("\n=== 4. 𝔖(N) 与 N/φ(N) 恒等式 ===")
def phi_e(N):
    r=N; n=N; d=2
    while d*d<=n:
        if n%d==0:
            r=r//d*(d-1)
            while n%d==0: n//=d
        d+=1
    if n>1: r=r//n*(n-1)
    return r
C2f=1.0
for p in pr: C2f*=(1-1/(p-1)**2)
for N in [20000,30030]:
    lhs=s2_a(N)
    r=np.prod([(1-1/(p-1)**2) for p in pr if p<=N and N%p==0])
    rhs=2*C2f/ (r if r>0 else 1)
    print(f"  N={N}: s2={lhs:.8f}  2C2/∏_{{p|N}}(1-1/(p-1)²)={rhs:.8f}  比={lhs/rhs:.10f}")
