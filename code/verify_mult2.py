import math, random
exec(open('verify_mult.py').read().split('def test(')[0])
def fac(N):
    f=[]; n=N; d=2
    while d*d<=n:
        if n%d==0:
            f.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1: f.append(n)
    return f
def design(N):
    f=fac(N)
    return [1.0, log(sing(N)), 1.0 if 3 in f else 0.0, 1.0 if 5 in f else 0.0,
            1.0 if 7 in f else 0.0, 1.0 if 11 in f else 0.0, float(len(f))]
def ols_resid(X,y):
    n=len(y); p=len(X[0])
    A=[[sum(X[i][a]*X[i][b] for i in range(n)) for b in range(p)]+[sum(X[i][a]*y[i] for i in range(n))] for a in range(p)]
    for c in range(p):
        piv=max(range(c,p), key=lambda r: abs(A[r][c])); A[c],A[piv]=A[piv],A[c]
        if abs(A[c][c])<1e-13: continue
        for r in range(p):
            if r!=c:
                f_=A[r][c]/A[c][c]
                for kk in range(c,p+1): A[r][kk]-=f_*A[c][kk]
    beta=[A[i][p]/A[i][i] if abs(A[i][i])>1e-13 else 0.0 for i in range(p)]
    return [y[i]-sum(X[i][j]*beta[j] for j in range(p)) for i in range(n)], beta
N0=20000; cnt=900
Ns=[N0+2*i for i in range(cnt)]
Z=[err(N)/sig(N) for N in Ns]
m=sum(Z)/len(Z); sd=math.sqrt(sum((x-m)**2 for x in Z)/len(Z)); Z=[(x-m)/sd for x in Z]
for kk in [2,3,5]:
    Zk=[err(kk*N)/sig(kk*N) for N in Ns]
    mk=sum(Zk)/len(Zk); sdk=math.sqrt(sum((x-mk)**2 for x in Zk)/len(Zk)); Zk=[(x-mk)/sdk for x in Zk]
    r0=sum(a*b for a,b in zip(Z,Zk))/len(Z)
    X=[design(N) for N in Ns]; Xk=[design(kk*N) for N in Ns]
    R1,_=ols_resid(X,Z); R2,_=ols_resid(Xk,Zk)
    r1=sum(a*b for a,b in zip(R1,R2))/len(R1)
    m1=sum(R1)/len(R1); s1=math.sqrt(sum((x-m1)**2 for x in R1)/len(R1)); R1=[(x-m1)/s1 for x in R1]
    m2=sum(R2)/len(R2); s2=math.sqrt(sum((x-m2)**2 for x in R2)/len(R2)); R2=[(x-m2)/s2 for x in R2]
    r1=sum(a*b for a,b in zip(R1,R2))/len(R1)
    print(f"k={kk}: 原始 r = {r0:+.4f}    回归掉局部因子后 r = {r1:+.4f}")
