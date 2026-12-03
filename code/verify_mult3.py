import math, random
exec(open('verify_mult.py').read().split('def test(')[0])
N0=20000; cnt=900
Ns=[N0+2*i for i in range(cnt)]
E=[err(N) for N in Ns]
def norm(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def resid_trend(v,xs):
    # 回归掉 [1, logN, log^2 N]
    X=[[1.0, math.log(x), math.log(x)**2] for x in xs]
    n=len(v); p=3
    A=[[sum(X[i][a]*X[i][b] for i in range(n)) for b in range(p)]+[sum(X[i][a]*v[i] for i in range(n))] for a in range(p)]
    for c in range(p):
        piv=max(range(c,p), key=lambda r: abs(A[r][c])); A[c],A[piv]=A[piv],A[c]
        for r in range(p):
            if r!=c and abs(A[c][c])>1e-14:
                f=A[r][c]/A[c][c]
                for kk in range(c,p+1): A[r][kk]-=f*A[c][kk]
    beta=[A[i][p]/A[i][i] for i in range(p)]
    return [v[i]-sum(X[i][j]*beta[j] for j in range(p)) for i in range(n)]
Z=norm(E)
print(f"{'k':>3} {'原始 r':>9} {'去趋势 r':>10}")
for kk in range(2,11):
    Ek=[err(kk*N) for N in Ns]
    Zk=norm(Ek)
    r=sum(a*b for a,b in zip(Z,Zk))/len(Z)
    R1=norm(resid_trend(E,Ns)); R2=norm(resid_trend(Ek,[kk*N for N in Ns]))
    r2=sum(a*b for a,b in zip(R1,R2))/len(R1)
    print(f"{kk:3d} {r:+9.4f} {r2:+10.4f}")
