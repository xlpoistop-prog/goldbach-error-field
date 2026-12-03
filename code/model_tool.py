import math
from math import log, cos, pi
NMAX=110000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
lam={}
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=sorted(lam)
C2=1.0
for p in (i for i in range(3,200000)):
    if all(p%q for q in range(2,int(p**0.5)+1)): C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def fac(N):
    f=[]; n=N; d=2
    while d*d<=n:
        if n%d==0:
            f.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1: f.append(n)
    return f
M=100001; SC=300000.0; k=2
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**(2*k) for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
Na=100000; cnt=2000
rows=[]; ys=[]
for N in range(Na,Na+2*cnt,2):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
    e=CPHI*sing(N)-2*tot/N
    f=fac(N)
    feat=[1.0, log(sing(N)), 1.0 if 3 in f else 0.0, 1.0 if 5 in f else 0.0,
          1.0 if 7 in f else 0.0, 1.0 if 11 in f else 0.0, float(len(f)),
          log(N/sum(1 for x in range(1,N) if math.gcd(x,N)==1)) if N<5000 else sum(log(p)/p for p in f)]
    rows.append(feat); ys.append(e)
n=len(ys); p=len(rows[0])
A=[[sum(rows[i][a]*rows[i][b] for i in range(n)) for b in range(p)]+[sum(rows[i][a]*ys[i] for i in range(n))] for a in range(p)]
for c in range(p):
    piv=max(range(c,p), key=lambda r: abs(A[r][c]))
    A[c],A[piv]=A[piv],A[c]
    if abs(A[c][c])<1e-14: continue
    for r in range(p):
        if r!=c:
            fac_=A[r][c]/A[c][c]
            for kk in range(c,p+1): A[r][kk]-=fac_*A[c][kk]
beta=[A[i][p]/A[i][i] for i in range(p)]
pred=[sum(rows[i][j]*beta[j] for j in range(p)) for i in range(n)]
mu=sum(ys)/n; sst=sum((y-mu)**2 for y in ys); sse=sum((ys[i]-pred[i])**2 for i in range(n))
print(f"M={n}  sd={math.sqrt(sst/n):.6f}")
print(f"局部因子回归 R² = {1-sse/sst:.4f}   （能解释 {100*(1-sse/sst):.2f}% 的方差）")
print("系数:", ["%.5f"%b for b in beta])
