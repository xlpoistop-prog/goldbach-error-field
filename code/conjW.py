import math
from math import log, cos, pi, exp, erfc
NMAX=1_100_000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
lam={}
for p in (i for i in range(2,NMAX+1) if sv[i]):
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=sorted(lam)
C2=1.0
for p in (i for i in range(3,300000)):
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
M=100001; SC=300000.0
k=2
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**(2*k) for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
Na=1000000; cnt=1200
E=[]
for N in range(Na,Na+2*cnt,2):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
    E.append(CPHI*sing(N)-2*tot/N)
me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
Z=sorted(((x-me)/sd for x in E), key=abs, reverse=True)
n=len(Z)
print(f"M={n}  sd={sd:.6f}  σ模型={0.92*math.sqrt(CPHI)*log(Na)/math.sqrt(Na):.6f}")
print(f"\n{'λ':>5} {'实测 P(|z|>λ)':>15} {'高斯预测':>12} {'比值':>8}")
for lam_ in [1,1.5,2,2.5,3,3.5]:
    obs=sum(1 for z in Z if abs(z)>lam_)/n
    pred=erfc(lam_/math.sqrt(2))
    print(f"{lam_:5.1f} {obs:15.4f} {pred:12.4f} {obs/pred if pred>1e-12 else float('nan'):8.2f}")
mx=abs(Z[0])
print(f"\nmax|z| = {mx:.3f}   高斯预期 √(2ln M) ≈ {math.sqrt(2*math.log(n)):.3f}")
print(f"前 5 大 |z|: {[round(abs(z),2) for z in Z[:5]]}")
