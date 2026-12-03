import math, random
from math import log, cos, pi
NMAX=120000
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
M=100001; SC=300000.0; k=2
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**(2*k) for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
def G(N):
    tot=0.0; half=N//2
    for n in pp:
        if n>=half: break
        lm=lam.get(N-n)
        if lm:
            idx=int((n/N-1/3)*SC)
            if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
    return 2*tot/N
N0=20000; CNT=1500
Z=[]
for i in range(CNT):
    N=N0+2*i
    e=CPHI*sing(N)-G(N)
    sig=0.7*math.sqrt(sing(N)*0.091146)*log(N)/math.sqrt(N)
    Z.append(e/sig)
print(f"M={len(Z)}  sd(z)={math.sqrt(sum(x*x for x in Z)/len(Z)):.3f}")
def jacobi_eig(Ain):
    n=len(Ain); A=[row[:] for row in Ain]
    for sweep in range(100):
        off=sum(A[i][j]**2 for i in range(n) for j in range(n) if i!=j)
        if off<1e-18: break
        for p in range(n-1):
            for q in range(p+1,n):
                if abs(A[p][q])<1e-15: continue
                th=(A[q][q]-A[p][p])/(2*A[p][q])
                t=(1 if th>=0 else -1)/(abs(th)+math.sqrt(th*th+1))
                c=1/math.sqrt(t*t+1); sn=t*c
                for k in range(n):
                    akp=A[k][p]; akq=A[k][q]
                    A[k][p]=c*akp-sn*akq; A[k][q]=sn*akp+c*akq
                for k in range(n):
                    apk=A[p][k]; aqk=A[q][k]
                    A[p][k]=c*apk-sn*aqk; A[q][k]=sn*apk+c*aqk
    return sorted(A[i][i] for i in range(n))
def hankel(seq,K=30):
    return [[seq[i+j] for j in range(K)] for i in range(K)]
ev=jacobi_eig(hankel(Z))
neg=sum(1 for x in ev if x<0)
print(f"\nHankel(30x30) 特征值: 最大 {ev[-1]:.1f}  最小 {ev[0]:.1f}  负的个数 {neg}/30")
print(f"  前5大: {[round(x,1) for x in ev[-5:]]}")
print("  随机对照（打乱后三次）:")
random.seed(7)
for t in range(3):
    Zs=Z[:]; random.shuffle(Zs)
    e2=jacobi_eig(hankel(Zs))
    print(f"    max {e2[-1]:8.1f}  min {e2[0]:8.1f}  负 {sum(1 for x in e2 if x<0)}/30")
# 乘性关联
print("\n乘性关联 corr(z(N), z(kN)):")
for k in [2,3]:
    xs=[];ys=[]
    for i in range(CNT//2):
        N=N0+2*i
        if k*N>NMAX-2: break
        ek=CPHI*sing(k*N)-G(k*N)
        sk=0.7*math.sqrt(sing(k*N)*0.091146)*log(k*N)/math.sqrt(k*N)
        xs.append(Z[i]); ys.append(ek/sk)
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    num=sum((xs[i]-mx)*(ys[i]-my) for i in range(len(xs)))
    den=math.sqrt(sum((x-mx)**2 for x in xs)*sum((y-my)**2 for y in ys))
    print(f"  k={k}: r = {num/den:+.3f}  (噪声 ≈ {1/math.sqrt(len(xs)):.3f})")
