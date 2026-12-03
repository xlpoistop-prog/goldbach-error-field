import math
from math import log, cos, pi
NMAX=1_200_000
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
M=100001
SC=300000.0
def run(k, Na=1000000, cnt=600):
    PHI2=[cos(pi*(-1+2*i/(M-1))/2)**(2*k) for i in range(M)]
    h=(1/3)/(M-1); s=0.0
    for i in range(M):
        w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
    cphi=s*h/3
    E=[]
    for N in range(Na,Na+2*cnt,2):
        tot=0.0; half=N//2
        for n in pp:
            if n>=half: break
            lm=lam.get(N-n)
            if lm:
                idx=int((n/N-1/3)*SC)
                if 0<=idx<M: tot+=lam[n]*lm*PHI2[idx]
        E.append(cphi*sing(N)-2*tot/N)
    me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
    pred=math.sqrt(cphi)*log(Na)/math.sqrt(Na)
    return cphi, sd, pred
print(f"{'φ':>6} {'c_φ':>9} {'sd 实测':>10} {'sd 预测':>10} {'比值':>8}")
for k in [1,2,4]:
    cphi,sd,pred=run(k)
    print(f"cos^{2*k:<2d} {cphi:9.5f} {sd:10.6f} {pred:10.6f} {sd/pred:8.3f}")
print("\n预测式: sd = √c_φ · log N/√N,  N=10^6")
