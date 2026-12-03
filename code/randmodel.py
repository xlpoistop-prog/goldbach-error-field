import math, random
from math import log, cos, pi
NMAX=250000
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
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
SH=[2,3,5,7,11,13]
prod=1.0
for q in SH: prod*=(1-1/q)
C=1.0/prod
sifted=[n for n in range(2,NMAX+1) if all(n%q for q in SH)]
M=100001; SC=300000.0
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**4 for i in range(M)]
h=(1/3)/(M-1); s=0.0
for i in range(M):
    w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*PHI2[i]
CPHI=s*h/3
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
def build(seed):
    rnd=random.Random(seed); w={}
    for n in sifted:
        if rnd.random() < min(1.0, C/log(n)): w[n]=log(n)
    return w
def G(w,N):
    tot=0.0; half=N//2
    for n,a in w.items():
        if n>=half: continue
        b=w.get(N-n)
        if b: tot+=a*b*PHI2[int((n/N-1/3)*SC)] if 0<=int((n/N-1/3)*SC)<M else 0.0
    return 2*tot/N
N0=20000; cnt=1500
Ns=[N0+2*i for i in range(cnt)]
print(f"随机筛模型: C={C:.3f}, M={cnt}")
for seed in [1,2,3]:
    w=build(seed)
    Z1=zs([(CPHI*sing(N)-G(w,N))/sig(N) for N in Ns])
    out=[]
    for k in [2,3]:
        Zk=zs([(CPHI*sing(k*N)-G(w,k*N))/sig(k*N) for N in Ns])
        out.append(f"k={k}:{corr(Z1,Zk):+.3f}")
    print(f"  seed={seed}: " + "   ".join(out))
