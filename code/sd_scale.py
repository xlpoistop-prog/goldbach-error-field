import math, time
from math import log, cos, pi
NMAX=10_000_000
t0=time.time()
sv=bytearray([1])*(NMAX+1); sv[0]=sv[1]=0
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]:
        sv[i*i::i]=bytearray(len(range(i*i,NMAX+1,i)))
primes=[i for i in range(2,NMAX+1) if sv[i]]
lam={}
for p in primes:
    pk=p; lp=log(p)
    while pk<=NMAX: lam[pk]=lp; pk*=p
pp=sorted(lam)
print("sieve+pp done %.1fs, primes=%d pp=%d"%(time.time()-t0,len(primes),len(pp)),flush=True)

M=200001
PHI2=[cos(pi*(-1+2*i/(M-1))/2)**8 for i in range(M)]
def cphi():
    h=(1/3)/(M-1); s=0.0
    for i in range(M):
        w=1 if i in (0,M-1) else (4 if i%2 else 2)
        s+=w*PHI2[i]
    return s*h/3
CPHI=cphi()
C2=1.0
for p in primes:
    if p>3e5: break
    if p>2: C2*=(1-1/(p-1)**2)
def sing(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
SC=600000.0
def window(Na,count):
    E=[]
    for N in range(Na,Na+2*count,2):
        s=0.0; half=N//2
        for n in pp:
            if n>=half: break
            lm=lam.get(N-n)
            if lm:
                idx=int((n/N-1/3)*SC)
                if 0<=idx<M: s+=lam[n]*lm*PHI2[idx]
        E.append(CPHI*sing(N)-2*s/N)
    me=sum(E)/len(E); sd=(sum((x-me)**2 for x in E)/len(E))**0.5
    return sd,me
print(f"c_phi={CPHI:.6f}")
print(f"{'N':>12} {'sd':>11} {'sd*√N/logN':>13} {'sd/(cphi*S)':>12}")
for Na,cnt in [(200000,1500),(1000000,800),(3000000,400),(10000000,200)]:
    sd,me=window(Na,cnt)
    N=Na+cnt
    print(f"{Na:12d} {sd:11.6f} {sd*math.sqrt(N)/log(N):13.5f} {sd/(CPHI*1.76):12.5f}",flush=True)
