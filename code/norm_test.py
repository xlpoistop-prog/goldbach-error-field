import numpy as np
from math import log
NMAX=15*40000+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
idx=np.nonzero(lam)[0]; idx=idx[idx>=2]
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
def R2w(N):
    a=lam[:N+1]*phi(np.arange(N+1)/N)
    k=np.arange(0,N//2+1); m=N-k
    return (2*float(np.dot(a[:N//2],a[m][:-1]))+float(a[N//2]*a[m][-1]))
pr=[i for i in range(2,200000) if all(i%q for q in range(2,int(i**0.5)+1))]
C2=1.0
for p in pr:
    if p>2: C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
CP=256.0/630.0
N0=12000; M=3000
Ns=np.array([N0+2*i for i in range(M)])
e=np.array([s2(int(N))*N*CP-R2w(int(N)) for N in Ns])
lg=np.log(Ns)
def den_of(kind,Narr):
    if kind=='A': return np.sqrt(np.array([s2(int(N)) for N in Narr]))*np.log(Narr)/np.sqrt(Narr)
    if kind=='B': return np.log(Narr)/np.sqrt(Narr)
    if kind=='C': return np.sqrt(Narr)*np.log(Narr)
    if kind=='D': return np.ones(len(Narr))
    return None
def emp_den(v,bs=200):
    d=np.ones(len(v))
    for i in range(0,len(v),bs):
        seg=v[i:i+bs]; d[i:i+bs]=seg.std()
    return d
print(f"{'归一化':<24} {'c(2)':>9} {'c(3)':>9} {'c(6)':>9}")
for kind,name in [('A','A: √𝔖·logN/√N'),('B','B: logN/√N'),('C','C: √N·logN'),
                  ('D','D: 常数 1'),('E','E: 经验 sd')]:
    den=den_of(kind,Ns) if kind!='E' else emp_den(e)
    Z=zs(e/den)
    out=[]
    for k in [2,3,6]:
        kN=k*Ns
        ek=np.array([s2(int(N))*N*CP-R2w(int(N)) for N in kN])
        denk=den_of(kind,kN) if kind!='E' else emp_den(ek)
        out.append(float((Z*zs(ek/denk)).mean()))
    print(f"{name:<24} {out[0]:+9.4f} {out[1]:+9.4f} {out[2]:+9.4f}",flush=True)
