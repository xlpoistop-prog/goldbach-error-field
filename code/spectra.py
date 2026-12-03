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
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
C2=1.0
for p in [i for i in range(3,200000) if all(i%q for q in range(2,int(i**0.5)+1))]:
    C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def Y(N):
    k=np.arange(0,N//2+1); m=N-k
    a=lam[:N+1]*phi(np.arange(N+1)/N)
    val=(2*float(np.dot(a[:N//2],a[m][:-1]))+float(a[N//2]*a[m][-1]))
    return s2(N)*N*CP-val
KS=[1,2,3,4,6]
N0=12000; M=5000
Ns=np.array([N0+2*i for i in range(M)])
X=np.zeros((M,5))
for j,k in enumerate(KS):
    X[:,j]=[Y(int(k*N)) for N in Ns]
    print("series",k,"done",flush=True)
X=(X-X.mean(0))/X.std(0)
Cm=np.corrcoef(X.T)
w=np.linalg.eigvalsh(Cm)[::-1]
print("\n相关矩阵:"); print(np.array2string(Cm,precision=4,suppress_small=True))
print("\n特征值:",np.array2string(w,precision=4))
print("前两个累积方差占比: %.4f %.4f"%(w[0]/5,w[:2].sum()/5))
wv,V=np.linalg.eigh(Cm); v1=V[:,-1]
print("第一本征向量:",np.array2string(v1/v1[0],precision=3))
# 块置换零分布
rng=np.random.default_rng(11); B=200; blk=100
null=np.zeros((B,5))
for b in range(B):
    Xs=np.zeros_like(X)
    for j in range(5):
        perm=rng.permutation(M//blk)
        idx=np.concatenate([np.arange(p*blk,(p+1)*blk) for p in perm])
        Xs[:,j]=X[idx,j]
    null[b]=np.linalg.eigvalsh(np.corrcoef(Xs.T))[::-1]
print("\n块置换零分布 (B=%d):"%B)
print("  mean:",np.array2string(null.mean(0),precision=3))
print("  sd  :",np.array2string(null.std(0),precision=3))
print("  实测-零均值 (sd):",np.array2string((w-null.mean(0))/null.std(0),precision=2))
