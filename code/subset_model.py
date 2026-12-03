import numpy as np, sys
from math import gcd
X=60000; N0=12000; M=20000; AL=0.56; SEED=int(sys.argv[1])
sv=np.ones(X+1,dtype=bool); sv[:2]=False
for i in range(2,int(X**0.5)+1):
    if sv[i]: sv[i*i::i]=False
alive=np.ones(X+1,dtype=bool); alive[:2]=False
rng=np.random.default_rng(SEED); rem={}
for p in np.nonzero(sv)[0]:
    p=int(p)
    if p**(1.0/AL)>X: break
    r=rng.integers(0,p); rem[p]=int(r)
    st=int(np.ceil(p**(1.0/AL))); st=st+((r-st)%p)
    if st<=X: alive[st::p]=False
PR=np.array(sorted(rem.keys())); rv=np.array([rem[int(p)] for p in PR],dtype=float)
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
def C(N):
    k=np.arange(0,N//2+1)
    a=alive[0:N//2+1]*phi(k/N); b=alive[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
def main(Narr):
    B1=(Narr/3.0)**AL; B2=(2*Narr/3.0)**AL; lv=np.zeros(len(Narr))
    for i in range(len(PR)):
        p=PR[i]; r=rv[i]
        hit=((Narr-2*r)%p)==0
        pair=np.where(hit,(p-1)/p,(p-2)/p); single=(p-1)/p
        lv+=np.log(np.where(p<=B1,pair,np.where(p<=B2,single,1.0)))
    return Narr*CP*np.exp(lv)
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
# Q=210 的既约类前缀
Q=210; units=[a for a in range(Q) if gcd(a,Q)==1]
pref={}
for a in units:
    m=np.zeros(X+1); idx=np.nonzero(alive)[0]; sel=idx[idx%Q==a]; m[sel]=1
    pref[a]=np.cumsum(m)
def fQ(n):
    f=1.0
    for p in (2,3,5,7):
        if n%p!=0: f*=(p-2)/(p-1)
    return f
Ns=np.arange(N0,N0+2*M,2)
Cv=np.array([C(int(n)) for n in Ns]); e=(main(Ns.astype(float))-Cv)/main(Ns.astype(float))
z=zs(e)
A=np.zeros(len(Ns))
for i,n in enumerate(Ns):
    n=int(n); lo=int(n//3); hi=int(2*n//3); Na=n%Q
    tot=int(np.sum(alive[lo:hi+1]))
    m=0
    for a in units:
        if gcd((Na-a)%Q,Q)!=1: continue
        m+=int(pref[a][hi+1]-pref[a][lo])
    A[i]=(m-fQ(n)*tot)/np.sqrt(max(fQ(n)*tot,1.0))
Am=zs(A)
ii=np.arange(len(z))
print(f"seed={SEED}  corr(ε,Δ_A)={float((z*Am).mean()):+.4f}  " +
      f"lag210={float((z[:-105]*z[105:]).mean()):+.4f}", flush=True)
