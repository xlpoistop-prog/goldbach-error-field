import numpy as np, pickle, sys
from math import log
X=2000000; N0=4000; M=2000
KS=[30,210]
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
mode=sys.argv[1]
if mode=='data':
    NMAX=int(X)+10
    sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
    for i in range(2,int(NMAX**0.5)+1):
        if sv[i]: sv[i*i::i]=False
    lam=np.zeros(NMAX+1)
    for p in np.nonzero(sv)[0]:
        pk=int(p); lp=log(int(p))
        while pk<=NMAX: lam[pk]=lp; pk*=int(p)
    C2=1.0
    for p in [i for i in range(3,200000) if all(i%q for q in range(2,int(i**0.5)+1))]:
        C2*=(1-1/(p-1)**2)
    def s2(n0):
        s=2*C2; n=n0; d=2
        while d*d<=n:
            if n%d==0:
                if d>2: s*=(d-1)/(d-2)
                while n%d==0: n//=d
            d+=1
        if n>2: s*=(n-1)/(n-2)
        return s
    def G(N):
        k=np.arange(0,N//2+1)
        a=lam[0:N//2+1]*phi(k/N); b=lam[N-k]*phi((N-k)/N)
        return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
    def eps(N):
        m=s2(N)*N*CP; return (m-G(N))/m
else:
    SEED=int(sys.argv[2]); AL=float(sys.argv[3])
    alive=np.load(f'sa_{X}_{SEED}_{AL}.npy'); rem=pickle.load(open(f'sar_{X}_{SEED}_{AL}.pkl','rb'))
    PR=np.array(sorted(rem.keys())); rv=np.array([rem[int(p)] for p in PR],dtype=float)
    def C(N):
        k=np.arange(0,N//2+1)
        a=alive[0:N//2+1]*phi(k/N); b=alive[N-k]*phi((N-k)/N)
        return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
    def main_vec(Narr):
        B1=(Narr/3.0)**AL; B2=(2*Narr/3.0)**AL; lv=np.zeros(len(Narr))
        for i in range(len(PR)):
            p=PR[i]; r=rv[i]
            hit=((Narr-2*r)%p)==0
            pair=np.where(hit,(p-1)/p,(p-2)/p); single=(p-1)/p
            lv+=np.log(np.where(p<=B1,pair,np.where(p<=B2,single,1.0)))
        return Narr*CP*np.exp(lv)
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=np.arange(N0,N0+2*M,2)
if mode=='data':
    e1=zs(np.array([eps(int(N)) for N in Ns]))
    out=[]
    for k in KS:
        ek=zs(np.array([eps(k*int(N)) for N in Ns]))
        out.append(float((e1*ek).mean()))
else:
    C1=np.array([C(int(N)) for N in Ns]); m1=main_vec(Ns.astype(float))
    e1=zs(m1-C1)
    out=[]
    for k in KS:
        kN=k*Ns
        Ck=np.array([C(int(N)) for N in kN]); mk=main_vec(kN.astype(float))
        out.append(float((e1*zs(mk-Ck)).mean()))
print(f"{mode} "+(sys.argv[2] if mode!='data' else '')+f"  c(30)={out[0]:+.4f}  c(210)={out[1]:+.4f}  差={out[1]-out[0]:+.4f}",flush=True)
