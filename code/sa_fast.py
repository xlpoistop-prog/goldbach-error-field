import numpy as np, pickle, sys, time
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2]); N0=int(sys.argv[3]); M=int(sys.argv[4]); AL=float(sys.argv[5])
alive=np.load(f'sa_{X}_{SEED}_{AL}.npy'); rem=pickle.load(open(f'sar_{X}_{SEED}_{AL}.pkl','rb'))
PR=np.array(sorted(rem.keys()))
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
t0=time.time()
Ns=np.arange(N0,N0+2*M,2)
def C(N):
    k=np.arange(0,N//2+1)
    a=alive[0:N//2+1]*phi(k/N); b=alive[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
C1=np.array([C(int(N)) for N in Ns]); Ck=np.array([C(2*int(N)) for N in Ns])
t1=time.time()
def main_vec(Narr):
    B1=(Narr/3.0)**AL; B2=(2*Narr/3.0)**AL
    logv=np.zeros(len(Narr)); pv=PR.astype(float); rv=np.array([rem[int(p)] for p in PR],dtype=float)
    for i in range(len(PR)):
        p=pv[i]; r=rv[i]
        hit=((Narr-2*r)%p)==0
        pair=np.where(hit,(p-1)/p,(p-2)/p)
        single=(p-1)/p
        f=np.where(p<=B1,pair,np.where(p<=B2,single,1.0))
        logv+=np.log(f)
    return Narr*CP*np.exp(logv)
m1=main_vec(Ns.astype(float)); mk=main_vec((2*Ns).astype(float))
t2=time.time()
e1=m1-C1; ek=mk-Ck
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
print(f"seed={SEED}  C:{t1-t0:.1f}s main:{t2-t1:.1f}s  sanity={C1.sum()/m1.sum():.4f}  "
      f"sd(ε)={e1.std()/m1.mean():.5f}  c(2)={float((zs(e1)*zs(ek)).mean()):+.4f}",flush=True)
