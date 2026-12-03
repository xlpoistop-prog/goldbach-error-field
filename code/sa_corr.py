import numpy as np, pickle, sys
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2]); N0=int(sys.argv[3]); M=int(sys.argv[4])
AL=sys.argv[5]
alive=np.load(f'sa_{X}_{SEED}_{sys.argv[5]}.npy'); rem=pickle.load(open(f'sar_{X}_{SEED}_{sys.argv[5]}.pkl','rb'))
PR=np.array(sorted(rem.keys()))
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
def C(N):
    k=np.arange(0,N//2+1)
    a=alive[0:N//2+1]*phi(k/N); b=alive[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
def main(N):
    B1=int((N/3.0)**float(AL))      # 两数都被筛
    B2=int((2*N/3.0)**float(AL))    # 只有较大的被筛
    v=1.0
    for p in PR:
        p=int(p)
        if p>B2: break
        r=rem[p]
        if p<=B1:
            v*=((p-1) if (N-2*r)%p==0 else (p-2))/p
        else:
            v*=(p-1)/p
    return N*CP*v
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=np.array([N0+2*i for i in range(M)])
C1=np.array([C(int(N)) for N in Ns]); m1=np.array([main(int(N)) for N in Ns])
Ck=np.array([C(int(2*N)) for N in Ns]); mk=np.array([main(int(2*N)) for N in Ns])
e1=m1-C1; ek=mk-Ck
print(f"SWEEP X={X} seed={SEED} N0={N0}  sanity={C1.sum()/m1.sum():.4f}  "
      f"sd(ε)={e1.std()/m1.mean():.5f}  c(2)={float((zs(e1)*zs(ek)).mean()):+.4f}",flush=True)
