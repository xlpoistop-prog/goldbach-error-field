# [UNUSABLE] Hawkins 序贯筛的主项：合数模数使局部密度不独立，乘积公式不成立（sanity 0.09-0.91）。
# 建表 hawkins.py/haw2.py 可用；本文件的主项不可用。
import numpy as np, pickle, sys
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2]); N0=12000; M=5000
alive=np.load(f'haw_{X}_{SEED}.npy')
res=pickle.load(open(f'hawr_{X}_{SEED}.pkl','rb'))
res={k:v for k,v in res.items() if k<=1500}
PR=np.array(sorted(res.keys()))
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
CP=256.0/630.0
def C(N):
    k=np.arange(0,N//2+1)
    a=alive[0:N//2+1]*phi(k/N); b=alive[N-k]*phi((N-k)/N)
    return 2*float(np.dot(a[:-1],b[:-1]))+float(a[-1]*b[-1])
def main(N):
    v=1.0
    for p in PR:
        p=int(p); r=res[p]
        cnt=p-1 if (N-2*r)%p==0 else p-2
        v*=cnt/p
    return N*CP*v
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
Ns=np.array([N0+2*i for i in range(M)])
C1=np.array([C(int(N)) for N in Ns]); m1=np.array([main(int(N)) for N in Ns])
print(f"seed={SEED} sanity C/main = {C1.sum()/m1.sum():.5f}")
e1=m1-C1; sd1=e1.std()/m1.mean()
Ck=np.array([C(int(2*N)) for N in Ns]); mk=np.array([main(int(2*N)) for N in Ns])
ek=mk-Ck
print(f"  sd(ε)  = {sd1:.4f}     c(2) = {float((zs(e1)*zs(ek)).mean()):+.4f}")
