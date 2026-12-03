import numpy as np, sys, pickle, time
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2]); ALPHA=float(sys.argv[3])
rng=np.random.default_rng(SEED)
sv=np.ones(X+1,dtype=bool); sv[:2]=False
for i in range(2,int(X**0.5)+1):
    if sv[i]: sv[i*i::i]=False
alive=np.ones(X+1,dtype=bool); alive[:2]=False
rem={}
for p in np.nonzero(sv)[0]:
    p=int(p)
    if p**(1.0/ALPHA)>X: break
    r=int(rng.integers(0,p)); rem[p]=r
    start=int(np.ceil(p**(1.0/ALPHA)))
    start=start+((r-start)%p)
    if start<=X: alive[start::p]=False
d=alive[int(X*0.9):X].mean()
print(f"alpha={ALPHA} X={X} seed={SEED} 密度={d:.5f}  d·log X={d*log(X):.4f}  (1.0=素数, 1.1229=√n筛)")
np.save(f'sa_{X}_{SEED}_{ALPHA}.npy',alive); pickle.dump(rem,open(f'sar_{X}_{SEED}_{ALPHA}.pkl','wb'))
