import numpy as np, pickle, sys, time
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2])
rng=np.random.default_rng(SEED)
alive=np.ones(X+1,dtype=bool); alive[:2]=False
rem={}
t0=time.time()
for k in range(2,X+1):
    if not alive[k]: continue
    r=int(rng.integers(0,k)); rem[k]=r
    start=k+((r-k)%k)
    if start<=k: start+=k
    alive[start::k]=False
pb=[k for k in rem if k<=2000]
print(f"X={X} seed={SEED} survivors={int(alive.sum())} 密度比={alive.sum()/X*log(X):.4f} "
      f"work={time.time()-t0:.1f}s 小模数={len(pb)}",flush=True)
np.save(f'haw_{X}_{SEED}.npy',alive); pickle.dump(rem,open(f'hawr_{X}_{SEED}.pkl','wb'))
