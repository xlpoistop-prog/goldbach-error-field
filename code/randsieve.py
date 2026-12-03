import numpy as np, sys, time
from math import log, sqrt
X=int(sys.argv[1]); SEED=int(sys.argv[2])
rng=np.random.default_rng(SEED)
# 素数表
sv=np.ones(X+1,dtype=bool); sv[:2]=False
for i in range(2,int(X**0.5)+1):
    if sv[i]: sv[i*i::i]=False
PR=np.nonzero(sv)[0].astype(np.int64)
alive=np.ones(X+1,dtype=bool); alive[:2]=False
res={}
t0=time.time()
for p in PR:
    p=int(p)
    if p*p>X: break
    r=int(rng.integers(0,p)); res[p]=r
    alive[r::p]=False
alive[:2]=False
print(f"X={X} seed={SEED} survivors={int(alive.sum())} 密度={alive.sum()/X:.5f} 1/logX={1/log(X):.5f} 比={alive.sum()/X*log(X):.4f}  time={time.time()-t0:.1f}s")
np.save(f'rs_{X}_{SEED}.npy',alive)
import pickle; pickle.dump(res,open(f'rsr_{X}_{SEED}.pkl','wb'))
