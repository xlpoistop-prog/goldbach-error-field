import numpy as np, sys, time
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(SEED)
alive=np.ones(X+1,dtype=bool); alive[:2]=False
t0=time.time(); ops=0
for k in range(2,X+1):
    if not alive[k]: continue
    r=int(rng.integers(0,k))          # 随机删去一个剩余类 mod k
    start=k+((r-k)%k)
    if start<=k: start+=k
    al=alive
    al[start::k]=False
    ops+=(X-start)//k+1
print(f"X={X} seed={SEED}  survivors={alive.sum()}  π(X)≈{X/log(X):.0f}  比值={alive.sum()/(X/log(X)):.4f}")
print(f"  work={ops}  time={time.time()-t0:.1f}s")
np.save(f'haw_{X}_{SEED}.npy',alive)
