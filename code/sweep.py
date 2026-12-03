import numpy as np, sys, pickle, time
from math import log
X=int(sys.argv[1]); SEED=int(sys.argv[2])
rng=np.random.default_rng(SEED)
sv=np.ones(X+1,dtype=bool); sv[:2]=False
for i in range(2,int(X**0.5)+1):
    if sv[i]: sv[i*i::i]=False
alive=np.ones(X+1,dtype=bool); alive[:2]=False
rem={}
t0=time.time()
for p in np.nonzero(sv)[0]:
    p=int(p)
    if p*p>X: break
    r=int(rng.integers(0,p)); rem[p]=r
    start=p*p                        # 只对 n >= p² 生效  ⟹ n 只被 p ≤ √n 筛
    start=start+((r-start)%p)
    if start<=X: alive[start::p]=False
print(f"X={X} seed={SEED} 存活={int(alive.sum())}  用时={time.time()-t0:.1f}s")
for n in [1000,10000,100000,X]:
    lo=int(n*0.9); hi=n
    d=alive[lo:hi].mean()
    print(f"  n≈{n:8d}: 密度={d:.5f}  e^-γ/log n={0.5615/log(n):.5f}  1.1228/log n={1.1228/log(n):.5f}  比={d*log(n):.4f}")
np.save(f'sw_{X}_{SEED}.npy',alive); pickle.dump(rem,open(f'swr_{X}_{SEED}.pkl','wb'))
