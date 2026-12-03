exec(open('tern_np2.py').read().split('N0=4000')[0])
import numpy as np, time
def detrend(v,w=51):
    k=np.ones(w)/w
    sm=np.convolve(v,k,'same')
    edge=w//2
    out=v-sm
    out[:edge]=v[:edge]-v[:edge].mean(); out[-edge:]=v[-edge:]-v[-edge:].mean()
    return out
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
def corr(a,b): return float((a*b).mean())
def study(N0,M,k=3,label=""):
    Ns=np.array([N0+1+2*i for i in range(M)])
    val=np.array([R3w(int(N)) for N in Ns])
    main=np.array([s3(int(N))*N*N*I3 for N in Ns])
    valk=np.array([R3w(int(k*N)) for N in Ns])
    maink=np.array([s3(int(k*N))*(k*N)**2*I3 for N in Ns])
    Y=main-val; Yk=maink-valk
    san=val.sum()/main.sum()
    c3=corr(zs(Y),zs(Yk))
    h=M//2
    c3a=corr(zs(Y[:h]),zs(Yk[:h])); c3b=corr(zs(Y[h:]),zs(Yk[h:]))
    yd,ykd=detrend(Y),detrend(Yk)
    c3d=corr(zs(yd),zs(ykd))
    rng=np.random.default_rng(7); null=[]
    for _ in range(200):
        p=rng.permutation(Y); null.append(corr(zs(p),zs(Yk)))
    null=np.array(null)
    print(f"N0={N0:6d} M={M:5d} sanity={san:.5f}  c(3)={c3:+.4f}  "
          f"split=({c3a:+.4f},{c3b:+.4f})  detrended={c3d:+.4f}  "
          f"null: mean={null.mean():+.4f} sd={null.std():.4f}",flush=True)
    return c3
t0=time.time()
for N0,M in [(4000,4000),(8000,4000),(16000,3000),(32000,2000)]:
    study(N0,M)
print("total %.1f s"%(time.time()-t0))
