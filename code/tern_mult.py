exec(open('tern_np2.py').read().split('N0=4000')[0])
import numpy as np, time
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
def corr(a,b): return float((a*b).mean())
N0=8000; M=2000
t0=time.time()
Ns=np.array([N0+1+2*i for i in range(M)])
val=np.array([R3w(int(N)) for N in Ns]); main=np.array([s3(int(N))*N*N*I3 for N in Ns])
Y=main-val; Z=zs(Y)
print("ternary M=%d sanity=%.5f  (%.0f s)"%(M, val.sum()/main.sum(), time.time()-t0))
print(f"{'k':>4} {'ω(k)':>5} {'c(k)':>9}")
for k in [3,5,7,9,11,15,25,27,45]:
    vk=np.array([R3w(int(k*N)) for N in Ns]); mk=np.array([s3(int(k*N))*(k*N)**2*I3 for N in Ns])
    c=corr(Z,zs(mk-vk))
    om=1 if k in (3,5,7,9,11,25,27) else 2
    print(f"{k:4d} {om:5d} {c:+9.4f}",flush=True)
