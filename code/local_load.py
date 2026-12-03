import math
from math import log
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def vp(N,p):
    c=0
    while N%p==0: N//=p; c+=1
    return c
N0=20000; cnt=1500
Ns=[N0+2*i for i in range(cnt)]
Y=[(CPHI*sing(N)-G(N))/sig(N) for N in Ns]
print(f"M={cnt}  总 mean={sum(Y)/len(Y):+.4f}  sd={math.sqrt(sum((y-sum(Y)/len(Y))**2 for y in Y)/len(Y)):.4f}")
for p in [2,3,5,7,11]:
    g={}
    for i,N in enumerate(Ns): g.setdefault(vp(N,p),[]).append(Y[i])
    print(f"\np={p}:")
    for a in sorted(g):
        v=g[a]; m=sum(v)/len(v)
        sd=math.sqrt(sum((x-m)**2 for x in v)/len(v))
        print(f"   v_p={a}: n={len(v):4d}  mean={m:+.4f}  sd={sd:.4f}")
