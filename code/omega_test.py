import math
from math import log, sqrt
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def omega(N):
    c=0; n=N; d=2
    while d*d<=n:
        if n%d==0:
            c+=1
            while n%d==0: n//=d
        d+=1
    if n>1: c+=1
    return c
N0=12000; cnt=3000
Ns=[N0+2*i for i in range(cnt)]
Y=[(CPHI*sing(N)-G(N))/sig(N) for N in Ns]
g={}
for N,y in zip(Ns,Y): g.setdefault(omega(N),[]).append(y)
print(f"{'ω(N)':>5} {'n':>5} {'mean':>8} {'sd':>7} {'skew':>7} {'kurt':>7}")
for k in sorted(g):
    v=g[k]; n=len(v); m=sum(v)/n
    sd=math.sqrt(sum((x-m)**2 for x in v)/n)
    sk=sum(((x-m)/sd)**3 for x in v)/n if sd>1e-9 else 0.0
    ku=sum(((x-m)/sd)**4 for x in v)/n if sd>1e-9 else 0.0
    print(f"{k:5d} {n:5d} {m:+8.3f} {sd:7.3f} {sk:+7.3f} {ku:7.3f}")
