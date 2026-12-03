import math
exec(open('kscan.py').read().split('N0=20000')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
for N0,cnt in [(20000,1200),(200000,600)]:
    Ns=[N0+2*i for i in range(cnt)]
    Z1=zs([err(N)/sig(N) for N in Ns])
    out=[]
    for k in [2,3,5,11]:
        if k*max(Ns)>NMAX-2: continue
        Zk=zs([err(k*N)/sig(k*N) for N in Ns])
        out.append(f"k={k}:{corr(Z1,Zk):+.3f}")
    print(f"N0={N0:7d} M={cnt:4d}   " + "   ".join(out))
