import math
exec(open('deficit_scale.py').read().split('print(f"c_phi')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
print(f"{'N0':>9} {'M':>5} {'corr(e(N),e(2N))':>18} {'corr(e(N),e(3N))':>18}")
for N0,cnt in [(20000,600),(100000,500),(500000,300),(1000000,200)]:
    Ns=[N0+2*i for i in range(cnt)]
    E=[CPHI*sing(N)-G(N) for N in Ns]
    Z1=zs([E[i]/sig(Ns[i]) for i in range(cnt)])
    line=[]
    for k in [2,3]:
        if k*max(Ns)>NMAX-2: line.append("      —"); continue
        Ek=[CPHI*sing(k*N)-G(k*N) for N in Ns]
        Zk=zs([Ek[i]/sig(k*Ns[i]) for i in range(cnt)])
        line.append(f"{corr(Z1,Zk):+18.3f}")
    print(f"{N0:9d} {cnt:5d} " + " ".join(line))
