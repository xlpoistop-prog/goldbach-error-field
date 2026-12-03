import math
exec(open('kscan.py').read().split('N0=20000')[0])
I4=0.091146
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=20000; cnt=1500
Ns=[N0+2*i for i in range(cnt)]
E={}
for k in [1,2,3,5,11,6]:
    if k*max(Ns)>NMAX-2: continue
    E[k]=[err(k*N) for N in Ns]
print(f"M={cnt}")
print(f"{'β':>5} " + " ".join(f"{'k='+str(k):>8}" for k in [2,3,5,11,6] if k in E))
for beta in [0.0,0.25,0.5,0.75,1.0]:
    def sg(N): return (sing(N)**beta)*log(N)/math.sqrt(N)
    Z1=zs([E[1][i]/sg(Ns[i]) for i in range(cnt)])
    row=[]
    for k in [2,3,5,11,6]:
        if k not in E: continue
        Zk=zs([E[k][i]/sg(k*Ns[i]) for i in range(cnt)])
        row.append(f"{corr(Z1,Zk):+8.3f}")
    print(f"{beta:5.2f} " + " ".join(row))
# 秩相关 (Spearman) 对照
def rank(v):
    idx=sorted(range(len(v)), key=lambda i:v[i]); r=[0]*len(v)
    for pos,i in enumerate(idx): r[i]=pos
    return r
def spear(a,b): return corr(zs(rank(a)),zs(rank(b)))
print("\nSpearman (β=0.5):")
for k in [2,3,5,11,6]:
    if k not in E: continue
    print(f"  k={k:2d}: rho = {spear(E[1],E[k]):+.3f}")
