import math
exec(open('kscan.py').read().split('N0=20000')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=20000; cnt=1500
Ns=[N0+2*i for i in range(cnt)]
Z1=zs([err(N)/sig(N) for N in Ns])
Ks=[2,3,4,5,6,7,8,9,10,11,13,14,15,16,21,22,25,27]
print(f"M={cnt}  噪声≈{1/math.sqrt(cnt):.3f}")
print(f"{'k':>3} {'r':>8} {'p|N 子样':>10} {'p∤N 子样':>10}")
res={}
for k in Ks:
    Zk=zs([err(k*N)/sig(k*N) for N in Ns])
    res[k]=corr(Z1,Zk)
    odd=[q for q in [3,5,7,11,13,17,19,23] if k%q==0]
    if odd:
        p=min(odd)
        i1=[i for i,N in enumerate(Ns) if N%p==0]
        i2=[i for i,N in enumerate(Ns) if N%p!=0]
        def sub(idx):
            a=[Z1[i] for i in idx]; b=[Zk[i] for i in idx]
            return corr(zs(a),zs(b))
        print(f"{k:3d} {res[k]:+8.3f} {sub(i1):+10.3f} {sub(i2):+10.3f}")
    else:
        print(f"{k:3d} {res[k]:+8.3f} {'—':>10} {'—':>10}")
print("\n几何衰减检验 corr(p^a):")
for p,alist in [(2,[2,4,8,16]),(3,[3,9,27]),(5,[5,25])]:
    print(f"  p={p}: " + "  ".join(f"{a}:{res.get(a,float('nan')):+.3f}" for a in alist if a in res))
print("\n因子分解检验 corr(k) vs ∏corr(p^a):")
def fac(n):
    f=[]; d=2
    while d*d<=n:
        if n%d==0:
            a=0
            while n%d==0: n//=d; a+=1
            f.append((d,a))
        d+=1
    if n>1: f.append((n,1))
    return f
for k in [6,10,14,15,21,22]:
    pred=1.0
    for p,a in fac(k):
        pred*=res.get(p**a, res.get(p,float('nan')))
    print(f"  k={k:2d}: 实测 {res[k]:+.3f}   预测 {pred:+.3f}   差 {res[k]-pred:+.3f}")
