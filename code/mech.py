import math
exec(open('kscan.py').read().split('N0=20000')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
def mass(N):
    lo=N//3+1; hi=2*N//3
    s=0.0
    for n in pp:
        if n<lo: continue
        if n>hi: break
        s+=lam[n]
    return s - (hi-lo)          # 减去期望质量 (∫dx = 长度)
N0=20000; cnt=1500
Ns=[N0+2*i for i in range(cnt)]
E=[err(N)/sig(N) for N in Ns]
Mv=[mass(N) for N in Ns]
ZE=zs(E); ZM=zs(Mv)
print(f"M={cnt}")
print(f"corr(误差, 窗口素数质量涨落) = {corr(ZE,ZM):+.3f}")
print(f"\n{'k':>3} {'corr(e(N),e(kN))':>16} {'corr(M(N),M(kN))':>17}")
for k in [2,3,5,7,11,6,10]:
    if k*max(Ns)>NMAX-2: continue
    Ek=[err(k*N)/sig(k*N) for N in Ns]
    Mk=[mass(k*N) for N in Ns]
    print(f"{k:3d} {corr(ZE,zs(Ek)):+16.3f} {corr(ZM,zs(Mk)):+17.3f}")
