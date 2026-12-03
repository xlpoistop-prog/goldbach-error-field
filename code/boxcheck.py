import math
exec(open('kscan.py').read().split('N0=20000')[0])
def sig(N): return 0.7*math.sqrt(sing(N)*0.091146)*log(N)/math.sqrt(N)
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def ebox(N):
    tot=0.0; lo=N//3+1
    for n in pp:
        if n<lo: continue
        if n>=2*N//3: break
        lm=lam.get(N-n)
        if lm: tot+=lam[n]*lm
    return (1/3.0)*sing(N)-tot/N
N0=20000; cnt=2000
Ns=[N0+2*i for i in range(cnt)]
Z1=zs([ebox(N) for N in Ns])
print(f"方波权重, M={cnt}, 噪声≈{1/math.sqrt(cnt):.3f}")
for k in [2,3,5,11,6]:
    if k*max(Ns)>NMAX-2: continue
    Zk=zs([ebox(k*N) for N in Ns])
    print(f"  k={k:2d}: r = {sum(a*b for a,b in zip(Z1,Zk))/len(Z1):+.4f}")
Zc=zs([err(N)/sig(N) for N in Ns])
print("\ncos^4 权重 (对照, 同样本):")
for k in [2,3]:
    Zk=zs([err(k*N)/sig(k*N) for N in Ns])
    print(f"  k={k:2d}: r = {sum(a*b for a,b in zip(Zc,Zk))/len(Zc):+.4f}")
