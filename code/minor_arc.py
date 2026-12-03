import math, random, cmath
from math import log
N=1_000_000
sv=bytearray([1])*(N+1); sv[0]=sv[1]=0
for i in range(2,int(N**0.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(range(i*i,N+1,i)))
ps=[p for p in range(2,N+1) if sv[p]]
lp=[log(p) for p in ps]
S2=sum(x*x for x in lp)
print(f"N={N}  #primes={len(ps)}  √Σlog²p={math.sqrt(S2):.1f}")
random.seed(12345)
def S(alpha):
    s=0j
    for p,l in zip(ps,lp):
        s+=l*cmath.exp(2j*math.pi*p*alpha)
    return s
# 随机 α
vals=[]
for _ in range(150):
    a=random.random()
    vals.append(abs(S(a)))
rms=math.sqrt(sum(v*v for v in vals)/len(vals))
print(f"\n随机 α (150 个): RMS|S| = {rms:.1f}   RMS/√Σlog²p = {rms/math.sqrt(S2):.3f}  (随机相位 = 1.000)")
print(f"  max|S| = {max(vals):.1f}   min|S| = {min(vals):.1f}")
# 有理点 a/q
print(f"\n{'q':>3} {'max|S(a/q)|/N':>14}   备注")
for q in [2,3,4,5,7,11,13,17,23,50,100,997]:
    best=0
    for a in range(1,q):
        if math.gcd(a,q)==1:
            best=max(best,abs(S(a/q)))
    print(f"{q:3d} {best/N:14.4f}   (major arc 若 q 小)")
# 与 q 的关系
print("\n小 q 的峰值 (理论: |S(a/q)| ≈ N/φ(q) 量级)")
for q in [2,3,5,7,11]:
    tot=0
    for a in range(1,q):
        if math.gcd(a,q)==1: tot+=abs(S(a/q))
    print(f"  q={q}: 平均 |S(a/q)|/N = {tot/(q-1)/N:.4f}   1/φ(q)={1/(q-1):.4f}")
