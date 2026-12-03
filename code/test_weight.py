import math
from math import log, cos, pi
exec(open('deficit_scale.py').read().split('M=100001; SC=300000.0')[0])
M=100001; SC=300000.0
def build(power):
    P=[cos(pi*(-1+2*i/(M-1))/2)**power for i in range(M)]
    h=(1/3)/(M-1); s=0.0
    for i in range(M):
        w=1 if i in (0,M-1) else (4 if i%2 else 2); s+=w*P[i]
    return P, s*h/3
PA,CPA=build(4)     # φ=cos², φ²=cos⁴
PB,CPB=build(8)     # φ=cos⁴, φ²=cos⁸
def makeG(P,CP):
    def G(N):
        tot=0.0; half=N//2
        for n in pp:
            if n>=half: break
            lm=lam.get(N-n)
            if lm:
                idx=int((n/N-1/3)*SC)
                if 0<=idx<M: tot+=lam[n]*lm*P[idx]
        return 2*tot/N
    return G
I4=0.091146  # weight A; B 用 0.065460
def zs(v):
    m=sum(v)/len(v); sd=math.sqrt(sum((x-m)**2 for x in v)/len(v)); return [(x-m)/sd for x in v]
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
N0=12000; cnt=15000
Ns=[N0+2*i for i in range(cnt)]
print(f"M={cnt} 噪声≈{1/math.sqrt(cnt):.4f}",flush=True)
for tag,P,CP in [("A(cos4)",PA,CPA),("B(cos8)",PB,CPB)]:
    G=makeG(P,CP)
    def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
    Z1=zs([(CP*sing(N)-G(N))/sig(N) for N in Ns])
    out=[]
    for k in [2,3]:
        Zk=zs([(CP*sing(k*N)-G(k*N))/sig(k*N) for N in Ns])
        out.append(f"k={k}:{corr(Z1,Zk):+.4f}")
    print(f"  权重 {tag} c_phi={CP:.4f}: " + "  ".join(out),flush=True)
# 条件分析 (权重A): 按 v_2(N) 分组
G=makeG(PA,CPA)
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
Y1=[(CPA*sing(N)-G(N))/sig(N) for N in Ns]
Y2=[(CPA*sing(2*N)-G(2*N))/sig(2*N) for N in Ns]
def v2(N):
    c=0
    while N%2==0: N//=2; c+=1
    return c
print("\n条件分析: 按 v_2(N) 分组的 c(2)",flush=True)
for v in [1,2,3,4]:
    idx=[i for i,N in enumerate(Ns) if v2(N)==v]
    if len(idx)<200: continue
    a=zs([Y1[i] for i in idx]); b=zs([Y2[i] for i in idx])
    print(f"  v_2={v}: n={len(idx):5d}  c(2) = {corr(a,b):+.4f}  (噪声 {1/math.sqrt(len(idx)):.3f})",flush=True)
