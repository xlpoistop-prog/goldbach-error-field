# [UNUSABLE] 特征枚举错误：生成元之间存在关系，product 给出 64 个而应为 8 个。
# 论文 6.6 已将其记为否定结果。
import math, cmath
from math import log
exec(open('deficit_scale.py').read().split('I4=0.091146')[0])
I4=0.091146
def sig(N): return 0.7*math.sqrt(sing(N)*I4)*log(N)/math.sqrt(N)
N0=12000; cnt=4000
Ns=[N0+2*i for i in range(cnt)]
Y=[(CPHI*sing(N)-G(N))/sig(N) for N in Ns]
m=sum(Y)/len(Y); sd=math.sqrt(sum((y-m)**2 for y in Y)/len(Y))
Z=[(y-m)/sd for y in Y]
def gens(q):
    U=[u for u in range(1,q) if math.gcd(u,q)==1]
    order=len(U)
    gs=[]
    covered={1}
    for g in U:
        if g in covered: continue
        x=g; pts=set()
        while x not in pts:
            pts.add(x); x=(x*g)%q
        if len(pts & covered)==0 or True:
            gs.append((g,order))
            covered|=pts
        if len(covered)==order: break
    return U,gs
def chars(q):
    U=[u for u in range(1,q) if math.gcd(u,q)==1]
    order=len(U)
    # 逐个元素累加生成元，保证覆盖
    gens=[]; covered={1}
    for g in U:
        if g in covered: continue
        x=g; pts=set()
        while x not in pts:
            pts.add(x); x=(x*g)%q
        gens.append((g,len(pts))); covered|=pts
        if len(covered)==order: break
    # 指数表
    exp=[]
    for k in range(prod_o:=1,1): pass
    import itertools
    idx={}
    for comb in itertools.product(*[range(o) for _,o in gens]):
        v=1
        for (g,o),e in zip(gens,comb): v=(v*pow(g,e,q))%q
        idx[v]=comb
    out=[]
    for comb in itertools.product(*[range(o) for _,o in gens]):
        vals={}
        ok=True
        for u in U:
            e=idx[u]; z=1+0j
            for (g,o),ei,ci in zip(gens,e,comb):
                z*=cmath.exp(2j*math.pi*ei*ci/o)
            vals[u]=z
        out.append(vals)
    return out
best=[]
for q in range(3,40,2):
    U=set(u for u in range(1,q) if math.gcd(u,q)==1)
    idx=[i for i,N in enumerate(Ns) if N%q in U]
    if len(idx)<200: continue
    Zs=[Z[i] for i in idx]
    ys=[(Y[i]) for i in idx]
    for vals in chars(q):
        chi=[vals[Ns[i]%q] for i in idx]
        mm=sum(chi)/len(chi); ss=math.sqrt(sum(abs(c-mm)**2 for c in chi)/len(chi))
        if ss<1e-9: continue
        chn=[(c-mm)/ss for c in chi]
        r=sum(chn[j]*Zs[j] for j in range(len(Zs)))/len(Zs)
        best.append((abs(r),q,r))
best.sort(key=lambda t: t[0], reverse=True)
print(f"M={cnt} (子样平均 {len(idx)})  噪声≈{1/math.sqrt(len(idx)):.3f}")
print("最强的 10 个特征分量:")
for a,q,r in best[:10]:
    print(f"   q={q:2d}  |corr|={a:.4f}  (实部 {r.real:+.4f})")
