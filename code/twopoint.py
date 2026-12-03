import math
X=400000; HMAX=80
lam=[0.0]*(X+HMAX+2)
for i in range(2,X+HMAX+2):
    if lam[i]==0.0 and all(i%q for q in range(2,int(i**0.5)+1)):
        pk=i
        while pk<=X+HMAX+1:
            lam[pk]=math.log(i); pk*=i
pp=[n for n in range(2,X+1) if lam[n]>0]
C2=1.0
for p in range(3,200000):
    if all(p%q for q in range(2,int(p**0.5)+1)): C2*=(1-1/(p-1)**2)
def sing(h):
    s=2*C2; n=h; d=2
    while d*d<=n:
        if n%d==0:
            n//=d
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
acc={h:0.0 for h in range(2,HMAX+1,2)}
for n in pp:
    ln=lam[n]
    for h in acc:
        v=lam[n+h]
        if v: acc[h]+=ln*v
print(f"{'h':>3} {'ΣΛΛ(n,n+h)':>14} {'实测/X':>10} {'𝔖(h)':>9} {'比值':>8}")
for h in range(2,61,6):
    print(f"{h:3d} {acc[h]:14.1f} {acc[h]/X:10.5f} {sing(h):9.5f} {acc[h]/X/sing(h):8.4f}")
vals=[acc[h]/X/sing(h) for h in acc]
print(f"\n比值范围: {min(vals):.4f} .. {max(vals):.4f}   (h=2..80 全部偶数)")
