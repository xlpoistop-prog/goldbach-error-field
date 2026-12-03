import math, random
exec(open('kscan2.py').read().split('print(f"{')[0])
def corr(a,b): return sum(x*y for x,y in zip(a,b))/len(a)
Ks=[2,3,4,5,7,8,9,11,13,16,25,27,6,10,14,21,22,26,33,35]
print(f"{'k':>3} {'k的分解':>10} {'ω(k)':>5} {'r(kN)':>8} {'r(kN+2)':>9}")
for k in Ks:
    if k*max(Ns)>NMAX-2: continue
    def fac(n):
        f=[]; d=2
        while d*d<=n:
            if n%d==0:
                f.append(d)
                while n%d==0: n//=d
            d+=1
        if n>1: f.append(n)
        return f
    Zk=zser([err(k*N)/sig(k*N) for N in Ns])
    Zs=zser([err(k*N+2)/sig(k*N+2) for N in Ns])
    f=fac(k)
    print(f"{k:3d} {str(f):>10} {len(f):5d} {corr(Z1,Zk):+8.4f} {corr(Z1,Zs):+9.4f}")
