exec(open('arcs.py').read().split('def contrib(N)')[0])
def contrib(N):
    n=np.arange(N+1); u=n/N
    w=np.where((u>0)&(u<1),16*u*u*(1-u)*(1-u),0.0)
    S=np.fft.rfft(lam[:N+1]*w,J)
    c=(2.0/J)*np.real(S*S*np.exp(2j*np.pi*js*N/J)); c[0]/=2; c[-1]/=2
    return c
C2=1.0
for p in [i for i in range(3,200000) if all(i%q for q in range(2,int(i**0.5)+1))]:
    C2*=(1-1/(p-1)**2)
def s2(N):
    s=2*C2; n=N; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
CP=256.0/630.0
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
edges=[0,2,4,8,16,32,65,10**9]
def qbin(q):
    for i in range(len(edges)-1):
        if edges[i]<=q<edges[i+1]: return i
    return len(edges)-2
nb=len(edges)-1
Bq=np.array([qbin(int(q)) for q in qs])
Ns=[N0+2*i for i in range(M)]
S1=np.zeros((nb,M)); Sk=np.zeros((nb,M)); TOT1=np.zeros(M); TOTk=np.zeros(M)
for idx,N in enumerate(Ns):
    c1=contrib(N); ck=contrib(k*N)
    TOT1[idx]=c1.sum(); TOTk[idx]=ck.sum()
    for b in range(nb):
        m=(Bq==b)
        S1[b,idx]=c1[m].sum(); Sk[b,idx]=ck[m].sum()
main1=np.array([s2(N)*N*CP for N in Ns]); maink=np.array([s2(k*N)*k*N*CP for N in Ns])
e1=main1-TOT1; ek=maink-TOTk
print(f"M={M} 总误差相关 c(k)={float((zs(e1)*zs(ek)).mean()):+.4f}")
print(f"\n{'q 区间':>14} {'bins':>6} {'段方差/总误差方差':>16} {'corr(该段(N), 总误差(kN))':>26}")
for b in range(nb):
    if S1[b].std()<1e-9: continue
    m=(Bq==b)
    print(f"{edges[b]:5d}-{edges[b+1] if edges[b+1]<10**9 else 999:5d} {m.sum():6d} {S1[b].var()/e1.var():16.3f} {float((zs(-S1[b])*zs(ek)).mean()):+26.4f}",flush=True)
