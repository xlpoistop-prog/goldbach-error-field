import numpy as np
from math import log
N0=8000; M=900; k=2
NMAX=k*(N0+2*M)+10
sv=np.ones(NMAX+1,dtype=bool); sv[:2]=False
for i in range(2,int(NMAX**0.5)+1):
    if sv[i]: sv[i*i::i]=False
lam=np.zeros(NMAX+1)
for p in np.nonzero(sv)[0]:
    pk=int(p); lp=log(int(p))
    while pk<=NMAX: lam[pk]=lp; pk*=int(p)
J=1<<17
def parts(N):
    n=np.arange(N+1)
    u=n/N
    w=np.where((u>0)&(u<1),16*u*u*(1-u)*(1-u),0.0)
    a=lam[:N+1]*w
    S=np.fft.rfft(a,J)
    j=np.arange(len(S))
    ph=np.exp(2j*np.pi*j*N/J)
    contrib=(2.0/J)*np.real(S*S*ph)
    contrib[0]/=2; contrib[-1]/=2
    return contrib                      # 各 j 对 G(N) 的卷积贡献
Ns=[N0+2*i for i in range(M)]
bins=np.unique(np.round(np.logspace(0,np.log10(J/2),18)).astype(int))
bins=np.concatenate(([0],bins))
print("bins:",bins[:6],"...",bins[-3:],flush=True)
agg1=np.zeros(len(bins)-1); aggk1=np.zeros(len(bins)-1); aggk=np.zeros(len(bins)-1)
E1=[]; Ek=[]
for N in Ns:
    c1=parts(N); ck=parts(k*N)
    E1.append(c1.sum()); Ek.append(ck.sum())
    a=np.add.reduceat(c1,bins[:-1]); b=np.add.reduceat(ck,bins[:-1])
    agg1+=a*a; aggk1+=a*b; aggk+=b*b
E1=np.array(E1); Ek=np.array(Ek)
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
main1=np.array([s2(N)*N*CP for N in Ns]); maink=np.array([s2(k*N)*k*N*CP for N in Ns])
err1=main1-E1; errk=maink-Ek
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
def corr(a,b): return float((zs(a)*zs(b)).mean())
print(f"M={M}  噪声={1/np.sqrt(M):.4f}  总相关 c(k)={corr(err1,errk):+.4f}")
# 各段贡献与总误差的相关
bins_l=bins
segc1=np.zeros((len(bins)-1,M)); segck=np.zeros((len(bins)-1,M))
for idx,N in enumerate(Ns):
    c1=parts(N); ck=parts(k*N)
    segc1[:,idx]=-np.add.reduceat(c1,bins[:-1])
    segck[:,idx]=-np.add.reduceat(ck,bins[:-1])

def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
segc1=segc1-segc1.mean(1,keepdims=True); segck=segck-segck.mean(1,keepdims=True)
C=np.zeros((len(bins)-1,len(bins)-1))
for a_ in range(len(bins)-1):
    for b_ in range(len(bins)-1):
        C[a_,b_]=float((segc1[a_]*segck[b_]).mean())
s1=segc1.std(1); sk=segck.std(1)
Cn=C/np.outer(s1,sk)
tot=float((zs(err1)*zs(errk)).mean())
print(f"M={M}  c(k)={tot:+.4f}   sum(C)/Var = {C.sum()/(err1.std()*errk.std()):+.4f}")
print("\n各 (段,段) 对总协方差的贡献 (归一化后):")
idx=np.dstack(np.unravel_index(np.argsort(-np.abs(C)),C.shape))[0][:10]
for (a_,b_) in idx:
    print(f"  [{bins[a_]:6d}..{bins[a_+1]:6d}] × [{bins[b_]:6d}..{bins[b_+1]:6d}]  cov贡献={C[a_,b_]/(err1.std()*errk.std()):+.4f}  (段内相关 {Cn[a_,b_]:+.3f})")
