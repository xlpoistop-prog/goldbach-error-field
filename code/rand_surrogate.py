import numpy as np
from math import log
NMAX=400000
n=np.arange(NMAX+1,dtype=np.float64)
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
def conv(a):
    L=2*len(a)-1; nfft=1<<(L-1).bit_length()
    f=np.fft.rfft(a,nfft); return np.fft.irfft(f*f,nfft)[:L]
def zs(v):
    v=np.asarray(v); return (v-v.mean())/v.std()
def corr(a,b): return float((a*b).mean())
rng=np.random.default_rng(12345)
# 随机筛集: P(n in S)=1/log n, 权重 log n  (E[w]=1, 与 Λ 同均值)
prob=np.zeros(NMAX+1); prob[3:]=1/np.log(n[3:])
S=(rng.random(NMAX+1)<prob)
w=np.where(S, np.log(np.maximum(n,2)), 0.0)
w[:3]=0
print("random set density check: mean w(n)=%.4f (应为1)"%w[1000:].mean())
def model(N, kind="3"):
    a=w[:N+1]*phi(np.arange(N+1)/N)
    c=conv(a)
    if kind=="3": return float(np.dot(a, c[N::-1][:N+1]))
    idx=np.arange(0,N//2+1); m=N-idx
    return (2*float(np.dot(a[:N//2],a[m][:-1]))+float(a[N//2]*a[m][-1]))
def main_rand(N, kind="3"):
    # E[count] = 三元卷积 of 权重 (密度为1)
    a=phi(np.arange(N+1)/N)
    c=conv(a)
    if kind=="3": return float(np.dot(a, c[N::-1][:N+1]))
    idx=np.arange(0,N//2+1); m=N-idx
    return (2*float(np.dot(a[:N//2],a[m][:-1]))+float(a[N//2]*a[m][-1]))
print(f"{'N0':>7} {'tern c(3)':>10} {'bin c(3)':>10}")
for N0,M in [(4000,500),(8000,400),(16000,300)]:
    Ns=np.array([N0+1+2*i for i in range(M)])
    t=np.array([main_rand(int(N),"3")-model(int(N),"3") for N in Ns])
    tk=np.array([main_rand(int(3*N),"3")-model(int(3*N),"3") for N in Ns])
    Ns2=2*Ns
    b=np.array([main_rand(int(N),"2")-model(int(N),"2") for N in Ns2])
    bk=np.array([main_rand(int(3*N),"2")-model(int(3*N),"2") for N in Ns2])
    print(f"{N0:7d} {corr(zs(t),zs(tk)):+10.4f} {corr(zs(b),zs(bk)):+10.4f}",flush=True)
