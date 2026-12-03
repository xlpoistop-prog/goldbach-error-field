# [WITHDRAWN] Wick/线性响应预测：核非正定（奇 h 未置零、对角元取值错），c_pred>1。
# 该文件的结论（两点相关给不出核）已作废；需要的是一次正确的四点连通计算。
import numpy as np
from math import log
N=20000
KMAX=10
def phi(u):
    t=16*u*u*(1-u)*(1-u); return np.where((u>0)&(u<1),t,0.0)
pr=[i for i in range(2,300000) if all(i%q for q in range(2,int(i**0.5)+1))]
C2=1.0
for p in pr:
    if p>2: C2*=(1-1/(p-1)**2)
def S(h):
    if h<=0: return 0.0
    s=2*C2; n=h; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: s*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: s*=(n-1)/(n-2)
    return s
def A_of(X):   # 配对权重 for count X
    n=np.arange(0,X+1)
    return phi(n/X)*phi((X-n)/X)
def crosscorr(a,b):
    L=len(a)+len(b)-1; n2=1<<(L-1).bit_length()
    fa=np.fft.rfft(a,n2); fb=np.fft.rfft(b,n2)
    return np.fft.irfft(fa*np.conj(fb),n2)[:L]   # index shift 0..L-1, h = idx-(len(b)-1)
def cov_pred(P,Q,diag_mean=1.0):
    A=A_of(P); B=A_of(Q)
    C=crosscorr(B,A)          # C(j) = sum_n B(n)A(n+j-(len(A)-1))
    lag=np.arange(len(C))-(len(A)-1)
    g=np.array([S(abs(h))-1.0 if h!=0 else diag_mean for h in lag])
    return float(np.dot(g,C))
print("对角项按 log N 量级估计; 先看形状")
vals={}
for k in range(1,KMAX+1):
    vals[k]=cov_pred(N,k*N)
base=np.sqrt(abs(vals[1]))
print(f"\n{'k':>3} {'Cov_pred':>14} {'c_pred':>9}  (参考: 实测 c(k))")
meas={2:-0.23,3:-0.21,4:-0.02,5:-0.20,6:+0.05,7:-0.19,8:-0.03,9:-0.07,10:+0.01}
for k in range(1,KMAX+1):
    cp=vals[k]/(np.sqrt(abs(vals[1]))*np.sqrt(abs(vals[k])))
    print(f"{k:3d} {vals[k]:14.4e} {cp:+9.4f}   {meas.get(k,'')}")
