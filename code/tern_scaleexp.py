exec(open('tern_np2.py').read().split('N0=4000')[0])
import numpy as np
print(f"{'N0':>7} {'M':>5} {'sd(e)/main':>12} {'sd(e)':>11} {'main':>11}")
rows=[]
for N0,M in [(2000,1500),(4000,1500),(8000,1500),(16000,1200),(32000,800)]:
    Ns=np.array([N0+1+2*i for i in range(M)])
    val=np.array([R3w(int(N)) for N in Ns]); main=np.array([s3(int(N))*N*N*I3 for N in Ns])
    e=main-val
    print(f"{N0:7d} {M:5d} {e.std()/main.mean():12.3e} {e.std():11.1f} {main.mean():11.1f}",flush=True)
    rows.append((N0,e.std()/main.mean()))
print("\n相对误差 vs N 的标度指数:")
for i in range(1,len(rows)):
    n1,r1=rows[i-1]; n2,r2=rows[i]
    print(f"  {n1}->{n2}: exponent = {np.log(r2/r1)/np.log(n1/n2):+.3f}   (涨落预测 -0.5, 系统偏差预测 0)")
