import numpy as np
from math import log
GAM=[14.134725,21.022040,25.010858,30.424876,32.935062,37.586178,
     40.918719,43.327073,48.005151,49.773832,52.970321,56.446248,
     59.347044,60.831779,65.112544,67.079811,69.546402,72.067158,
     75.704691,77.144840]
kmass=np.array([2,3,4,5,6,7,8,9,10,11,12,13,14,15])
cmass=np.array([-.7192,-.4015,+.3237,-.4461,+.5403,-.3690,-.0632,+.0210,
                +.3701,-.4160,-.2674,-.2067,+.4384,+.2715])
kerr=np.array([2,3,4,5,6,7,8,9,10,11,12,13,15,16,17,19,21,23,25,27])
cerr=np.array([-.1375,-.1296,-.0536,-.1523,+.0251,-.1568,-.0278,-.0725,
               +.0259,-.1424,+.0144,-.1483,+.0149,-.0255,-.1397,-.0935,
               +.0248,-.1042,-.0282,-.0545])
def design(k,nz):
    return np.array([[np.cos(GAM[j]*log(float(x))) for j in range(nz)] for x in k])
def fit(k,c,nz,label):
    X=design(k,nz); w,res,rank,sv=np.linalg.lstsq(X,c,rcond=None)
    pred=X@w
    ss=1-np.sum((c-pred)**2)/np.sum((c-c.mean())**2)
    print(f"{label} nz={nz}: R2={ss:+.3f}  sum w={w.sum():+.3f}  neg_w={np.sum(w<0)}")
    return ss
print("=== 素数质量 (14 点) ===")
for nz in [1,2,3,4,5,8,12,20]: fit(kmass,cmass,nz,"mass")
print("\n=== 二元误差 (20 点) ===")
for nz in [1,2,3,4,5,8,12,20]: fit(kerr,cerr,nz,"err")
print("\n=== 纯指数模型 (对照: c(k)=a*rho^Omega(k)) ===")
