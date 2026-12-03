"""Resolve the odd part above mod 2310 and ask whether a deterministic f(v_2, odd) survives.

Three independent attacks, because the direct residue-class method dies at Q ~ 30030 (the
window holds 47000 even N, so Q = 30030 leaves 3.1 points per class and Q = 510510 leaves 0.2).

  (A) The exact ladder, pushed to its limit.  Unbiased moment estimator for the between-class
      variance, sigma_b^2 = (MSB - MSW)/nbar, which is correct even when nbar is small.  A
      14.6% between-class variance would inflate MSB by nbar*0.146 = 45% against a 1.2%
      standard error, so K = 15015 classes are still decisive.

  (B) The divisibility model, which has no Q limit.  A function of the odd part that is
      additive over prime factors is  X beta  with  X[:,p] = 1{p | N}.  X^TX is computed
      analytically, #{n <= 52999 : p_i p_j | n} - #{n < 6000 : ...}, so no 47000 x 2261 matrix
      is ever formed; the normal equations are solved directly.

  (C) The positive-semidefinite bound on the v_2 oscillation.  A deterministic f can only give
      c(2) < 0 through its v_2 dependence, and the sequence rho_m = c(2^m)/w must be the
      autocorrelation of a stationary process, i.e. the Toeplitz matrix must be PSD.  The
      smallest w for which it is gives a lower bound on how much variance such an f must carry.

Multicore: the permutation nulls (B) run 6-way with single-threaded BLAS; the ANOVA nulls (A)
are bootstrapped the same way.  Run:  python3 odd_hi.py
"""
import os
# keep BLAS single-threaded inside workers; the parallelism is ours
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from concurrent.futures import ThreadPoolExecutor
# this iOS port cannot fork: multiprocessing.Pool dies in SemLock() with
# OSError [Errno 63] File name too long, so parallelism is by threads and the GIL is
# released inside LAPACK and the big numpy reductions.
NC = 6
def pmap(f, xs, nc=NC):
    with ThreadPoolExecutor(nc) as ex:
        return list(ex.map(f, xs))

NLO, NHI = 12000, 211998

def load():
    a = np.vstack([np.load(f'cmw_12000_{k}.npy') for k in range(6)])
    a = a[np.argsort(a[:, 0])]
    return a[:, 0].astype(np.int64), a[:, 1]

Ns, eps = load()
M2 = 47000                                  # N <= 105998 so that 2N is inside the array
e1 = eps[:M2]
e2 = eps[6000 + 2 * np.arange(M2)]
n_odd = (Ns[:M2] // 2)                      # N/2 runs over consecutive integers
def zs(v): v = np.asarray(v); return (v - v.mean()) / v.std()
def corr(a, b): return float((zs(a) * zs(b)).mean())
C2 = corr(e1, e2)
print(f"field {len(Ns)} pts; window M={M2}, N in [{Ns[0]},{Ns[M2-1]}]")
print(f"c(2) = {C2:+.4f}   ->  a deterministic f must carry w >= {abs(C2)*100:.1f}% of Var(eps)\n")

# ---------------------------------------------------------------- (C) PSD bound ------
def psd_bound(lags):
    c = np.array(lags)                      # c[0] corresponds to k=2, c[1] to k=4, ...
    K = len(c) + 1
    def mineig(w):
        T = np.eye(K)
        for m in range(1, K):
            v = c[m - 1] / w
            for i in range(K - m):
                T[i, i + m] = T[i + m, i] = v
        return np.linalg.eigvalsh(T)[0]
    w = max(abs(c).max(), 1e-3)
    for _ in range(80):
        if mineig(w) >= 0: break
        w *= 1.02
    lo, hi = w / 1.02, w
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if mineig(mid) >= 0: hi = mid
        else: lo = mid
    return hi

lags, se_lag = [], []
for m, M in ((1, 47000), (2, 20500), (3, 7250)):
    i = np.arange(M); j = 6000 * (2 ** m - 1) + (2 ** m) * i
    a, b = eps[i], eps[j]
    p = zs(a) * zs(b); NB = 20; mm = (len(p)//NB)*NB
    bl = p[:mm].reshape(NB, -1).mean(axis=1)
    rng = np.random.default_rng(5)
    s = np.array([rng.choice(bl, 20).mean() for _ in range(3000)]).std()
    lags.append(float(p.mean())); se_lag.append(s)
    print(f"(C) c(2^{m}) = corr(eps(N),eps(2^{m}N)) = {lags[-1]:+.4f} +- {s:.4f}   (M={M})")
wmin = psd_bound(lags)
print(f"(C) PSD bound: any deterministic v_2 oscillation reproducing ALL of c(2) must carry")
print(f"    w >= {wmin:.3f} = {wmin*100:.0f}% of Var(eps), against the {abs(C2)*100:.0f}% that")
print(f"    would suffice if the lags were free.  {'STRONGER' if wmin>abs(C2)*1.3 else 'weak'} constraint.\n")

# --------------------------------------------------- (A) exact ladder, unbiased ------
def varcomp(lab, x, rng=None):
    K = lab.max() + 1
    cnt = np.bincount(lab, minlength=K).astype(float)
    non = cnt > 0; Kef = int(non.sum())
    s1 = np.bincount(lab, weights=x, minlength=K)
    s2 = np.bincount(lab, weights=x * x, minlength=K)
    n = cnt[non]; ss1 = s1[non]; ss2 = s2[non]
    SSt = (x * x).sum() - x.sum() ** 2 / len(x)
    SSW = (ss2 - ss1 ** 2 / n).sum()
    SSB = SSt - SSW
    dfB, dfW = Kef - 1, len(x) - Kef
    if dfW <= 0: return np.nan, np.nan, np.nan
    MSB, MSW = SSB / dfB, SSW / dfW
    nbar = (len(x) - (n * n).sum() / len(x)) / dfB
    return (MSB - MSW) / nbar / x.var(), nbar, dfW

print("(A) exact residue-class ladder, unbiased between-class variance fraction")
print(f"{'Q':>8} {'classes':>8} {'nbar':>6} {'sigma_b^2/Var':>14} {'null 95%':>9}  (M=47000)")
rng = np.random.default_rng(9)
def anova_job(Q):
    lab = (Ns[:M2] % Q) // 2
    v, nb, df = varcomp(lab, e1)
    perm = np.array([varcomp(lab, rng.permutation(e1))[0] for _ in range(200)])
    return Q, int(lab.max() + 1), nb, v, np.nanpercentile(perm, 95)
import time as _t; _t0 = _t.time()
for Q, K, nb, v, p95 in pmap(anova_job, [30, 210, 2310, 30030]):
        print(f"{Q:8d} {K:8d} {nb:6.2f} {v:+14.4f} {p95:9.4f}"
              f"  {'above null' if v > p95 else 'consistent with 0'}")
print(f"{'need':>8} {'':>8} {'':>6} {abs(C2):+14.4f}\n")

# --------------------------------------------- (B) divisibility model, no Q limit -----
LIM = 52999
def primes_upto(P):
    s = np.ones(P + 1, bool); s[:2] = False
    for i in range(2, int(P ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
def counts(a):                              # #{n in [6000,LIM] : a | n}
    return LIM // a - 5999 // a

def fit(P, y, lam=1e-8):
    ps = primes_upto(P); ps = ps[(ps % 2 == 1) & (ps >= 3)]
    V = np.outer(ps, ps).astype(np.int64)
    XtX = counts(V).astype(np.float64)
    cnt = counts(ps).astype(np.float64)
    np.fill_diagonal(XtX, cnt)
    np.fill_diagonal(XtX, cnt)              # #{p|n} for p^2 gives cnt, not cnt^2
    Xt1 = cnt
    n1 = Xt1.sum()
    Xty = np.empty(len(ps))
    for k, p in enumerate(ps):
        st = (-6000) % p
        Xty[k] = y[st::p].sum()
    # normal equations with intercept
    A = np.zeros((len(ps) + 1, len(ps) + 1))
    A[:-1, :-1] = XtX; A[-1, :-1] = Xt1; A[:-1, -1] = Xt1; A[-1, -1] = len(y)
    b = np.concatenate([Xty, [y.sum()]])
    A[np.diag_indices_from(A)] += lam * np.diag(A).max()
    beta = np.linalg.solve(A, b)
    ssr = float(beta @ b) - len(y) * (y.mean() ** 2)
    sst = float(((y - y.mean()) ** 2).sum())
    return ps, len(ps), (ssr / sst) if sst > 0 else 0.0

def perm_job(args):
    P, seed = args
    r = np.random.default_rng(seed).permutation(e1)
    return fit(P, r)[2]

print("(B) odd-part covered by the divisibility model  eps(N) = sum_p a_p 1{p | N} + c")
print(f"{'P':>7} {'cols':>5} {'R^2':>8} {'perm 95%':>9}   (additive over prime factors, no Q limit)")
for P in (200, 2000, 20000, 50000):
    ps, k, r2 = fit(P, e1)
    perms = pmap(perm_job, [(P, 1000 + s) for s in range(24)])
    print(f"{P:7d} {k:5d} {r2:8.4f} {np.percentile(perms,95):9.4f}"
          f"   {'above null' if r2 > np.percentile(perms,95) else 'at the null'}", flush=True)
print(f"\n{'need':>7} {'':>5} {abs(C2):8.4f}")
