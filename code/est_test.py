"""Test T1 of S5.6: is c(2) = -0.148 an estimator effect?

S5.4(A) names the most likely residual artifact: the field is heteroskedastic inside the
window (sd(eps) ∝ log N / sqrt N, a factor 1.7 across [12000,42000]), so "a Pearson
correlation of two such vectors is a weighted average of the local correlations, with the
low-N end dominating."

That argument does not by itself produce a bias: for each N the pair (eps(N), eps(2N)) has
covariance zero under independence, so the mixture has covariance zero too, whatever the
per-N variances are.  A bias needs something else -- a shared scale modulation, a shared
normalisation, a window/trimming asymmetry.  Each of those is testable, and each is tested
below; the raw-count variant needs no normalisation at all.

Window and weight: M=4000, N0=12000, phi=16u^2(1-u)^2 (the same as hshift.py / hscan.py).
Run:  python3 est_test.py
"""
import numpy as np
from math import log

NMAX = 70000
sv = np.ones(NMAX + 1, dtype=bool); sv[:2] = False
for i in range(2, int(NMAX ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = False
lam = np.zeros(NMAX + 1)
for p in np.nonzero(sv)[0]:
    pk = int(p); lp = log(int(p))
    while pk <= NMAX: lam[pk] = lp; pk *= int(p)
phi = lambda u: np.where((u > 0) & (u < 1), 16 * u * u * (1 - u) * (1 - u), 0.0)
CP = 256.0 / 630.0
C2 = 1.0
for p in [i for i in range(3, 200000) if all(i % q for q in range(2, int(i ** 0.5) + 1))]:
    C2 *= (1 - 1 / (p - 1) ** 2)
def s2(N):
    s = 2 * C2; n = N; d = 2
    while d * d <= n:
        if n % d == 0:
            if d > 2: s *= (d - 1) / (d - 2)
            while n % d == 0: n //= d
        d += 1
    if n > 2: s *= (n - 1) / (n - 2)
    return s
def G(N):
    k = np.arange(0, N // 2 + 1)
    a = lam[0:N // 2 + 1] * phi(k / N); b = lam[N - k] * phi((N - k) / N)
    return 2 * float(np.dot(a[:-1], b[:-1])) + float(a[-1] * b[-1])
def eps(N):
    m = s2(N) * N * CP; return (m - G(N)) / m
def zs(v): v = np.asarray(v); return (v - v.mean()) / v.std()
def corr(a, b): return float((zs(a) * zs(b)).mean())
def boot(a, b, NB=20, R=3000, seed=1):
    rng = np.random.default_rng(seed); p = zs(a) * zs(b)
    bl = p.reshape(NB, -1).mean(axis=1)
    return np.array([rng.choice(bl, NB).mean() for _ in range(R)]).std()

def run(N0, M, tag):
    Ns = np.arange(N0, N0 + 2 * M, 2)
    g1 = np.array([G(int(N)) for N in Ns])
    g2 = np.array([G(2 * int(N)) for N in Ns])
    e1 = np.array([eps(int(N)) for N in Ns])
    e2 = np.array([eps(2 * int(N)) for N in Ns])
    base = corr(e1, e2)
    se = boot(e1, e2)
    print(f"\n=== {tag}:  N in [{N0},{N0+2*M-2}], M={M} ===")
    print(f"{'variant':>46} {'c(2)':>9} {'se':>7} {'z vs 0':>7}")
    print(f"{'baseline, corr(eps(N),eps(2N))':>46} {base:+9.4f} {se:7.4f} {base/se:+7.1f}")
    def row(name, v):
        print(f"{name:>46} {v:+9.4f} {'':>7} {v/se:+7.1f}")

    # --- 1. variance-stabilised: divide each field by its own local sd -------------
    def local_sd(x, blk=500):
        s = np.empty_like(x)
        for i in range(0, len(x), blk):
            seg = x[i:i + blk]; s[i:i + blk] = seg.std()
        return s
    row("(ii) variance-stabilised by local sd (blk 500)", corr(e1 / local_sd(e1), e2 / local_sd(e2)))

    # --- 2. rank correlation: invariant to any monotone rescaling -----------------
    rk = lambda v: np.argsort(np.argsort(v)).astype(float)
    row("Spearman (rank) correlation", corr(rk(e1), rk(e2)))

    # --- 3. shared scale modulation? then |eps| would correlate -------------------
    row("corr(|eps(N)|, |eps(2N)|)  [scale check]", corr(np.abs(e1), np.abs(e2)))

    # --- 4. split half in N ------------------------------------------------------
    h = M // 2
    row("first half of the window only", corr(e1[:h], e2[:h]))
    row("second half of the window only", corr(e1[h:], e2[h:]))

    # --- 5. trim the 5% of points with the largest |z| ---------------------------
    z = np.maximum(np.abs(zs(e1)), np.abs(zs(e2)))
    keep = z < np.quantile(z, 0.95)
    row("5% largest |z| trimmed", corr(e1[keep], e2[keep]))

    # --- 6. unnormalised absolute errors: no division by c_phi*S(N)*N -----------
    mn1 = np.array([s2(int(N)) * int(N) * CP for N in Ns])
    mn2 = np.array([s2(2 * int(N)) * 2 * int(N) * CP for N in Ns])
    row("absolute errors, corr(e(N), e(2N))", corr(-e1 * mn1, -e2 * mn2))

    # --- 7. the sd profile itself ------------------------------------------------
    s1 = np.array([np.std(e1[i:i + 200]) for i in range(0, M - 200, 200)])
    print(f"{'window-to-window sd of eps(N): min .. max':>46} {s1.min():9.4f} .. {s1.max():.4f}"
          f"  ratio {s1.max()/s1.min():.2f}")

    # --- 8. Monte Carlo: independent pairs with the *measured* marginals ---------
    rng = np.random.default_rng(11)
    sd1, sd2 = local_sd(e1, 200), local_sd(e2, 200)
    sims = [corr(sd1 * rng.standard_normal(M), sd2 * rng.standard_normal(M)) for _ in range(400)]
    print(f"{'null: independent pairs, measured sd profile':>46} {np.mean(sims):+9.4f}"
          f" {np.std(sims):7.4f} {np.mean(sims)/np.std(sims):+7.2f}")
    return base

run(12000, 4000, "main window")
Ns_rel = np.arange(12000, 18000, 2)
print("\n(relative-width window: [12000,18000] is [12000, 1.5*12000], so sd(eps) varies by 1.7x)")
run(12000, 3000, "constant relative width, N in [12000,18000]")
