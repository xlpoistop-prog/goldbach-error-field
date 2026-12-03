"""How much of c(2) can a *deterministic function of N* possibly explain?

If eps(N) = f(N) + noise with the noise uncorrelated across the two intervals, then
Cov(eps(N),eps(2N)) = Cov(f(N),f(2N)) <= Var(f), so

    |c(2)| <= Var(f)/Var(eps) =: w ,

i.e. a deterministic explanation of c(2) = -0.14 needs a function that carries at least
14.8% of the variance of the field.  This script measures w for every arithmetic partition
that is resolvable in the window, and the actual change in c(2) when each is removed.

This is the direct answer to S5.1(c) ("an f(v_2, odd) interaction is not ruled out"):
the interaction class is bounded by its variance share, whatever its functional form.

Window and weight are those of hshift.py: M=4000, N0=12000, phi=16u^2(1-u)^2.
Run:  python3 budget.py
"""
import numpy as np
from math import log

NMAX = 60000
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

N0, M = 12000, 4000
Ns = np.arange(N0, N0 + 2 * M, 2)
e1 = np.array([eps(int(N)) for N in Ns])
e2 = np.array([eps(2 * int(N)) for N in Ns])
def zs(v): v = np.asarray(v); return (v - v.mean()) / v.std()
z1, z2 = zs(e1), zs(e2)
c2 = float((z1 * z2).mean())
print(f"window: M={M}, N in [{N0},{N0+2*M-2}], polynomial weight")
print(f"c(2) = {c2:+.4f}      (hshift.py gives -0.1476 on the same window)")
print(f"a deterministic f must carry w >= |c(2)| = {abs(c2)*100:.1f}% of Var(eps)\n")

def v2(n):
    k = 0
    while n % 2 == 0: n //= 2; k += 1
    return k

partitions = {}
partitions["v_2(N)"] = np.array([v2(int(n)) for n in Ns])
partitions["v_2, capped at 4"] = np.minimum(partitions["v_2(N)"], 4)
for q in (30, 210, 2310):
    partitions[f"N mod {q}"] = (Ns % q) // 2
partitions["v_2 x (N mod 210)"] = (np.minimum(partitions["v_2(N)"], 3) * 105
                                   + (Ns % 210) // 2)
partitions["v_2 x (N mod 30)"] = (np.minimum(partitions["v_2(N)"], 3) * 15
                                  + (Ns % 30) // 2)

print(f"{'partition':>22} {'cells':>6} {'w raw':>7} {'w net':>7} {'c(2) after':>11} {'dc':>8} {'dc/w':>6}")
print("-" * 74)
print(f"{'none':>22} {1:6d} {'-':>7} {'-':>7} {c2:+11.4f} {'-':>8} {'-':>6}")
for name, lab in partitions.items():
    u, inv = np.unique(lab, return_inverse=True)
    ncell = len(u)
    cnt = np.bincount(inv, minlength=ncell).astype(float)
    m1 = np.bincount(inv, weights=e1, minlength=ncell) / cnt
    m2 = np.bincount(inv, weights=e2, minlength=ncell) / cnt
    r1, r2 = e1 - m1[inv], e2 - m2[inv]
    w = 1 - r1.var() / e1.var()
    wnet = w - (ncell - 1) / (M - 1)
    after = float((zs(r1) * zs(r2)).mean())
    dc = after - c2
    print(f"{name:>22} {ncell:6d} {w:7.3f} {wnet:7.3f} {after:+11.4f} {dc:+8.4f} "
          f"{(dc / w if w > 0 else 0):6.2f}")

print("\nw is the fraction of Var(eps) in the partition means (gross), 'w net' subtracts the")
print("sampling floor (cells-1)/(M-1).  'dc' is the actual change in c(2) when the partition")
print("means are removed; it must satisfy |dc| <= w.")
