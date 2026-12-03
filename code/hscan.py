"""The cross-interval correlation as a function of the shift h, with block bootstrap errors.

hshift.py measured seven points with the white-noise error bar, which S5.9 shows is 3-4x too
small for this field.  This scans a finer grid and attaches a block-bootstrap error to each
point, so that the two regimes

    h = 0                     the exact configuration 2N
    h in 210 Z, h != 0        same residue classes, different ratio
    h not in 210 Z            different residue classes

can be compared with an error bar that respects the field's memory.

Same weight (polynomial phi = 16u^2(1-u)^2) and estimator as hshift.py.
Run:  python3 hscan.py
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

H = (0, 2, 4, 6, 10, 12, 30, 42, 60, 210, 420, 630, 1050, 2100, 2310)
rng = np.random.default_rng(7)

for (N0, M, NB) in ((12000, 4000, 20), (30000, 1500, 15)):
    Ns = np.arange(N0, N0 + 2 * M, 2)
    z1 = zs(np.array([eps(int(N)) for N in Ns]))
    print(f"\nwindow N in [{N0},{N0+2*M-2}], M={M}; block bootstrap with {NB} blocks of {M//NB}")
    print(f"{'h':>6} {'h mod 210':>10} {'corr':>8} {'boot se':>8} {'z':>6}  regime")
    for h in H:
        if 2 * Ns.max() + h > NMAX: break
        z2 = zs(np.array([eps(2 * int(N) + h) for N in Ns]))
        p = z1 * z2
        c = float(p.mean())
        bl = p.reshape(NB, -1).mean(axis=1)
        bs = np.array([rng.choice(bl, NB, replace=True).mean() for _ in range(4000)])
        se = bs.std()
        reg = "exact 2N" if h == 0 else ("210-multiple" if h % 210 == 0 else "class-breaking")
        print(f"{h:6d} {h%210:10d} {c:+8.4f} {se:8.4f} {c/se:+6.2f}  {reg}", flush=True)
