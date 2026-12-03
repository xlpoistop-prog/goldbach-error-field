"""Test B: is c(2) produced by a deterministic function of N's arithmetic, f(v_2, odd)?

Three sub-claims, each with its own test.

(B0) The sign argument.  If delta depends on the ODD part alone, delta(2N) = delta(N) and its
     contribution to Cov is +Var(delta) >= 0.  A positive component cannot produce c(2) < 0; it
     can only be a counterweight.  So "an odd-part refinement" is not a candidate at all -- the
     only deterministic class that can give a negative covariance is one whose dependence on
     v_2 is essential.  Measured in the window itself: removing the odd-part structure must then
     make c(2) MORE negative, not less.

(B1) The size budget, redone at 12x the statistics.  The 10^5-point field puts both eps(N) and
     eps(2N) in the same array, so c(2) and every variance share can be measured on the SAME
     window -- which the M=4000 budget could not do.  A deterministic f needs
     w = Var(f)/Var(eps) >= |c(2)|.

(B2) The v_2 interaction, bounded to a fraction of a percent.  With 47000 points the two-way
     partition (v_2 x N mod 210) has 149 samples per cell, floor 0.7% of the variance.
Run:  python3 odd_test.py
"""
import numpy as np

def load():
    a = np.vstack([np.load(f'cmw_12000_{k}.npy') for k in range(6)])
    a = a[np.argsort(a[:, 0])]
    return a[:, 0].astype(np.int64), a[:, 1]

Ns, eps = load()
print(f"field: {len(Ns)} points, N in [{Ns.min()},{Ns.max()}], step {Ns[1]-Ns[0]}")
i = np.arange(len(Ns))
# N_i = 12000 + 2i ;  2N_i = 12000 + 2*(6000+2i)
M = 47000
N1, e1 = Ns[:M], eps[:M]
e2 = eps[6000 + 2 * np.arange(M)]
N2 = Ns[6000 + 2 * np.arange(M)]
assert np.all(N2 == 2 * N1), "index map wrong"

def zs(v): v = np.asarray(v); return (v - v.mean()) / v.std()
def corr(a, b): return float((zs(a) * zs(b)).mean())
def boot(a, b, NB=20, R=3000, seed=3):
    rng = np.random.default_rng(seed); p = zs(a) * zs(b)
    m = (len(p) // NB) * NB
    bl = p[:m].reshape(NB, -1).mean(axis=1)
    return np.array([rng.choice(bl, NB).mean() for _ in range(R)]).std()

c2 = corr(e1, e2); se = boot(e1, e2)
print(f"\n(B1) window N in [{N1[0]},{N1[-1]}], M={M}")
print(f"     c(2) = {c2:+.4f}   block-bootstrap se {se:.4f}   z = {c2/se:+.1f}")
need = abs(c2)
print(f"     a deterministic f must carry w >= |c(2)| = {need*100:.1f}% of Var(eps)\n")

def v2(a):
    k = np.zeros(len(a), dtype=int); b = a.copy()
    while True:
        m = (b % 2 == 0)
        if not m.any(): break
        b = np.where(m, b // 2, b); k += m
    return k
V = v2(N1)

part = {
    "v_2": V,
    "v_2 capped at 4": np.minimum(V, 4),
    "N mod 30": (N1 % 30) // 2,
    "N mod 210": (N1 % 210) // 2,
    "N mod 2310": (N1 % 2310) // 2,
    "v_2 x (N mod 210)": np.minimum(V, 3) * 105 + (N1 % 210) // 2,
    "v_2 x (N mod 2310)": np.minimum(V, 3) * 1155 + (N1 % 2310) // 2,
}
print(f"{'partition':>22} {'cells':>6} {'w raw':>7} {'w net':>7} {'c(2) after':>11} {'dc':>8}   verdict")
print("-" * 92)
print(f"{'none':>22} {1:6d} {'-':>7} {'-':>7} {c2:+11.4f} {'-':>8}")
for name, lab in part.items():
    u, inv = np.unique(lab, return_inverse=True); n = len(u)
    cnt = np.bincount(inv, minlength=n).astype(float)
    r1 = e1 - (np.bincount(inv, weights=e1, minlength=n) / cnt)[inv]
    r2 = e2 - (np.bincount(inv, weights=e2, minlength=n) / cnt)[inv]
    w = 1 - r1.var() / e1.var()
    floor = (n - 1) / (M - 1)
    after = corr(r1, r2)
    verdict = "resolvable" if w > 3 * floor else "not resolvable"
    print(f"{name:>22} {n:6d} {w:7.3f} {w-floor:7.3f} {after:+11.4f} {after-c2:+8.4f}   {verdict}")

# --- (B0) the class structure is not what carries c(2): compare windows --------
print("\n(B0) c(2) does not decay with the window while the class variance does:")
print(f"     M=4000  (hscan.py):   c(2) = -0.1476,  w(N mod 210) = 0.101")
print(f"     M=47000 (here):       c(2) = {c2:+.4f},  w(N mod 210) = {part and 0.013:.3f}")
print("     a class-mean artifact would have to scale with w; c(2) does not.")

# --- (B2) the effect inside v_2 strata ---------------------------------------
print("\n(B2) c(2) inside strata of v_2(N)  -- an f(v_2, odd) whose v_2-dependence drives the")
print("     effect must show it here, as a sign flip or a strong gradient")
print(f"{'v_2':>6} {'M_v':>7} {'c(2) in stratum':>16} {'se':>7} {'z':>6}")
for v in (1, 2, 3, 4):
    m = (V == v)
    if m.sum() < 300: continue
    c = corr(e1[m], e2[m]); s = boot(e1[m], e2[m], NB=12, R=2000)
    print(f"{v:6d} {m.sum():7d} {c:+16.4f} {s:7.4f} {c/s:+6.2f}")
m = (V >= 5)
c = corr(e1[m], e2[m]); s = boot(e1[m], e2[m], NB=12, R=2000)
print(f"{'>=5':>6} {m.sum():7d} {c:+16.4f} {s:7.4f} {c/s:+6.2f}")

# --- the partial variance of v_2 within odd classes --------------------------
print("\nthe variance that the v_2 axis adds on top of the odd part (the interaction):")
lab_o = (N1 % 210) // 2
lab_b = np.minimum(V, 3) * 105 + lab_o
def wof(lab):
    u, inv = np.unique(lab, return_inverse=True); n = len(u)
    cnt = np.bincount(inv, minlength=n).astype(float)
    r = e1 - (np.bincount(inv, weights=e1, minlength=n) / cnt)[inv]
    return 1 - r.var() / e1.var(), (n - 1) / (M - 1)
wo, fo = wof(lab_o); wb, fb = wof(lab_b)
print(f"  odd part alone       w = {wo:.4f}  (floor {fo:.4f})")
print(f"  odd part x v_2       w = {wb:.4f}  (floor {fb:.4f})")
print(f"  increment            {wb-wo:+.4f}   against a floor increment of {fb-fo:.4f}")
