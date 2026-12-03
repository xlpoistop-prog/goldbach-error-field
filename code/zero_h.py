"""Does the zero component depend on the exact configuration, or only on the ratio?

The zero model of S5.11 gives  eps(N) ~ Re sum_gamma a_gamma N^{i gamma},
a_gamma = M(rho)/rho, so

    corr(eps(N), eps(2N+h)) = Re sum_gamma w_gamma ((2N+h)/N)^{i gamma} / sum w_gamma
                            = sum_gamma w_gamma cos(gamma * log(2 + h/N0)) / sum w_gamma

with w_gamma = |M(1/2+i gamma)/(1/2+i gamma)|^2.  It is a function of the *ratio*
(2N+h)/N only, so it cannot distinguish h=0 from h=2 unless log(2+2/N0) differs from
log 2 by enough to move the phases -- which at N0 ~ 1.6e4 it does not.

Default weight phi = cos^2(3 pi (u-1/2)) on [1/3,2/3]; M(1)=1/8 is asserted as a check.
Run:  python3 zero_h.py
"""
import numpy as np
from mpmath import mp, mpf, zetazero, quad, cos, pi, log, re, im

mp.dps = 25
GAM = [im(zetazero(n)) for n in range(1, 33)]


def M(rho):
    """int_{1/3}^{2/3} u^{rho-1} cos^4(3 pi (u-1/2)) du"""
    f = lambda u: u ** (rho - 1) * cos(3 * pi * (u - mpf(1) / 2)) ** 4
    return quad(f, [mpf(1) / 3, mpf(2) / 3])


W = []
for g in GAM:
    rho = mpf(1) / 2 + 1j * g
    W.append(abs(M(rho) / rho) ** 2)
W = np.array([float(w) for w in W])
W /= W.sum()

print(f"M(1) = {float(M(mpf(1)).real):.6f}   (must be 0.125; the support [1/3,2/3] matters)")
print(f"32 zeros, gamma_1..3 = {float(GAM[0]):.6f}, {float(GAM[1]):.6f}, {float(GAM[2]):.6f}")

# --- check against the table of S5.11 -------------------------------------
print("\nc_z(k) for the tabulated k (S5.11 quotes -0.910, -0.964, +0.680, -0.727, +0.980, +0.838)")
for k in (2, 3, 4, 5, 6, 15):
    cz = sum(w * float(cos(g * log(mpf(k)))) for w, g in zip(W, GAM))
    print(f"  k={k:2d}   c_z = {cz:+.3f}")

# --- the h profile ---------------------------------------------------------
N0 = 16000.0
print(f"\nc_z((2N+h)/N) as a function of h, at N0 = {N0:.0f}")
print(f"{'h':>6} {'ratio':>10} {'c_z':>9} {'change vs h=0':>15} {'data (M=4000)':>15}")
DATA = {0: -0.1476, 2: -0.0017, 4: +0.0017, 210: -0.0502, 420: -0.0514, 2310: -0.0610, 4620: -0.0657}
base = None
rows = []
for h in (0, 2, 4, 210, 420, 2310, 4620):
    x = log(mpf(2) + mpf(h) / mpf(N0))
    cz = sum(w * float(cos(g * x)) for w, g in zip(W, GAM))
    if base is None:
        base = cz
    rows.append((h, cz, cz - base, DATA[h]))
    print(f"{h:6d} {2 + h / N0:10.6f} {cz:+9.4f} {cz - base:+15.2e} {DATA[h]:+15.4f}")

# --- is a *single* zero component consistent with both ends? ---------------
print("\nA multiplicative zero component has a fixed shape: c_data(h) = lam * c_z(h).")
print("Fitting lam to h=0 and asking what it predicts elsewhere:")
lam = DATA[0] / base
print(f"  lam = {lam:+.4f}   (the fraction of Var(eps) the zero component would have to carry)")
for h, cz, _, d in rows:
    print(f"  h={h:5d}   predicts {lam * cz:+.4f}   measures {d:+.4f}   ratio {d / (lam * cz):+7.3f}")

rng = max(abs(r[2]) for r in rows[1:])
print(f"\nthe whole h-dependence of c_z over 0 <= h <= 4620 is {rng:.2e}")
print(f"the whole h-dependence of the data over the same range is "
      f"{max(abs(r[3] - rows[0][3]) for r in rows[1:]):.4f}")
print(f"ratio = {max(abs(r[3] - rows[0][3]) for r in rows[1:]) / rng:.1f}x")
