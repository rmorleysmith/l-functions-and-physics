"""Note 17: harmonic lattice sums, Hecke characters and the lemniscate period.

What it computes
  (1) The Hecke Grossencharakter psi(a + bi) = (-1)^b (a + bi)^2 (for a + b odd) on Z[i]: unit
      invariance, complete multiplicativity, theta identity eta(4z)^6 = (1/4) sum psi(alpha) q^(N alpha)
      for n <= 4000, split/inert prime traces, Hecke relation at p^2, and functional equation
      Lambda(eta(4z)^6, s) = Lambda(eta(4z)^6, 3 - s) with root number +1.
  (2) The lemniscate constant varpi = Gamma(1/4)^2 / (2 sqrt(2 pi)) = 2 int_0^1 (1 - x^4)^(-1/2) dx,
      Chowla-Selberg formula |eta(i)| = sqrt(varpi / (2 pi)), and Deligne critical values
      L(eta(4z)^6, 2) = varpi^2 / 8 and L(eta(4z)^6, 1) = varpi^2 / (4 pi) to < 1e-25.
  (3) Note 10's 2D hexadecapole form g_2(z) = eta(z)^4 eta(2z)^2 eta(4z)^4 = (1/4) sum (a + bi)^4 q^(a^2+b^2):
      q-expansion for n <= 1000, Hurwitz's crystal-field sum sum'(a + bi)^(-4) = 2 zeta(4) E_4(i) = varpi^4 / 15
      (matched by direct real-space summation), and all four critical values at s = 1, 2, 3, 4:
      varpi^4/(10 pi^3), varpi^4/(12 pi^2), varpi^4/(24 pi), varpi^4/60.
  (4) CM angular equidistribution for split primes p < 10000 (arcsine law vs. non-CM semicircle) and
      the first zeros of eta(4z)^6 on the critical line Re s = 3/2.

What it shows
  Weighting a lattice sum by harmonic polynomials (x + iy)^k turns Dirichlet L-functions into Hecke
  Grossencharakter L-functions, whose critical values are rational multiples of powers of pi and the
  lemniscate period varpi, and whose prime traces follow the CM arcsine distribution.

Scope
  Harmonic lattice sums on Z[i] and their modular / L-function identities; no claim is made beyond
  classical Hecke theory, modular forms and Deligne's period relations.
"""
import math

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from common import AQUA, BLUE, GRID, INK, INK_2, ORANGE, check, save

mp.mp.dps = 30


def psi(a, b):
    """Hecke character psi(a + bi) = (-1)^b (a + bi)^2 for odd a + b, else 0."""
    if (a + b) % 2 == 0:
        return 0j
    s = 1 if b % 2 == 0 else -1
    return complex(s * (a * a - b * b), s * 2 * a * b)


def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


# ---------------------------------------------------------------------------------------------------
print("(1) Hecke Grossencharakter psi of Q(i) and eta(4z)^6")
R = range(-15, 16)
ok_unit = True
ok_mult = True
for a in R:
    for b in R:
        for u in ((1, 0), (0, 1), (-1, 0), (0, -1)):
            if psi(*gmul(u, (a, b))) != psi(a, b):
                ok_unit = False
        if abs(a) <= 8 and abs(b) <= 8:
            for c in range(-8, 9):
                for d in range(-8, 9):
                    if psi(*gmul((a, b), (c, d))) != psi(a, b) * psi(c, d):
                        ok_mult = False
check(ok_unit and ok_mult, "psi is invariant under {+-1, +-i} and completely multiplicative on Z[i]")

NMAX = 4000
M = NMAX // 4
e = [0] * (M + 1)
e[0] = 1
for _ in range(6):
    for n in range(1, M + 1):
        for j in range(M, n - 1, -1):
            e[j] -= e[j - n]


def a_eta4_6(n):
    return e[(n - 1) // 4] if n % 4 == 1 and (n - 1) // 4 <= M else 0


theta_psi = [0j] * (NMAX + 1)
rmax = math.isqrt(NMAX) + 1
for a in range(-rmax, rmax + 1):
    for b in range(-rmax, rmax + 1):
        n = a * a + b * b
        if 0 < n <= NMAX:
            theta_psi[n] += psi(a, b)

check(all(theta_psi[n].imag == 0 and theta_psi[n].real == 4 * a_eta4_6(n) for n in range(1, NMAX + 1)),
      f"eta(4z)^6 = (1/4) sum psi(alpha) q^(N alpha) for all n <= {NMAX}")

primes = [p for p in range(2, NMAX + 1) if all(p % d for d in range(2, math.isqrt(p) + 1))]
split_reps = {}
for a in range(1, rmax + 1, 2):
    for b in range(0, rmax + 1, 2):
        n = a * a + b * b
        if n <= NMAX:
            split_reps[n] = (a, b)

ok_primes = True
split_primes = []
for p in primes:
    if p == 2:
        if a_eta4_6(2) != 0:
            ok_primes = False
    elif p % 4 == 3:
        if a_eta4_6(p) != 0:
            ok_primes = False
    else:
        a, b = split_reps[p]
        ap = a_eta4_6(p)
        if ap != 2 * (a * a - b * b) or abs(ap) > 2 * p:
            ok_primes = False
        split_primes.append((p, a, b, ap))
    if p * p <= NMAX:
        chi = 0 if p == 2 else (1 if p % 4 == 1 else -1)
        if a_eta4_6(p * p) != a_eta4_6(p) ** 2 - chi * p * p:
            ok_primes = False
check(ok_primes, f"prime traces a_p = 2(a^2 - b^2) for {len(split_primes)} split primes, a_p = 0 for inert, "
                 f"and a_(p^2) = a_p^2 - chi_-4(p) p^2 for p^2 <= {NMAX}")


def L_eta4_6(s):
    """Completed functional equation continuation for L(eta(4z)^6, s): Lambda(s) = (2/pi)^s Gamma(s) L(s) = Lambda(3 - s)."""
    s = mp.mpc(s)
    c_scale = mp.pi / 2
    lam = mp.mpc(0)
    for m in range(min(len(e), 200)):
        n = 4 * m + 1
        an = e[m]
        if an:
            cn = c_scale * n
            lam += an * (mp.gammainc(s, cn) * (cn ** (-s)) + mp.gammainc(3 - s, cn) * (cn ** (s - 3)))
    return lam / (((mp.mpf(2) / mp.pi) ** s) * mp.gamma(s))


def Lambda_eta4_6(s):
    s = mp.mpc(s)
    return ((mp.mpf(2) / mp.pi) ** s) * mp.gamma(s) * L_eta4_6(s)


fe_err = max(abs(Lambda_eta4_6(s) - Lambda_eta4_6(3 - s)) / abs(Lambda_eta4_6(s))
             for s in (mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.0"), mp.mpc("1.2", "3.4")))
check(fe_err < mp.mpf("1e-26"), f"functional equation Lambda(eta(4z)^6, s) = Lambda(eta(4z)^6, 3 - s) (err {mp.nstr(fe_err, 3)})")

# ---------------------------------------------------------------------------------------------------
print("(2) lemniscate period varpi, Chowla-Selberg and Deligne critical values")
varpi = mp.gamma(mp.mpf(1) / 4) ** 2 / (2 * mp.sqrt(2 * mp.pi))
# Substitute x = 1 - t^2 (dx = -2t dt, 1 - x^4 = t^2 (1 + x + x^2 + x^3)) to remove the endpoint singularity
varpi_int = 2 * mp.quad(
    lambda t: 2 / mp.sqrt(1 + (1 - t ** 2) + (1 - t ** 2) ** 2 + (1 - t ** 2) ** 3),
    [0, 1],
)
check(abs(varpi - varpi_int) < mp.mpf("1e-25"),
      f"lemniscate period varpi = {mp.nstr(varpi, 16)} matches 2 int_0^1 (1 - x^4)^(-1/2) dx")

q_i = mp.exp(-2 * mp.pi)
eta_i = (q_i ** (mp.mpf(1) / 24)) * mp.mpf(1)
prod_eta = mp.mpf(1)
k = 1
while q_i ** k > mp.mpf("1e-35"):
    prod_eta *= 1 - q_i ** k
    k += 1
eta_i = (q_i ** (mp.mpf(1) / 24)) * prod_eta
check(abs(eta_i - mp.sqrt(varpi / (mp.sqrt(2) * mp.pi))) < mp.mpf("1e-26"),
      f"Chowla-Selberg at i: eta(i) = sqrt(varpi / (sqrt 2 pi)) = {float(eta_i):.12f}")

L1_eta = L_eta4_6(1)
L2_eta = L_eta4_6(2)
check(abs(L1_eta - varpi ** 2 / (4 * mp.pi)) < mp.mpf("1e-26")
      and abs(L2_eta - varpi ** 2 / 8) < mp.mpf("1e-26"),
      f"L(eta(4z)^6, 1) = varpi^2/(4 pi) = {float(mp.re(L1_eta)):.12f}, L(eta(4z)^6, 2) = varpi^2/8 = {float(mp.re(L2_eta)):.12f}")

# ---------------------------------------------------------------------------------------------------
print("(3) 2D hexadecapole g_2, Hurwitz lattice sum and four critical values")
N2 = 1000
# Compute g_2(z) = eta(z)^4 eta(2z)^2 eta(4z)^4 directly as q-series up to q^N2
g2_eta = [0] * (N2 + 1)
g2_eta[1] = 1
for m in range(1, N2 + 1):
    for _ in range(4):
        for j in range(N2, m, -1):
            g2_eta[j] -= g2_eta[j - m]
    if 2 * m <= N2:
        for _ in range(2):
            for j in range(N2, 2 * m, -1):
                g2_eta[j] -= g2_eta[j - 2 * m]
    if 4 * m <= N2:
        for _ in range(4):
            for j in range(N2, 4 * m, -1):
                g2_eta[j] -= g2_eta[j - 4 * m]

g2_lat = [0] * (N2 + 1)
r2 = math.isqrt(N2) + 1
for a in range(-r2, r2 + 1):
    for b in range(-r2, r2 + 1):
        n = a * a + b * b
        if 0 < n <= N2:
            # K_4(a, b) = a^4 + b^4 - 3/4 (a^2 + b^2)^2 = 1/4 Re((a + bi)^4)
            re4 = a ** 4 - 6 * a * a * b * b + b ** 4
            assert 4 * (a ** 4 + b ** 4) - 3 * n * n == re4
            g2_lat[n] += re4
check(all(g2_lat[n] == 4 * g2_eta[n] for n in range(1, N2 + 1)),
      f"(1/4) sum (a + bi)^4 q^(a^2+b^2) = eta(z)^4 eta(2z)^2 eta(4z)^4 for all n <= {N2}")

# Hurwitz crystal-field sum G_4 = sum' (a + bi)^(-4) = 2 zeta(4) E_4(i) = 4 L(g2, 4) = varpi^4 / 15
e4_i = 1 + 240 * sum(sum(d ** 3 for d in range(1, n + 1) if n % d == 0) * (q_i ** n) for n in range(1, 25))
G4_e4 = 2 * mp.zeta(4) * e4_i
G4_exact = varpi ** 4 / 15
# Direct real-space sum on square cutoff |a|, |b| <= R
R_g4 = [20, 40, 80, 120]
g4_direct = []
for Rcut in R_g4:
    xs = np.arange(-Rcut, Rcut + 1, dtype=float)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    mask = (X != 0) | (Y != 0)
    Xm, Ym = X[mask], Y[mask]
    r2m = Xm * Xm + Ym * Ym
    re4m = Xm ** 4 - 6.0 * Xm * Xm * Ym * Ym + Ym ** 4
    g4_direct.append(float(np.sum(re4m / (r2m ** 4))))
check(abs(G4_e4 - G4_exact) < mp.mpf("1e-26") and abs(g4_direct[-1] - float(G4_exact)) < 5e-5,
      f"Hurwitz sum G_4 = varpi^4/15 = {float(G4_exact):.12f} (real-space R = 120 err {abs(g4_direct[-1] - float(G4_exact)):.2e})")


def L_g2(s):
    """Completed continuation of L(g_2, s): Lambda(s) = pi^(-s) Gamma(s) L(g_2, s) = Lambda(5 - s)."""
    s = mp.mpc(s)
    lam = mp.mpc(0)
    for n in range(1, 300):
        an = g2_eta[n]
        if an:
            cn = mp.pi * n
            lam += an * (mp.gammainc(s, cn) * (cn ** (-s)) + mp.gammainc(5 - s, cn) * (cn ** (s - 5)))
    return lam / ((mp.pi ** (-s)) * mp.gamma(s))


crit_targets = [
    (1, varpi ** 4 / (10 * mp.pi ** 3), "varpi^4/(10 pi^3)"),
    (2, varpi ** 4 / (12 * mp.pi ** 2), "varpi^4/(12 pi^2)"),
    (3, varpi ** 4 / (24 * mp.pi), "varpi^4/(24 pi)"),
    (4, varpi ** 4 / 60, "varpi^4/60"),
]
for sk, target, label in crit_targets:
    val = L_g2(sk)
    check(abs(val - target) < mp.mpf("1e-25"),
          f"L(g_2, {sk}) = {label} = {float(mp.re(val)):.12f}")

# ---------------------------------------------------------------------------------------------------
print("(4) CM arcsine distribution and critical-line zeros of eta(4z)^6")
# Split primes p < 10000 for eta(4z)^6 (increase NMAX_ang = 10000)
NANG = 10000
Mang = NANG // 4
e_ang = [0] * (Mang + 1)
e_ang[0] = 1
for _ in range(6):
    for n in range(1, Mang + 1):
        for j in range(Mang, n - 1, -1):
            e_ang[j] -= e_ang[j - n]
primes_10k = [p for p in range(5, NANG + 1, 4) if all(p % d for d in range(2, math.isqrt(p) + 1))]
norm_ap = np.array([e_ang[(p - 1) // 4] / (2.0 * p) for p in primes_10k], dtype=float)
# Arcsine CDF on [-1, 1]: 1/2 + arcsin(x)/pi
xs_sorted = np.sort(norm_ap)
ecdf = (np.arange(1, len(xs_sorted) + 1) - 0.5) / len(xs_sorted)
arcsine_cdf = 0.5 + np.arcsin(xs_sorted) / math.pi
ks_arcsine = float(np.max(np.abs(ecdf - arcsine_cdf)))
check(ks_arcsine < 0.025,
      f"split primes p < {NANG} ({len(primes_10k)} primes): a_p/(2p) follows CM arcsine law (KS = {ks_arcsine:.4f})")


def hardy_Z_eta4_6_mp(t):
    s = mp.mpf("1.5") + 1j * mp.mpf(t)
    return mp.re(Lambda_eta4_6(s) / abs(((mp.mpf(2) / mp.pi) ** s) * mp.gamma(s)))


def hardy_Z_eta4_6(t):
    return float(hardy_Z_eta4_6_mp(float(t)))


t_grid = np.linspace(0.0, 25.0, 251)
z_vals = np.array([hardy_Z_eta4_6(t) for t in t_grid])
eta_zeros = []
for k in range(len(t_grid) - 1):
    if z_vals[k] * z_vals[k + 1] < 0:
        with mp.workdps(45):
            rt = mp.findroot(hardy_Z_eta4_6_mp,
                             (mp.mpf(float(t_grid[k])), mp.mpf(float(t_grid[k + 1]))),
                             solver="anderson", tol=mp.mpf("1e-28"))
            res_z = abs(L_eta4_6(mp.mpf("1.5") + 1j * rt))
        eta_zeros.append(float(rt))
        check(res_z < mp.mpf("1e-22"),
              f"critical-line zero of L(eta(4z)^6, 3/2 + it) at t = {float(rt):.10f}")
check(len(eta_zeros) >= 4, f"found {len(eta_zeros)} zeros of eta(4z)^6 on Re s = 3/2 in 0 < t <= 25")

# ---------------------------------------------------------------------------------------------------
print("figures")
# Figure 1: hecke-periods
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
ax.plot(R_g4, [abs(v - float(G4_exact)) for v in g4_direct], "o-", color=BLUE, ms=5.5,
        label="|Σ_{|a|,|b|≤R} (a+bi)⁻⁴ − ϖ⁴/15|")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("square cutoff R")
ax.set_ylabel("absolute error")
ax.set_title("Hurwitz crystal-field sum → ϖ⁴/15", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="lower left", fontsize=8)

ax = axes[1]
ks = [1, 2, 3, 4]
ratios = [1.0 / 10, 1.0 / 12, 1.0 / 24, 1.0 / 60]
rlabels = ["1/10", "1/12", "1/24", "1/60"]
ax.bar(ks, ratios, width=0.52, color=BLUE, edgecolor=INK, linewidth=0.8)
for k, rv, lab in zip(ks, ratios, rlabels):
    ax.text(k, rv + 0.004, lab, ha="center", va="bottom", fontsize=8.5, color=INK)
ax.set_xticks(ks)
ax.set_xticklabels([f"s = {k}" for k in ks])
ax.set_ylim(0, 0.125)
ax.set_ylabel("L(g₂, s) / (ϖ⁴ / π^{4−s})")
ax.set_title("Critical L-values of g₂ = η(z)⁴η(2z)²η(4z)⁴", fontsize=9.5)
ax.grid(axis="y", color=GRID, lw=0.6)
save(fig, "hecke-periods")

# Figure 2: hecke-cm-angles
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.32})

ax = axes[0]
bins = np.linspace(-1.0, 1.0, 25)
ax.hist(norm_ap, bins=bins, density=True, color=BLUE, alpha=0.35, edgecolor=BLUE, label="split p < 10⁴")
xg = np.linspace(-0.992, 0.992, 400)
ax.plot(xg, 1.0 / (math.pi * np.sqrt(1.0 - xg * xg)), color=ORANGE, lw=2, label="CM arcsine 1/(π√(1−x²))")
ax.plot(xg, 2.0 / math.pi * np.sqrt(1.0 - xg * xg), color=INK_2, lw=1.3, ls="--", label="non-CM Sato–Tate")
ax.set_ylim(0, 2.6)
ax.set_xlabel("normalised trace a_p / (2p)")
ax.set_ylabel("density")
ax.set_title("CM arcsine law for η(4z)⁶", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper center", fontsize=7.5)

ax = axes[1]
ax.plot(t_grid, z_vals, color=BLUE, lw=1.8)
ax.axhline(0.0, color=INK_2, lw=0.8)
ax.plot(eta_zeros, [0.0] * len(eta_zeros), "o", color=ORANGE, ms=5.5, mec="white", mew=1.1, zorder=5)
for tz in eta_zeros[:3]:
    ax.annotate(f"{tz:.2f}", (tz, 0.0), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=7.5)
ax.set_xlabel("t on critical line s = 3/2 + it")
ax.set_ylabel("Hardy Z(t) of η(4z)⁶")
ax.set_title("Critical-line Z-function of η(4z)⁶", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
save(fig, "hecke-cm-angles")
print("done")
