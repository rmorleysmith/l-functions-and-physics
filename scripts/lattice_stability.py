"""Note 14: lattice energy, Epstein zeta functions and equilibrium shapes.

What it computes
  (1) The Epstein zeta function Z(z, s) of the unit-area lattice Z + Z z via Ewald / incomplete-gamma
      splitting: functional equation xi(z, s) = xi(z, 1 - s) for xi(z, s) = pi^(-s) Gamma(s) Z(z, s),
      SL(2, Z) invariance Z(gamma z, s) = Z(z, s), reflection invariance Z(-conj(z), s) = Z(z, s),
      Kronecker's first limit formula at s = 1 with c(z) = 2 pi (gamma_E - log 2 - log(sqrt(y) |eta(z)|^2)),
      and the hyperbolic Laplacian identity y^2 (Z_xx + Z_yy) = s(s - 1) Z.
  (2) All nine imaginary quadratic fields of class number one (D = -3, -4, -7, -8, -11, -19, -43, -67, -163)
      at unit covolume: Z(z_D, s) = w_D (sqrt(|D|)/2)^s zeta(s) L(s, chi_D) at s = 1/2, 2, 3, the Kronecker
      constant c(z_D), and the Abrikosov heat-trace value beta_A(z_D) = Theta_{z_D}(1). The hexagonal lattice
      z = rho (D = -3) gives the strict minimum among all nine for every metric.
  (3) Stationarity and second-order stability at the elliptic points i and rho: vanishing gradient at both
      points, isotropic positive-definite Hessian Z_xx = Z_yy = (2/3) s(s - 1) Z(rho, s) > 0 and Z_xy = 0 at
      rho, and saddle point Z_xx < 0 < Z_yy at i; plus global minimality over the fundamental domain and
      monotonicity along the unit arc from i to rho.
  (4) Higher-dimensional optimal lattices at unit covolume: D_4 vs Z^4 (d = 4), E_8 vs Z^8 (d = 8),
      E_8 + E_8 / D_16^+ vs Z^16 (d = 16), and the Leech lattice Lambda_24 vs Z^24 (d = 24), verifying
      Z_{Lambda_24}(s) = (65520/691) 2^(-s) (zeta(s) zeta(s - 11) - L(Delta, s)), the congruence mod 691,
      and Deligne's Ramanujan-Petersson bound on the shell-count fluctuation.

What it shows
  Among unit-area plane lattices, the hexagonal lattice rho is a stationary, isotropic local minimum (and the
  unique global minimum) of Z(z, s) for every s > 0 and of the heat trace Theta_z(t) for every t > 0, while
  the square lattice i is a stationary saddle point. In dimensions 4, 8, 16 and 24 the corresponding dense
  lattices have strictly lower Epstein zeta and heat-trace values than Z^d at unit covolume; in dimension 24
  the departure from the Eisenstein main term is Ramanujan's tau function.

Scope
  Periodic lattices with inverse-power or Gaussian pair sums; no claim is made beyond classical lattice
  sums, modular symmetry and the cited physical models (Wigner crystals and Abrikosov vortex lattices).
"""
import math

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from common import AQUA, BLUE, GRID, INK, INK_2, ORANGE, check, save

mp.mp.dps = 30
rng = np.random.default_rng(20261125)

RHO = mp.mpc(-0.5, mp.sqrt(3) / 2)
II = mp.mpc(0, 1)

# Nine class-number-one fundamental discriminants, ordered by |D|, with unit counts w_D and labels.
HEEGNER = [
    (-3, 6, "ρ (D=-3)"),
    (-4, 4, "i (D=-4)"),
    (-7, 2, "D=-7"),
    (-8, 2, "D=-8"),
    (-11, 2, "D=-11"),
    (-19, 2, "D=-19"),
    (-43, 2, "D=-43"),
    (-67, 2, "D=-67"),
    (-163, 2, "D=-163"),
]


def heegner_point(D):
    """Canonical point z_D in the fundamental domain representing O_D."""
    if D % 4 == 0:
        return mp.mpc(0, mp.sqrt(-D) / 2)
    return mp.mpc(-0.5, mp.sqrt(-D) / 2)


def lattice_pairs(z, R2=26.0):
    """All (m, n) != (0, 0) with Q_z(m, n) = |mz + n|^2 / y <= R2, returning list of pi * Q_z."""
    x, y = mp.re(z), mp.im(z)
    mmax = int(math.ceil(math.sqrt(float(R2 / y)))) + 1
    out = []
    for m in range(-mmax, mmax + 1):
        rem = float(R2 * y - (m * y) ** 2)
        if rem < -1e-12:
            continue
        span = math.sqrt(max(0.0, rem))
        center = -float(m * x)
        nmin = int(math.floor(center - span)) - 1
        nmax = int(math.ceil(center + span)) + 1
        for n in range(nmin, nmax + 1):
            if m == 0 and n == 0:
                continue
            q = ((m * x + n) ** 2 + (m * y) ** 2) / y
            if q <= R2:
                out.append(mp.pi * q)
    return out


def xi_2d(z, s, pairs=None):
    """Completed Epstein zeta xi(z, s) = pi^(-s) Gamma(s) Z(z, s) by Ewald splitting."""
    s = mp.mpf(s)
    if pairs is None:
        pairs = lattice_pairs(z)
    acc = -1 / s - 1 / (1 - s)
    for c in pairs:
        acc += mp.gammainc(s, c) * (c ** (-s)) + mp.gammainc(1 - s, c) * (c ** (s - 1))
    return acc


def epstein_2d(z, s, pairs=None):
    """Analytically continued 2D Epstein zeta Z(z, s) for unit-area lattice Z + Z z."""
    s = mp.mpf(s)
    return (mp.pi ** s) / mp.gamma(s) * xi_2d(z, s, pairs=pairs)


def theta_2d(z, t=1, R2=26.0):
    """Lattice heat trace Theta_z(t) = sum_{(m,n)} exp(-pi t Q_z(m, n)) for t > 0."""
    t = mp.mpf(t)
    pairs = lattice_pairs(z, R2=R2 / float(t))
    return 1 + sum(mp.exp(-t * c) for c in pairs)


def eta_abs_sq(z):
    """|eta(z)|^2 via the q-product, evaluated in the reduced fundamental domain if needed."""
    q = mp.exp(2j * mp.pi * z)
    prod = mp.mpc(1)
    k = 1
    while True:
        qk = q ** k
        if abs(qk) < mp.mpf("1e-35"):
            break
        prod *= 1 - qk
        k += 1
    val = (abs(q) ** (mp.mpf(1) / 24)) * abs(prod)
    return val ** 2


def kronecker_limit_c(z):
    """Constant term c(z) in Z(z, s) = pi/(s - 1) + c(z) + O(s - 1)."""
    return 2 * mp.pi * (mp.euler - mp.log(2) - mp.log(mp.sqrt(mp.im(z)) * eta_abs_sq(z)))


def kronecker_symbol(D, n):
    """Kronecker symbol (D/n) for integer D and positive integer n."""
    r = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0:
            return 0
        if D % 8 not in (1, 7):
            r = -r
    a = D % n
    m = n
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5):
                r = -r
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3:
            r = -r
        a %= m
    return r if m == 1 else 0


def L_dirichlet(D, s):
    """L(s, chi_D) via Hurwitz zeta, valid for all s != 1."""
    q = abs(D)
    s = mp.mpf(s)
    total = mp.mpf(0)
    for a in range(1, q + 1):
        c = kronecker_symbol(D, a)
        if c:
            total += c * mp.zeta(s, mp.mpf(a) / q)
    return total * (mp.mpf(q) ** (-s))


def grad_hess_mp(fn, z, h=mp.mpf("1e-7")):
    """Central finite-difference gradient and Hessian of real function fn(z) at z."""
    x, y = mp.re(z), mp.im(z)
    f0 = fn(z)
    fxp, fxm = fn(mp.mpc(x + h, y)), fn(mp.mpc(x - h, y))
    fyp, fym = fn(mp.mpc(x, y + h)), fn(mp.mpc(x, y - h))
    fpp = fn(mp.mpc(x + h, y + h))
    fpm = fn(mp.mpc(x + h, y - h))
    fmp = fn(mp.mpc(x - h, y + h))
    fmm = fn(mp.mpc(x - h, y - h))
    gx = (fxp - fxm) / (2 * h)
    gy = (fyp - fym) / (2 * h)
    hxx = (fxp - 2 * f0 + fxm) / (h * h)
    hyy = (fyp - 2 * f0 + fym) / (h * h)
    hxy = (fpp - fpm - fmp + fmm) / (4 * h * h)
    return gx, gy, hxx, hxy, hyy


def sl2z_act(g, z):
    return (g[0][0] * z + g[0][1]) / (g[1][0] * z + g[1][1])


# ---------------------------------------------------------------------------------------------------
print("(1) functional equation, modular invariance, Kronecker limit and hyperbolic Laplacian")
z_test = mp.mpc("0.23", "1.37")
pairs_test = lattice_pairs(z_test)
worst_fe = max(
    abs(xi_2d(z_test, s, pairs_test) - xi_2d(z_test, 1 - s, pairs_test)) / abs(xi_2d(z_test, s, pairs_test))
    for s in (mp.mpf("0.3"), mp.mpf("0.5"), mp.mpf("1.5"), mp.mpf("2.0"), mp.mpf("3.0"))
)
check(worst_fe < mp.mpf("1e-20"),
      f"functional equation xi(z, s) = xi(z, 1 - s) at z = 0.23 + 1.37i (rel error {mp.nstr(worst_fe, 3)})")

GEN = {"T": ((1, 1), (0, 1)), "t": ((1, -1), (0, 1)), "S": ((0, -1), (1, 0))}
worst_mod = mp.mpf(0)
z_base = mp.mpc("0.17", "1.21")
base_val = epstein_2d(z_base, 2)
for _ in range(50):
    g = ((1, 0), (0, 1))
    for ch in rng.choice(list("TtS"), size=int(rng.integers(1, 7))):
        h = GEN[ch]
        g = tuple(tuple(sum(g[i][k] * h[k][j] for k in range(2)) for j in range(2)) for i in range(2))
    zw = sl2z_act(g, z_base)
    worst_mod = max(worst_mod, abs(epstein_2d(zw, 2, lattice_pairs(zw, R2=30.0)) - base_val))
worst_mod = max(worst_mod, abs(epstein_2d(mp.mpc(-mp.re(z_base), mp.im(z_base)), 2) - base_val))
check(worst_mod < mp.mpf("1e-18"),
      f"SL(2, Z) and reflection invariance of Z(z, 2) across 50 random words (err {mp.nstr(worst_mod, 3)})")

eps = mp.mpf("1e-7")
worst_kl = mp.mpf(0)
for z in (II, RHO, z_test):
    pairs = lattice_pairs(z)
    c_num = (epstein_2d(z, 1 + eps, pairs) + epstein_2d(z, 1 - eps, pairs)) / 2
    c_exa = kronecker_limit_c(z)
    worst_kl = max(worst_kl, abs(c_num - c_exa))
check(worst_kl < mp.mpf("1e-11"),
      f"Kronecker first limit formula at i, rho and 0.23 + 1.37i (err {mp.nstr(worst_kl, 3)})")

worst_lap = mp.mpf(0)
for z in (II, RHO, z_test):
    y = mp.im(z)
    for s in (mp.mpf("0.5"), mp.mpf("2.0"), mp.mpf("3.0")):
        val = epstein_2d(z, s)
        _, _, zxx, _, zyy = grad_hess_mp(lambda w: epstein_2d(w, s), z)
        err = abs(y * y * (zxx + zyy) - s * (s - 1) * val) / (1 + abs(val))
        worst_lap = max(worst_lap, err)
check(worst_lap < mp.mpf("1e-8"),
      f"hyperbolic Laplacian y^2 (Z_xx + Z_yy) = s(s - 1) Z at i, rho, z_test (rel err {mp.nstr(worst_lap, 3)})")

# ---------------------------------------------------------------------------------------------------
print("(2) all nine class-number-one lattices at unit covolume")
heegner_rows = []
worst_fact = mp.mpf(0)
for D, wD, lab in HEEGNER:
    zD = heegner_point(D)
    pairs = lattice_pairs(zD, R2=30.0)
    scale = mp.sqrt(-D) / 2
    vals = {}
    for s in (mp.mpf("0.5"), mp.mpf("2.0"), mp.mpf("3.0")):
        z_ewald = epstein_2d(zD, s, pairs)
        z_lfun = wD * (scale ** s) * mp.zeta(s) * L_dirichlet(D, s)
        worst_fact = max(worst_fact, abs(z_ewald - z_lfun) / abs(z_lfun))
        vals[float(s)] = z_lfun
    c_val = kronecker_limit_c(zD)
    b_val = theta_2d(zD, 1, R2=30.0)
    heegner_rows.append((D, wD, lab, zD, vals[0.5], c_val, vals[2.0], vals[3.0], b_val))

check(worst_fact < mp.mpf("1e-18"),
      f"Z(z_D, s) = w_D (sqrt(|D|)/2)^s zeta(s) L(s, chi_D) for all 9 Heegner fields at s = 1/2, 2, 3 "
      f"(rel err {mp.nstr(worst_fact, 3)})")

for D, wD, lab, zD, z05, cval, z2, z3, bval in heegner_rows:
    print(f"  D={D:4d}  Z(1/2)={float(z05):11.7f}  c(z)={float(cval):9.6f}  "
          f"Z(2)={float(z2):9.6f}  Z(3)={float(z3):9.6f}  Theta(1)={float(bval):9.6f}")

rho_row, sq_row = heegner_rows[0], heegner_rows[1]
check(all(rho_row[4] < r[4] and rho_row[5] < r[5] and rho_row[6] < r[6] and rho_row[7] < r[7] and rho_row[8] < r[8]
          for r in heegner_rows[1:]),
      "D = -3 (hexagonal) is strictly smaller than the other 8 Heegner lattices on Z(1/2), c, Z(2), Z(3), Theta(1)")

beta_sq_exact = mp.sqrt(mp.pi) / (mp.gamma(mp.mpf(3) / 4) ** 2)
check(abs(sq_row[8] - beta_sq_exact) < mp.mpf("1e-20")
      and abs(rho_row[8] - mp.mpf("1.15959526696")) < mp.mpf("1e-10")
      and abs(sq_row[8] - mp.mpf("1.18034059902")) < mp.mpf("1e-10"),
      f"Abrikosov parameters: beta_A(rho) = {float(rho_row[8]):.11f} < beta_A(i) = {float(sq_row[8]):.11f}")

wigner_rho = 3 * (mp.sqrt(3) / 2) ** mp.mpf("0.5") * mp.zeta(mp.mpf("0.5")) * L_dirichlet(-3, mp.mpf("0.5"))
wigner_sq = 2 * mp.zeta(mp.mpf("0.5")) * L_dirichlet(-4, mp.mpf("0.5"))
check(abs(rho_row[4] / 2 - wigner_rho) < mp.mpf("1e-25")
      and abs(sq_row[4] / 2 - wigner_sq) < mp.mpf("1e-25")
      and abs(wigner_rho - mp.mpf("-1.96051578932")) < mp.mpf("1e-10")
      and abs(wigner_sq - mp.mpf("-1.95013246000")) < mp.mpf("1e-10")
      and wigner_rho < wigner_sq,
      f"2D Wigner crystal energy per particle: E(rho) = {float(wigner_rho):.11f} < E(i) = {float(wigner_sq):.11f}")

# ---------------------------------------------------------------------------------------------------
print("(3) stationarity, Hessian isotropy at rho, and saddle at i")
for name, fn, lap_fn in [
    ("Z(z, 1/2)", lambda z: epstein_2d(z, mp.mpf("0.5")), lambda z: -mp.mpf("0.25") * epstein_2d(z, mp.mpf("0.5"))),
    ("c(z)", kronecker_limit_c, lambda z: mp.pi),
    ("Z(z, 2)", lambda z: epstein_2d(z, 2), lambda z: 2 * epstein_2d(z, 2)),
    ("Z(z, 3)", lambda z: epstein_2d(z, 3), lambda z: 6 * epstein_2d(z, 3)),
    ("Theta_z(1)", lambda z: theta_2d(z, 1), None),
]:
    gx_r, gy_r, hxx_r, hxy_r, hyy_r = grad_hess_mp(fn, RHO)
    gx_i, gy_i, hxx_i, hxy_i, hyy_i = grad_hess_mp(fn, II)
    check(max(abs(gx_r), abs(gy_r), abs(gx_i), abs(gy_i)) < mp.mpf("1e-11"),
          f"{name}: gradient vanishes at rho and i")
    check(abs(hxy_r) < mp.mpf("1e-9") and abs(hxx_r - hyy_r) < mp.mpf("1e-9") and hxx_r > 0,
          f"{name} at rho: isotropic minimum (H_xx = H_yy = {float(hxx_r):.6f} > 0, H_xy ~ 0)")
    check(abs(hxy_i) < mp.mpf("1e-9") and hxx_i < 0 < hyy_i,
          f"{name} at i: saddle point (H_xx = {float(hxx_i):.6f} < 0 < H_yy = {float(hyy_i):.6f})")
    if lap_fn is not None:
        lap_r = lap_fn(RHO)
        check(abs(hxx_r - (2 * lap_r) / 3) < mp.mpf("1e-7"),
              f"{name} at rho: H_xx = H_yy = (2/3) Delta_hyp = {float(2*lap_r/3):.6f}")

# Fundamental domain grid search for global minimality and arc monotonicity
xs_grid = np.linspace(-0.5, 0.5, 41)
ys_grid = np.linspace(0.866, 2.2, 41)
grid_min_z2, grid_min_th = 1e9, 1e9
for xv in xs_grid:
    for yv in ys_grid:
        if xv * xv + yv * yv < 1.0 - 1e-6:
            continue
        zv = mp.mpc(float(xv), float(yv))
        grid_min_z2 = min(grid_min_z2, float(epstein_2d(zv, 2, lattice_pairs(zv, R2=20.0))))
        grid_min_th = min(grid_min_th, float(theta_2d(zv, 1, R2=20.0)))
check(grid_min_z2 >= float(rho_row[6]) - 1e-9 and grid_min_th >= float(rho_row[8]) - 1e-9,
      f"global minimum over fundamental domain grid attained at rho (Z(2) >= {float(rho_row[6]):.6f}, "
      f"Theta(1) >= {float(rho_row[8]):.6f})")

thetas = np.linspace(math.pi / 2, 2 * math.pi / 3, 25)
arc_z2 = [float(epstein_2d(mp.mpc(math.cos(t), math.sin(t)), 2)) for t in thetas]
check(all(arc_z2[k + 1] < arc_z2[k] for k in range(len(arc_z2) - 1)),
      "Z(e^{i theta}, 2) decreases strictly along the unit arc from i to rho")

# ---------------------------------------------------------------------------------------------------
print("(4) higher-dimensional optimal lattices (d = 4, 8, 16, 24)")


def theta3(q):
    """Jacobi theta_3(q) = sum_{n in Z} q^{n^2} for |q| < 1."""
    s = mp.mpf(1)
    n = 1
    while True:
        term = q ** (n * n)
        if abs(term) < mp.mpf("1e-35"):
            break
        s += 2 * term
        n += 1
    return s


def epstein_unimodular_from_theta(theta_fn, d, s):
    """Z_Lambda(s) for a unimodular lattice in R^d via Poisson summation of Theta_Lambda(t) = sum exp(-pi t |v|^2):
    pi^(-s) Gamma(s) Z(s) = -1/s - 1/(d/2 - s) + int_1^infty [t^(s-1) + t^(d/2 - s - 1)] (Theta(t) - 1) dt."""
    s = mp.mpf(s)
    half_d = mp.mpf(d) / 2
    integrand = lambda t: (t ** (s - 1) + t ** (half_d - s - 1)) * (theta_fn(t) - 1)
    integral = mp.quad(integrand, [1, 4, 20])
    xi = -1 / s - 1 / (half_d - s) + integral
    return (mp.pi ** s) / mp.gamma(s) * xi


def theta_zd(d, t):
    return theta3(mp.exp(-mp.pi * t)) ** d


def theta_d4_unit(t):
    # D_4 scaled to unit covolume: |v|^2 -> |v|^2 / sqrt(2), and Theta_{D_4}(q) = (theta3^4 + theta4^4)/2
    q = mp.exp(-mp.pi * t / mp.sqrt(2))
    t3 = theta3(q)
    t4 = theta3(-q)
    return (t3 ** 4 + t4 ** 4) / 2


def theta_e8(t):
    # Theta_{E8}(t) = (theta2^8 + theta3^8 + theta4^8)/2 with q = exp(-pi t)
    q = mp.exp(-mp.pi * t)
    t3 = theta3(q)
    t4 = theta3(-q)
    # theta2(q) = 2 q^(1/4) sum_{n>=0} q^{n(n+1)}
    s2 = mp.mpf(0)
    n = 0
    while True:
        term = q ** (mp.mpf(n * (n + 1)) + mp.mpf(1) / 4)
        if term < mp.mpf("1e-35"):
            break
        s2 += 2 * term
        n += 1
    return (s2 ** 8 + t3 ** 8 + t4 ** 8) / 2


# d = 4: Z^4 vs D_4
for s in (3, 4):
    z4_exact = 8 * (1 - mp.mpf(2) ** (2 - 2 * s)) * mp.zeta(s) * mp.zeta(s - 1)
    z4_num = epstein_unimodular_from_theta(lambda t: theta_zd(4, t), 4, s)
    d4_exact = 24 * (mp.mpf(2) ** (-mp.mpf(s) / 2)) * (1 - mp.mpf(2) ** (1 - s)) * mp.zeta(s) * mp.zeta(s - 1)
    d4_num = epstein_unimodular_from_theta(theta_d4_unit, 4, s)
    check(abs(z4_exact - z4_num) / z4_exact < mp.mpf("1e-18")
          and abs(d4_exact - d4_num) / d4_exact < mp.mpf("1e-18")
          and d4_exact < z4_exact,
          f"d = 4 at s = {s}: Z_D4_unit = {float(d4_exact):.8f} < Z_Z4 = {float(z4_exact):.8f}")

# d = 8: Z^8 vs E_8
for s in (5, 6):
    z8_num = epstein_unimodular_from_theta(lambda t: theta_zd(8, t), 8, s)
    e8_exact = 240 * (mp.mpf(2) ** (-s)) * mp.zeta(s) * mp.zeta(s - 3)
    e8_num = epstein_unimodular_from_theta(theta_e8, 8, s)
    check(abs(e8_exact - e8_num) / e8_exact < mp.mpf("1e-18") and e8_exact < z8_num,
          f"d = 8 at s = {s}: Z_E8 = {float(e8_exact):.8f} < Z_Z8 = {float(z8_num):.8f}")
check(theta_e8(1) < theta_zd(8, 1),
      f"d = 8 heat trace at t = 1: Theta_E8(1) = {float(theta_e8(1)):.8f} < Theta_Z8(1) = {float(theta_zd(8, 1)):.8f}")

# d = 16: Z^16 vs E_8 + E_8 (and D_16^+)
for s in (9, 10):
    z16_num = epstein_unimodular_from_theta(lambda t: theta_zd(16, t), 16, s)
    m16_exact = 480 * (mp.mpf(2) ** (-s)) * mp.zeta(s) * mp.zeta(s - 7)
    m16_num = epstein_unimodular_from_theta(lambda t: theta_e8(t) ** 2, 16, s)
    check(abs(m16_exact - m16_num) / m16_exact < mp.mpf("1e-18") and m16_exact < z16_num,
          f"d = 16 at s = {s}: Z_(E8+E8) = {float(m16_exact):.8f} < Z_Z16 = {float(z16_num):.8f}")

# d = 24: Ramanujan tau(n), Leech lattice Lambda_24 vs Z^24
NMAX = 200
# Compute Delta(q) = q * prod_{k=1..NMAX} (1 - q^k)^24 exactly in Python ints
poly = [0] * (NMAX + 1)
poly[0] = 1
for k in range(1, NMAX + 1):
    # multiply by (1 - q^k)^24 via 24 steps of (1 - q^k)
    for _ in range(24):
        for j in range(NMAX, k - 1, -1):
            poly[j] -= poly[j - k]
tau = {n: poly[n - 1] for n in range(1, NMAX + 1)}
sigma11 = {n: sum(d ** 11 for d in range(1, n + 1) if n % d == 0) for n in range(1, NMAX + 1)}
r_leech = {n: (65520 * (sigma11[n] - tau[n])) // 691 for n in range(1, NMAX + 1)}

check(all((sigma11[n] - tau[n]) % 691 == 0 for n in range(1, NMAX + 1))
      and r_leech[1] == 0 and r_leech[2] == 196560,
      f"Leech lattice shell counts: 691 | (sigma_11(n) - tau(n)) for n <= {NMAX}, r(2) = 0, r(4) = 196560")

primes = [p for p in range(2, NMAX + 1) if all(p % d for d in range(2, math.isqrt(p) + 1))]
max_deligne_ratio = max(abs(tau[p]) / (2 * (p ** 5.5)) for p in primes)
check(max_deligne_ratio < 1.0,
      f"Deligne bound |tau(p)| <= 2 p^(11/2) for all {len(primes)} primes <= {NMAX} (max ratio {max_deligne_ratio:.4f})")


def theta_leech(t):
    # Theta_{Lambda_24}(t) = E_4(it)^3 - 720 Delta(it), with q = exp(-2 pi t)
    # Wait: for even unimodular lattice of covolume 1, sum exp(-pi t |v|^2) = sum r(2n) exp(-2 pi t n)
    q = mp.exp(-2 * mp.pi * t)
    # E_4(q) = 1 + 240 sum sigma_3(n) q^n, Delta(q) = sum tau(n) q^n; converged well for t >= 1
    e4 = mp.mpf(1)
    delta = mp.mpf(0)
    for n in range(1, NMAX + 1):
        qn = q ** n
        if qn < mp.mpf("1e-35"):
            break
        s3 = sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
        e4 += 240 * s3 * qn
        delta += tau[n] * qn
    return e4 ** 3 - 720 * delta


for s in (13, 14):
    z24_num = epstein_unimodular_from_theta(lambda t: theta_zd(24, t), 24, s)
    L_delta = sum(mp.mpf(tau[n]) / (mp.mpf(n) ** s) for n in range(1, NMAX + 1))
    leech_lfun = (mp.mpf(65520) / 691) * (mp.mpf(2) ** (-s)) * (mp.zeta(s) * mp.zeta(s - 11) - L_delta)
    leech_ewald = epstein_unimodular_from_theta(theta_leech, 24, s)
    check(abs(leech_lfun - leech_ewald) / leech_lfun < mp.mpf("1e-13") and leech_lfun < z24_num,
          f"d = 24 at s = {s}: Z_Leech = {float(leech_lfun):.10f} < Z_Z24 = {float(z24_num):.8f}")
check(theta_leech(1) < theta_zd(24, 1),
      f"d = 24 heat trace at t = 1: Theta_Leech(1) = {float(theta_leech(1)):.10f} < Theta_Z24(1) = {float(theta_zd(24, 1)):.8f}")

# ---------------------------------------------------------------------------------------------------
print("figures")
# Figure 1: stability-landscape
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.6), gridspec_kw={"width_ratios": [1.25, 1.0], "wspace": 0.34})

ax = axes[0]
xs = np.linspace(-0.55, 0.55, 56)
ys = np.linspace(0.84, 1.75, 56)
Xg, Yg = np.meshgrid(xs, ys)
Zg = np.full_like(Xg, np.nan)
for i in range(Xg.shape[0]):
    for j in range(Xg.shape[1]):
        xv, yv = float(Xg[i, j]), float(Yg[i, j])
        if yv > 0.82:
            Zg[i, j] = float(epstein_2d(mp.mpc(xv, yv), 2, lattice_pairs(mp.mpc(xv, yv), R2=18.0)))

levels = np.linspace(6.0, 9.0, 13)
cs = ax.contourf(Xg, Yg, np.minimum(Zg, 9.0), levels=levels, cmap="Blues", extend="max")
ax.contour(Xg, Yg, Zg, levels=[float(sq_row[6])], colors=[ORANGE], linewidths=1.2, linestyles="--")

# Fundamental domain boundary
th_fd = np.linspace(math.pi / 3, 2 * math.pi / 3, 200)
ax.plot(np.cos(th_fd), np.sin(th_fd), color=INK, lw=1.3)
ax.plot([-0.5, -0.5], [math.sqrt(3) / 2, 1.75], color=INK, lw=1.3)
ax.plot([0.5, 0.5], [math.sqrt(3) / 2, 1.75], color=INK, lw=1.3)

# Elliptic and first Heegner points
ax.plot([-0.5, 0.5], [math.sqrt(3) / 2, math.sqrt(3) / 2], "o", color=AQUA, ms=6.5, mec="white", mew=1.2, zorder=5)
ax.annotate("ρ (min)", (-0.5, math.sqrt(3) / 2), textcoords="offset points", xytext=(6, 4), fontsize=8.5, color=INK)
ax.plot([0.0], [1.0], "s", color=ORANGE, ms=6, mec="white", mew=1.2, zorder=5)
ax.annotate("i (saddle)", (0.0, 1.0), textcoords="offset points", xytext=(6, 4), fontsize=8.5, color=INK)
for D, _, _ in HEEGNER[2:5]:
    zD = heegner_point(D)
    ax.plot([float(mp.re(zD))], [float(mp.im(zD))], "o", color=INK_2, ms=3.5, zorder=4)
    ax.annotate(f"{D}", (float(mp.re(zD)), float(mp.im(zD))), textcoords="offset points",
                xytext=(5, -2), fontsize=7.5, color=INK_2)

ax.set_xlim(-0.55, 0.55)
ax.set_ylim(0.84, 1.75)
ax.set_aspect("equal")
ax.set_xlabel("x = Re z")
ax.set_ylabel("y = Im z")
ax.set_title("Epstein zeta Z(z, 2) on the upper half-plane", fontsize=9.5)
cb = fig.colorbar(cs, ax=ax, shrink=0.84, pad=0.02)
cb.ax.set_title("Z(z, 2)", fontsize=8)

ax = axes[1]
u = np.linspace(-0.55, 0.55, 111)
# Arc through i: z = exp(i(pi/2 + u)) -> distance from i along unit circle is |u|
z_arc_vals = [float(epstein_2d(mp.mpc(math.cos(math.pi / 2 + t), math.sin(math.pi / 2 + t)), 2)) for t in u]
# Vertical axis through i: z = i * exp(u) -> hyperbolic distance from i is |u|
z_ver_vals = [float(epstein_2d(mp.mpc(0.0, math.exp(t)), 2)) for t in u]
ax.plot(u, z_arc_vals, color=AQUA, lw=2, label="unit arc |z| = 1 (shear)")
ax.plot(u, z_ver_vals, color=BLUE, lw=2, label="vertical axis x = 0 (stretch)")
ax.plot([0.0], [float(sq_row[6])], "s", color=ORANGE, ms=6, mec="white", mew=1.2, zorder=5)
ax.plot([-math.pi / 6, math.pi / 6], [float(rho_row[6]), float(rho_row[6])], "o", color=AQUA, ms=5.5,
        mec="white", mew=1.2, zorder=5)
ax.annotate("ρ", (math.pi / 6, float(rho_row[6])), textcoords="offset points", xytext=(0, -11), ha="center", fontsize=8.5)
ax.annotate("i", (0.0, float(sq_row[6])), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=8.5)
ax.grid(color=GRID, lw=0.6)
ax.set_xlabel("hyperbolic coordinate from i")
ax.set_ylabel("Z(z, 2)")
ax.set_title("Cross-sections through the saddle i", fontsize=9.5)
ax.legend(loc="upper center", fontsize=8)
save(fig, "stability-landscape")

# Figure 2: stability-dimensions
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5), gridspec_kw={"wspace": 0.34})

ax = axes[0]
idx = np.arange(len(heegner_rows))
z2_vals = [float(r[6]) for r in heegner_rows]
th_vals = [float(r[8]) for r in heegner_rows]
ax.plot(idx, z2_vals, "o-", color=BLUE, ms=5.5, label="Z(z_D, 2)")
ax.plot(idx[0], z2_vals[0], "o", color=AQUA, ms=7.5, mec="white", mew=1.2, zorder=5)
ax.plot(idx[1], z2_vals[1], "s", color=ORANGE, ms=6.5, mec="white", mew=1.2, zorder=5)
ax.set_xticks(idx)
ax.set_xticklabels([str(r[0]) for r in heegner_rows], fontsize=8)
ax.set_xlabel("discriminant D (class number 1)")
ax.set_ylabel("Z(z_D, 2)")
ax.set_title("Nine class-number-one lattices", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)

ax2 = ax.twinx()
ax2.spines["top"].set_visible(False)
ax2.plot(idx, th_vals, "^--", color=INK_2, lw=1.2, ms=4.5, label="Θ(1)")
ax2.set_ylabel("Abrikosov Θ(1)", color=INK_2, fontsize=9)
ax2.tick_params(axis="y", colors=INK_2, labelsize=8.5)
ax.annotate("ρ", (0, z2_vals[0]), textcoords="offset points", xytext=(7, -3), fontsize=8.5, color=INK)
ax.annotate("i", (1, z2_vals[1]), textcoords="offset points", xytext=(7, -4), fontsize=8.5, color=INK)

ax = axes[1]
ps = np.array(primes, dtype=float)
rel_fluc = np.array([-tau[p] / sigma11[p] for p in primes], dtype=float)
deligne_env = np.array([2.0 * (p ** 5.5) / sigma11[p] for p in primes], dtype=float)
ax.fill_between(ps, -deligne_env, deligne_env, color=BLUE, alpha=0.16, label="Deligne bound ±2p^(11/2)/σ₁₁(p)")
ax.plot(ps, rel_fluc, "o", color=BLUE, ms=4, label="−τ(p)/σ₁₁(p) in r_{Λ₂₄}(2p)")
ax.axhline(0.0, color=INK_2, lw=0.8)
ax.plot([2.0], [-tau[2] / sigma11[2]], "o", color=ORANGE, ms=5.5, mec="white", mew=1.0, zorder=5)
ax.annotate("p=2", (2.0, -tau[2] / sigma11[2]), textcoords="offset points", xytext=(6, -2), fontsize=8, color=INK)
ax.set_xscale("log")
ax.set_xlabel("prime p")
ax.set_ylabel("relative cusp-form term")
ax.set_title("Leech lattice Λ₂₄ shell fluctuation", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper right", fontsize=8)
save(fig, "stability-dimensions")
print("done")
