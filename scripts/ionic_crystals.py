"""Note 15: neutral sublattices, pole cancellation and two-dimensional ionic crystals.

What it computes
  (1) Ramified-prime coset characterisations in Z[i] mod (1 + i) and Z[omega] mod (1 - omega):
      exact norm-divisibility checks up to norm 500, equality of cosets 1 and 2 mod 3 at every shell,
      universal cell energy E_cell(s) = -(3/2)(q_0^2 + q_1^2 + q_2^2)(1 - 3^(1 - s)) zeta(s) L(s, chi_-3)
      at s = 2 and s = 3 for honeycomb AB, triangular AB_2 and 20 random neutral triples, and
      cancellation of the s = 1 pole: M_sq(1) = -pi log 2 and M_hc(1) = -(pi log 3)/sqrt(3).
  (2) Number-theory-free real-space Coulomb (s = 1/2) summation: Evjen neutral squares for the square
      NaCl monolayer, and C_3 / C_6 neutral cluster sums with second-moment boundary tail for
      honeycomb AB and triangular AB_2, agreeing with the exact L-function formulas.
  (3) Bond-length vs. constant-density competition between square and honeycomb crystals across s, and
      the crossover bond-length ratio at s = 1/2.
  (4) Non-universality at D = -7 (p = 7): two neutral charge vectors on O_-7 / (sqrt(-7)) with the
      same sum of squares have distinct supercell energies.

What it shows
  Charge neutrality cancels the s = 1 pole of the single-species Epstein zeta function cleanly,
  collapsing every neutral charge assignment on Z[i]/(1+i) or Z[omega]/(1-omega) to a single
  L-function product. At fixed bond length the square crystal binds more tightly than honeycomb,
  while at fixed ion density the honeycomb crystal packs closer and wins.

Scope
  Rigid two-dimensional point-charge lattices with pair potentials r^(-2s); no claim is made beyond
  classical electrostatics, lattice sums and Dirichlet L-functions.
"""
import math

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from common import AQUA, BLUE, GRID, INK, INK_2, ORANGE, check, save

mp.mp.dps = 30
rng = np.random.default_rng(20261125)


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
    """L(s, chi_D) via Hurwitz zeta."""
    q = abs(D)
    s = mp.mpf(s)
    total = mp.mpf(0)
    for a in range(1, q + 1):
        c = kronecker_symbol(D, a)
        if c:
            total += c * mp.zeta(s, mp.mpf(a) / q)
    return total * (mp.mpf(q) ** (-s))


def Z_sq_unscaled(s):
    """Epstein zeta of Z[i]: sum' (x^2 + y^2)^(-s) = 4 zeta(s) L(s, chi_-4)."""
    s = mp.mpf(s)
    return 4 * mp.zeta(s) * L_dirichlet(-4, s)


def Z_hex_unscaled(s):
    """Epstein zeta of Z[omega]: sum' (a^2 - ab + b^2)^(-s) = 6 zeta(s) L(s, chi_-3)."""
    s = mp.mpf(s)
    return 6 * mp.zeta(s) * L_dirichlet(-3, s)


def M_sq(s):
    """Madelung energy per ion of square NaCl monolayer at nearest-neighbour distance 1."""
    s = mp.mpf(s)
    if s == 1:
        return -mp.pi * mp.log(2)
    return -4 * (1 - mp.mpf(2) ** (1 - s)) * mp.zeta(s) * L_dirichlet(-4, s)


def M_hc(s):
    """Madelung energy per ion of honeycomb AB monolayer at nearest-neighbour distance 1."""
    s = mp.mpf(s)
    if s == 1:
        return -mp.pi * mp.log(3) / mp.sqrt(3)
    return -3 * (1 - mp.mpf(3) ** (1 - s)) * mp.zeta(s) * L_dirichlet(-3, s)


# ---------------------------------------------------------------------------------------------------
print("(1) ramified-prime cosets, universal neutral formula and s = 1 pole cancellation")
MAXN = 500
rmax_sq = math.isqrt(MAXN) + 2
ok_sq = True
for x in range(-rmax_sq, rmax_sq + 1):
    for y in range(-rmax_sq, rmax_sq + 1):
        nrm = x * x + y * y
        if nrm <= MAXN:
            if (nrm % 2 == 0) != ((x + y) % 2 == 0):
                ok_sq = False
check(ok_sq, f"Z[i]: 2 | (x^2 + y^2) iff 2 | (x + y) for all vectors of norm <= {MAXN}")

rmax_hex = int(math.ceil(math.sqrt(4 * MAXN / 3))) + 2
coset_counts = [{}, {}, {}]
ok_hex = True
for a in range(-rmax_hex, rmax_hex + 1):
    for b in range(-rmax_hex, rmax_hex + 1):
        nrm = a * a - a * b + b * b
        if 1 <= nrm <= MAXN:
            if (nrm % 3 == 0) != ((a + b) % 3 == 0):
                ok_hex = False
            c = (a + b) % 3
            coset_counts[c][nrm] = coset_counts[c].get(nrm, 0) + 1
check(ok_hex and all(coset_counts[1].get(n, 0) == coset_counts[2].get(n, 0) for n in range(1, MAXN + 1)),
      f"Z[omega]: 3 | (a^2 - ab + b^2) iff 3 | (a + b), and cosets 1 and 2 mod 3 have equal counts for all n <= {MAXN}")

# Direct convergent spatial verification at s = 2 and s = 3 of the universal 3-coset cell formula
R_cut = 140
S_coset = {s: [mp.mpf(0), mp.mpf(0), mp.mpf(0)] for s in (2, 3)}
for a in range(-2 * R_cut, 2 * R_cut + 1):
    for b in range(-2 * R_cut, 2 * R_cut + 1):
        nrm = a * a - a * b + b * b
        if 1 <= nrm <= R_cut * R_cut:
            c = (a + b) % 3
            for s in (2, 3):
                S_coset[s][c] += mp.mpf(1) / (mp.mpf(nrm) ** s)

# Analytic disc tail outside nrm > R_cut^2: each coset has density 1/(3 * sqrt(3)/2) = 2/(3 sqrt(3))
# Integral_R^inf (2 / (3 sqrt 3)) * 2 pi r / r^(2s) dr = (4 pi / (3 sqrt 3)) * R^(2 - 2s) / (2s - 2)
for s in (2, 3):
    tail = (4 * mp.pi / (3 * mp.sqrt(3))) * (mp.mpf(R_cut) ** (2 - 2 * s)) / (2 * s - 2)
    S0, S1, S2 = [v + tail for v in S_coset[s]]
    # Exact values: S0 = 3^(-s) * Z_hex(s), S1 = S2 = (1 - 3^(-s))/2 * Z_hex(s)
    Zhex = Z_hex_unscaled(s)
    S0_ex = (mp.mpf(3) ** (-s)) * Zhex
    S1_ex = (1 - mp.mpf(3) ** (-s)) / 2 * Zhex
    check(abs(S0 - S0_ex) < mp.mpf("1e-7") and abs(S1 - S1_ex) < mp.mpf("1e-7") and abs(S1 - S2) < mp.mpf("1e-25"),
          f"s = {s}: direct coset sums on Z[omega] with disc tail match exact L-values to < 1e-7")

    triples = [(0.0, 1.0, -1.0), (2.0, -1.0, -1.0)]
    for _ in range(20):
        u, v = float(rng.normal()), float(rng.normal())
        triples.append((u, v, -(u + v)))
    worst_cell = mp.mpf(0)
    for q0, q1, q2 in triples:
        qs = [mp.mpf(q0), mp.mpf(q1), mp.mpf(q2)]
        qnorm = sum(q * q for q in qs)
        direct_cell = sum(
            qs[i] * qs[j] * [S0_ex, S1_ex, S1_ex][(i - j) % 3]
            for i in range(3) for j in range(3)
        ) / 2
        closed_cell = -mp.mpf("1.5") * qnorm * (1 - mp.mpf(3) ** (1 - s)) * mp.zeta(s) * L_dirichlet(-3, s)
        worst_cell = max(worst_cell, abs(direct_cell - closed_cell))
    check(worst_cell < mp.mpf("1e-25"),
          f"s = {s}: universal cell energy -(3/2)(sum q^2)(1 - 3^(1-s)) zeta(s) L(s, chi_-3) for AB, AB_2 & 20 random neutral triples")

# Pole cancellation at s = 1
eps = mp.mpf("1e-8")
msq_lim = (M_sq(1 + eps) + M_sq(1 - eps)) / 2
mhc_lim = (M_hc(1 + eps) + M_hc(1 - eps)) / 2
check(abs(msq_lim - M_sq(1)) < mp.mpf("1e-13") and abs(mhc_lim - M_hc(1)) < mp.mpf("1e-13"),
      f"pole cancellation at s = 1: M_sq(1) = {float(M_sq(1)):.10f} (-pi log 2), "
      f"M_hc(1) = {float(M_hc(1)):.10f} (-pi log 3 / sqrt 3)")

# ---------------------------------------------------------------------------------------------------
print("(2) number-theory-free real-space Coulomb (s = 1/2) summation")


def evjen_square(M):
    """Direct real-space Evjen Madelung sum on Z^2 up to half-width M."""
    xs = np.arange(-M, M + 1, dtype=float)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    W = np.ones_like(X)
    W[0, :] *= 0.5
    W[-1, :] *= 0.5
    W[:, 0] *= 0.5
    W[:, -1] *= 0.5
    mask = (X != 0) | (Y != 0)
    R = np.hypot(X[mask], Y[mask])
    sgn = np.where((np.abs(X[mask] + Y[mask]).astype(int) % 2) == 0, -1.0, 1.0)
    return float(np.sum(W[mask] * sgn / R))


alpha_sq_exact = float(-M_sq(mp.mpf("0.5")))
sq_Ms = [10, 20, 40, 80, 120]
sq_vals = [evjen_square(m) for m in sq_Ms]
check(abs(sq_vals[-1] - alpha_sq_exact) < 2e-5,
      f"square real-space Evjen (M = 120): {sq_vals[-1]:.8f} vs L-value {alpha_sq_exact:.8f} "
      f"(err {abs(sq_vals[-1] - alpha_sq_exact):.2e})")


def honeycomb_cluster_sum(Rmax):
    """Direct real-space C3-symmetric neutral cluster sum on Z[omega], no L-functions used.
    Returns (unaccelerated_sum, tail_corrected_sum)."""
    # L0 = {(u, v): u + v == 0 mod 3} generated by g1 = (1, -1) and g2 = (2, 1)
    # R = m*g1 + n*g2 covers L0 bijectively.
    lim = int(math.ceil(Rmax / math.sqrt(3) * 1.3)) + 3
    m_arr = np.arange(-lim, lim + 1)
    mg, ng = np.meshgrid(m_arr, m_arr, indexing="ij")
    ru = mg + 2 * ng
    rv = -mg + ng
    r2 = ru * ru - ru * rv + rv * rv
    inside = (r2 > 0) & (r2 <= Rmax * Rmax)
    ru_in = ru[inside].astype(float)
    rv_in = rv[inside].astype(float)
    r_in = np.sqrt(r2[inside].astype(float))
    total = 1.0  # R = 0 contributes +1/3 from each of the 3 nearest B-neighbours at distance 1
    term = -1.0 / r_in
    for du, dv in ((1, 0), (0, 1), (-1, -1)):
        nu, nv = ru_in + du, rv_in + dv
        term += (1.0 / 3.0) / np.sqrt(nu * nu - nu * nv + nv * nv)
    total += float(np.sum(term))
    # Second-moment tail from +1/(4 |R|^3) per cell of area (3 sqrt 3)/2: pi / (3 sqrt 3 Rmax)
    tail = math.pi / (3.0 * math.sqrt(3.0) * Rmax)
    return total, total + tail


alpha_hc_exact = float(-M_hc(mp.mpf("0.5")))
hc_Rs = [20, 40, 80, 120, 180]
hc_raw = []
hc_corr = []
for r in hc_Rs:
    raw, corr = honeycomb_cluster_sum(r)
    hc_raw.append(raw)
    hc_corr.append(corr)
check(abs(hc_raw[-1] - alpha_hc_exact) < 4e-3 and abs(hc_corr[-1] - alpha_hc_exact) < 5e-6,
      f"honeycomb real-space C3 cluster (R = 180): raw = {hc_raw[-1]:.7f}, tail-corrected = {hc_corr[-1]:.8f} "
      f"vs L-value {alpha_hc_exact:.8f} (err {abs(hc_corr[-1] - alpha_hc_exact):.2e})")


def ab2_cluster_sum(Rmax):
    """Direct real-space C6-symmetric neutral cluster sum for triangular AB_2 (+2, -1, -1) on Z[omega].
    Returns -E_cell (positive binding constant per formula unit)."""
    lim = int(math.ceil(Rmax / math.sqrt(3) * 1.3)) + 3
    m_arr = np.arange(-lim, lim + 1)
    mg, ng = np.meshgrid(m_arr, m_arr, indexing="ij")
    ru = mg + 2 * ng
    rv = -mg + ng
    r2 = ru * ru - ru * rv + rv * rv
    inside = (r2 > 0) & (r2 <= Rmax * Rmax)
    ru_in = ru[inside].astype(float)
    rv_in = rv[inside].astype(float)
    r_in = np.sqrt(r2[inside].astype(float))
    # Reference +2 ion at 0: 6 nearest -1 neighbours at distance 1, weighted -1/3 each -> 2 * (6 * 1/3) = +4.0
    # Wait: per formula unit (1 A^{2+} + 2 B^-), each B^- sees 3 A^{2+} neighbours at distance 1:
    # total interaction energy per cell = 1/2 sum_i q_i phi_i = (q_A^2 + 2 q_B^2)/2 * M_hc = 3 * M_hc!
    # Check: at R = 0, +2 interacts with 6 neighbours of charge -1/3 -> 2 * 6 * (1/3) / 1 = 4?
    # Wait: +2 at R receives (-2 * 2)/r from +2 at 0 and (+2 * 1/3)/|R + d_k| from 6 neighbours:
    # Since (1/2) * [ q_0 phi_0 + q_1 phi_1 + q_2 phi_2 ] = 3 M_hc,
    # Wait: in AB_2, 1/3 of B-sites belong to R! Each R has +2 at R and -1/3 at each of its 6 neighbours.
    # Summing over all R puts +2 on coset 0, (-1/3)*3 = -1 on coset 1, and (-1/3)*3 = -1 on coset 2!
    # Wait: the energy per cell of (q_0, q_1, q_2) = (2, -1, -1) is 3 * (-M_hc) = 3 * alpha_hc!
    # Let's sum phi(0) for the test cluster (+2 at R, -1/3 at 6 neighbours) multiplied by (1/2)*(q_0 = 2) = 1,
    # plus wait: B-sites see phi_B = -phi_A / 2? Let's check: phi_A = q_A S_0 + (q_B + q_C) S_1 = 2 S_0 - 2 S_1 = 2 M_hc!
    # phi_B = q_B S_0 + (q_A + q_C) S_1 = -S_0 + S_1 = -M_hc!
    # So E_cell = (1/2)(2 * phi_A - phi_B - phi_B) = (1/2)(4 M_hc + 2 M_hc) = 3 M_hc!
    # Thus -E_cell = (3/2) * (-phi_A), and -phi_A is 2 * alpha_hc! So -E_cell = 3 * alpha_hc!
    # Let's compute -phi_A directly from the neutral cluster around A_0 = 0 (multiplied by 3/2):
    phi_A_neg = 2.0  # R = 0: 6 neighbours of -1/3 at distance 1 -> +2.0 to (-phi_A)
    term = -2.0 / r_in
    for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)):
        nu, nv = ru_in + du, rv_in + dv
        term += (1.0 / 3.0) / np.sqrt(nu * nu - nu * nv + nv * nv)
    phi_A_neg += float(np.sum(term))
    # Notice for 6 unit vectors, 1/6 sum (d.Rhat)^2 = 1/2, and total weight of 6*(-1/3) = -2,
    # so Laplacian term is 2 * (1/4) / |R|^3 = 1/(2 |R|^3); tail for -phi_A is 2 pi / (3 sqrt 3 Rmax).
    tail_phi = 2.0 * math.pi / (3.0 * math.sqrt(3.0) * Rmax)
    return 1.5 * (phi_A_neg + tail_phi)


ab2_exact = 3.0 * alpha_hc_exact
ab2_val = ab2_cluster_sum(180)
check(abs(ab2_val - ab2_exact) < 2e-5,
      f"triangular AB_2 real-space C6 cluster (R = 180): {ab2_val:.8f} vs 3*alpha_hc = {ab2_exact:.8f} "
      f"(err {abs(ab2_val - ab2_exact):.2e})")

# ---------------------------------------------------------------------------------------------------
print("(3) bond-length vs. constant-density competition")
# At fixed bond length r_nn = 1:
for s in (mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.5"), mp.mpf("2.0")):
    asq = -M_sq(s)
    ahc = -M_hc(s)
    check(asq > ahc, f"fixed r_nn = 1, s = {float(s)}: alpha_sq = {float(asq):.8f} > alpha_hc = {float(ahc):.8f}")

# At fixed areal ion density rho_ion = 1 ion per unit area:
# Square NaCl has 1 ion per unit cell of area r_nn^2 = 1 -> r_nn,sq = 1.
# Honeycomb AB has 2 ions per unit cell of area (3 sqrt 3 / 2) r_nn^2 -> area per ion = (3 sqrt 3 / 4) r_nn^2 = 1
r_nn_hc_unit = mp.sqrt(4 / (3 * mp.sqrt(3)))
for s in (mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.5"), mp.mpf("2.0")):
    asq = -M_sq(s)
    ahc_unit = -M_hc(s) * (mp.mpf(3) * mp.sqrt(3) / 4) ** s
    check(ahc_unit > asq,
          f"unit ion density, s = {float(s)}: alpha_hc,unit = {float(ahc_unit):.8f} > alpha_sq = {float(asq):.8f}")

r_cross = float(-M_hc(mp.mpf("0.5")) / (-M_sq(mp.mpf("0.5"))))
check(abs(r_cross - 0.95461407) < 1e-7,
      f"s = 1/2 crossover bond-length ratio r_hc/r_sq = {r_cross:.8f}; unit-density ratio = {float(r_nn_hc_unit):.8f}")

# ---------------------------------------------------------------------------------------------------
print("(4) non-universality at D = -7 (p = 7)")
# O_-7 = Z[w], w = (1 + sqrt(-7))/2, N(a + b w) = a^2 + ab + 2 b^2.
# Ramified prime sqrt(-7) = -1 + 2w: 2w = 1 mod sqrt(-7) -> w = 4 mod 7, so a + bw -> (a + 4b) mod 7.
R7 = 120
S7 = [mp.mpf(0)] * 7
for a in range(-R7, R7 + 1):
    for b in range(-R7, R7 + 1):
        nrm = a * a + a * b + 2 * b * b
        if 1 <= nrm <= R7 * R7:
            c = (a + 4 * b) % 7
            S7[c] += mp.mpf(1) / (mp.mpf(nrm) ** 2)
# Inversion symmetry: S7[r] == S7[7 - r]
check(abs(S7[1] - S7[6]) < 1e-25 and abs(S7[2] - S7[5]) < 1e-25 and abs(S7[3] - S7[4]) < 1e-25,
      f"O_-7 mod sqrt(-7) at s = 2: S_+-1 = {float(S7[1]):.6f}, S_+-2 = {float(S7[2]):.6f}, S_+-3 = {float(S7[3]):.6f}")
check(S7[1] != S7[2] and S7[2] != S7[3] and S7[1] != S7[3],
      "three distinct nonzero coset pair sums for D = -7 (unlike D = -3)")
q_a = [0, 1, 0, 0, 0, 0, -1]
q_b = [1, -1, 0, 0, 0, 0, 0]
E_a = sum(q_a[i] * q_a[j] * S7[(i - j) % 7] for i in range(7) for j in range(7) if i != j) / 2
E_b = sum(q_b[i] * q_b[j] * S7[(i - j) % 7] for i in range(7) for j in range(7) if i != j) / 2
# Add self-coset sum S7[0] for (1/2) sum q_i^2 S7[0] = S7[0]
E_a += S7[0]
E_b += S7[0]
check(abs(E_a - E_b) > 0.1,
      f"D = -7 non-universality: two neutral vectors with sum q^2 = 2 give E = {float(E_a):.6f} vs {float(E_b):.6f}")

# ---------------------------------------------------------------------------------------------------
print("figures")
# Figure 1: ionic-convergence
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"width_ratios": [1.05, 1.0], "wspace": 0.34})

ax = axes[0]
ax.plot(sq_Ms, [abs(v - alpha_sq_exact) for v in sq_vals], "o-", color=BLUE, ms=5, label="square Evjen |α_M − α_sq|")
ax.plot(hc_Rs, [abs(v - alpha_hc_exact) for v in hc_raw], "s--", color=ORANGE, ms=5, label="honeycomb C₃ cluster (raw)")
ax.plot(hc_Rs, [abs(v - alpha_hc_exact) for v in hc_corr], "^-", color=AQUA, ms=5.5, label="honeycomb C₃ + tail")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("cluster radius / half-width")
ax.set_ylabel("absolute error vs L-value")
ax.set_title("Real-space Coulomb convergence (s = ½)", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="lower left", fontsize=8)

ax = axes[1]
omega = complex(-0.5, math.sqrt(3) / 2)
pts_by_c = {0: [], 1: [], 2: []}
for a in range(-4, 5):
    for b in range(-4, 5):
        z = a + b * omega
        if abs(z.real) <= 2.4 and abs(z.imag) <= 2.1:
            pts_by_c[(a + b) % 3].append((z.real, z.imag))
# Draw honeycomb bonds between coset 1 and coset 2 at distance 1
c1 = pts_by_c[1]
c2 = pts_by_c[2]
for x1, y1 in c1:
    for x2, y2 in c2:
        if abs((x1 - x2) ** 2 + (y1 - y2) ** 2 - 1.0) < 1e-6:
            ax.plot([x1, x2], [y1, y2], color=GRID, lw=1.2, zorder=1)
ax.scatter([p[0] for p in pts_by_c[0]], [p[1] for p in pts_by_c[0]], s=28, facecolor="white", edgecolor=INK_2,
           lw=1.1, label="coset 0 (empty)", zorder=3)
ax.scatter([p[0] for p in c1], [p[1] for p in c1], s=44, color=BLUE, label="coset 1 (+e)", zorder=4)
ax.scatter([p[0] for p in c2], [p[1] for p in c2], s=44, color=ORANGE, label="coset 2 (−e)", zorder=4)
ax.set_aspect("equal")
ax.set_xlim(-2.35, 2.35)
ax.set_ylim(-1.95, 1.95)
ax.set_xlabel("Re z")
ax.set_ylabel("Im z")
ax.set_title("Eisenstein cosets mod (1 − ω)", fontsize=9.5)
ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92, frameon=True, edgecolor=GRID)
save(fig, "ionic-convergence")

# Figure 2: ionic-comparison
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
ss = np.linspace(0.25, 2.0, 120)
a_sq_s = [float(-M_sq(mp.mpf(float(sv)))) for sv in ss]
a_hc_s = [float(-M_hc(mp.mpf(float(sv)))) for sv in ss]
a_hc_u = [float(-M_hc(mp.mpf(float(sv))) * (mp.mpf(3) * mp.sqrt(3) / 4) ** mp.mpf(float(sv))) for sv in ss]
ax.plot(ss, a_sq_s, color=BLUE, lw=2, label="square (r_nn = 1, ρ = 1)")
ax.plot(ss, a_hc_s, color=ORANGE, lw=2, ls="--", label="honeycomb (r_nn = 1)")
ax.plot(ss, a_hc_u, color=AQUA, lw=2, label="honeycomb (ρ = 1)")
ax.axvline(0.5, color=INK_2, lw=0.8, ls=":")
ax.axvline(1.0, color=INK_2, lw=0.8, ls=":")
ax.set_xlabel("exponent s in pair potential r^(−2s)")
ax.set_ylabel("binding energy −M(s)")
ax.set_title("Bond length vs. fixed density", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper left", fontsize=8)

ax = axes[1]
s_pole = np.concatenate([np.linspace(0.45, 0.96, 60), np.linspace(1.04, 1.55, 60)])
z_single = [float(Z_sq_unscaled(mp.mpf(float(sv)))) for sv in s_pole]
ax.plot(s_pole[:60], z_single[:60], color=INK_2, lw=1.5, ls="--", label="single-species Z(i, s)")
ax.plot(s_pole[60:], z_single[60:], color=INK_2, lw=1.5, ls="--")
s_cont = np.linspace(0.45, 1.55, 110)
m_sq_c = [float(-M_sq(mp.mpf(float(sv)))) for sv in s_cont]
m_hc_c = [float(-M_hc(mp.mpf(float(sv)))) for sv in s_cont]
ax.plot(s_cont, m_sq_c, color=BLUE, lw=2, label="neutral square −M_sq(s)")
ax.plot(s_cont, m_hc_c, color=ORANGE, lw=2, label="neutral honeycomb −M_hc(s)")
ax.plot([1.0], [float(-M_sq(1))], "o", color=BLUE, ms=5.5, mec="white", mew=1.1, zorder=5)
ax.plot([1.0], [float(-M_hc(1))], "o", color=ORANGE, ms=5.5, mec="white", mew=1.1, zorder=5)
ax.axvline(1.0, color=INK_2, lw=0.8, ls=":")
ax.set_ylim(-8.0, 12.0)
ax.set_xlabel("exponent s")
ax.set_ylabel("lattice sum")
ax.set_title("Cancellation of the s = 1 pole", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="lower right", fontsize=8)
save(fig, "ionic-comparison")
print("done")
