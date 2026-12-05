"""Note 18: degree-two Siegel theta series of Z[i], triangle areas, Hurwitz multipoles and Ramanujan's tau.

What it computes
  1. Enumerates all integer pairs (u, v) in Z[i]^2 with 1 <= |u|^2, |v|^2 <= 15 and checks the
     degree-two theta count r_2^(2)(T) for every positive semi-definite T = [[a, b], [b, c]] against
     Gauss's signed divisor count when det T = d^2 (0 when det T is not a square).
  2. Enumerates all GL_2(Z)-reduced positive definite binary forms (0 <= 2b <= a <= c, ac - b^2 = d^2)
     for 1 <= d <= 25, confirming sum r_2^(2)(T)/|Aut(T)| = sigma_1(d), alongside Dedekind psi(d) and
     Euler totient phi(d) Dirichlet identities.
  3. Evaluates Hurwitz's multipole tower G_{4k}(Z[i]) = sum' (a+bi)^{-4k} = ((2 varpi)^{4k}/(4k)!) E_k
     for k = 1, 2, 3, 4 to 30 digits, and verifies the 691 cancellation in 2 zeta(12) E_12(i) and
     Delta(i) = varpi^{12} / (64 pi^{12}).
  4. Computes tau(n) for n <= 250, confirms tau(n) == sigma_11(n) (mod 691), and checks the exact
     Dirichlet-series identity (sum tau(m)^2 m^{-s}) zeta(2s-22) = zeta(s-11) L(s, Sym^2 Delta).

What it shows
  Degree-two theta coefficients encode triangle areas sqrt(det T)/2 and reduce to divisor counts in Z[i];
  averaging over GL_2(Z) orbits turns the triangle zeta series into zeta(2s) zeta(2s-1); Hurwitz's
  multipoles at i cancel 691 from E_12(i); and Ramanujan's tau(n)^2 Dirichlet series ties Delta to zeta.
"""
import math

import matplotlib.pyplot as plt
from mpmath import mp
import numpy as np

from common import AQUA, BLUE, GRID, INK, INK_2, ORANGE, check, save

mp.dps = 40

# ---------------------------------------------------------------------------------------------------
print("(1) Degree-two Siegel theta of Z[i] vs. Gaussian divisors and simplex area")
MAX_N = 15
rmax = math.isqrt(MAX_N)
vecs_by_norm = {k: [] for k in range(1, MAX_N + 1)}
for x in range(-rmax, rmax + 1):
    for y in range(-rmax, rmax + 1):
        n2 = x * x + y * y
        if 1 <= n2 <= MAX_N:
            vecs_by_norm[n2].append((x, y))

emp_T = {}
for a in range(1, MAX_N + 1):
    for x1, y1 in vecs_by_norm[a]:
        for c in range(1, MAX_N + 1):
            for x2, y2 in vecs_by_norm[c]:
                b = x1 * x2 + y1 * y2
                key = (a, b, c)
                emp_T[key] = emp_T.get(key, 0) + 1

checked_T = 0
mismatches_T = 0
active_count = 0
for a in range(1, MAX_N + 1):
    for c in range(1, MAX_N + 1):
        bmax = math.isqrt(a * c)
        for b in range(-bmax, bmax + 1):
            det = a * c - b * b
            checked_T += 1
            emp = emp_T.get((a, b, c), 0)
            d = math.isqrt(det)
            if d * d != det:
                pred = 0
            else:
                ds = [0] if d == 0 else [d, -d]
                pred = 0
                for dd in ds:
                    for g1, g2 in vecs_by_norm[a]:
                        if (b * g1 + dd * g2) % a == 0 and (dd * g1 - b * g2) % a == 0:
                            pred += 1
            if emp != pred:
                mismatches_T += 1
            if emp > 0:
                active_count += 1

check(mismatches_T == 0 and checked_T > 3000,
      f"degree-two theta of Z[i] matches Gaussian divisor count for all {checked_T} PSD matrices (a,c <= {MAX_N}, {active_count} nonzero)")
check(emp_T.get((2, 1, 5), 0) == 8 and emp_T.get((3, 0, 3), 0) == 0,
      "at det T = 9 (triangle area 3/2): [[2,1],[1,5]] has r = 8 while [[3,0],[0,3]] is silent (r = 0)")

# ---------------------------------------------------------------------------------------------------
print("(2) Koecher-Maass triangle zeta, Dedekind psi and Euler totient")
def gl2_aut_order(a, b, c):
    B = math.isqrt(4 * c) + 3
    va, vc = [], []
    for x in range(-B, B + 1):
        for y in range(-B, B + 1):
            v = a * x * x + 2 * b * x * y + c * y * y
            if v == a:
                va.append((x, y))
            if v == c:
                vc.append((x, y))
    cnt = 0
    for p, r in va:
        for q, s in vc:
            if abs(p * s - q * r) == 1 and a * p * q + b * (p * s + q * r) + c * r * s == b:
                cnt += 1
    return cnt


def r2_pair_exact(a, b, c):
    """Exact Gaussian divisor count for ac - b^2 = d^2 >= 0."""
    det = a * c - b * b
    d = math.isqrt(det)
    if d * d != det:
        return 0
    rm = math.isqrt(a)
    gammas = [(x, y) for x in range(-rm, rm + 1) for y in range(-rm, rm + 1) if x * x + y * y == a]
    ds = [0] if d == 0 else [d, -d]
    return sum(
        1 for dd in ds for g1, g2 in gammas
        if (b * g1 + dd * g2) % a == 0 and (dd * g1 - b * g2) % a == 0
    )


def mobius(k):
    p, cnt, m = 2, 0, k
    while p * p <= m:
        if m % (p * p) == 0:
            return 0
        if m % p == 0:
            cnt += 1
            m //= p
        p += 1
    if m > 1:
        cnt += 1
    return -1 if cnt % 2 else 1


def sigma1(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def dedekind_psi(n):
    res, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            res = (res // p) * (p + 1)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        res = (res // m) * (m + 1)
    return res


def euler_phi(n):
    res, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            res = (res // p) * (p - 1)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        res = (res // m) * (m - 1)
    return res


ok_km = True
km_data = []
for d in range(1, 26):
    det = d * d
    amax = math.isqrt((4 * det) // 3) + 1
    acc = 0.0
    n_classes = 0
    for a in range(1, amax + 1):
        for b in range(0, a // 2 + 1):
            if (det + b * b) % a == 0:
                c = (det + b * b) // a
                if c >= a:
                    r = r2_pair_exact(a, b, c)
                    au = gl2_aut_order(a, b, c)
                    acc += r / au
                    n_classes += 1
    if abs(acc - sigma1(d)) > 1e-12:
        ok_km = False
    km_data.append((d, round(acc), n_classes))

check(ok_km, "Koecher-Maass orbit sum sum r(T)/|Aut(T)| = sigma_1(d) for all 1 <= d <= 25")

ok_psi = all(
    sum(mobius(k) * sigma1(n // (k * k)) for k in range(1, math.isqrt(n) + 1) if n % (k * k) == 0) == dedekind_psi(n)
    and sum(mobius(k) * (n // k) for k in range(1, n + 1) if n % k == 0) == euler_phi(n)
    for n in range(1, 250)
)
check(ok_psi, "Dedekind psi(n) = sum_{k^2|n} mu(k) sigma_1(n/k^2) and phi(n) = (mu * id)(n) for all n < 250")

N_DIR = 800
s_km = mp.mpf(2)
tail_sig = sum(mp.mpf(sigma1(d)) / (mp.mpf(d) ** (2 * s_km)) for d in range(1, N_DIR + 1))
tail_psi = sum(mp.mpf(dedekind_psi(d)) / (mp.mpf(d) ** (2 * s_km)) for d in range(1, N_DIR + 1))
tail_phi = sum(mp.mpf(euler_phi(d)) / (mp.mpf(d) ** (2 * s_km)) for d in range(1, N_DIR + 1))
check(abs(tail_sig - mp.zeta(4) * mp.zeta(3)) < mp.mpf("2e-6")
      and abs(tail_psi - mp.zeta(4) * mp.zeta(3) / mp.zeta(8)) < mp.mpf("2e-6")
      and abs(tail_phi - mp.zeta(3) / mp.zeta(4)) < mp.mpf("2e-6"),
      f"triangle zeta Dirichlet series converge to zeta(4)zeta(3) = {float(mp.zeta(4)*mp.zeta(3)):.6f}, "
      f"zeta(4)zeta(3)/zeta(8) = {float(mp.zeta(4)*mp.zeta(3)/mp.zeta(8)):.6f}, zeta(3)/zeta(4) = {float(mp.zeta(3)/mp.zeta(4)):.6f}")

# ---------------------------------------------------------------------------------------------------
print("(3) Hurwitz multipole tower on Z[i] and 691 cancellation with Delta(i)")
varpi = mp.gamma(mp.mpf(1) / 4) ** 2 / (2 * mp.sqrt(2 * mp.pi))
q_i = mp.exp(-2 * mp.pi)

hurwitz_cases = [
    (1, mp.mpf(-1) / 30, mp.mpf(1) / 10, "1/10"),
    (2, mp.mpf(-1) / 30, mp.mpf(3) / 10, "3/10"),
    (3, mp.mpf(-691) / 2730, mp.mpf(567) / 130, "567/130"),
    (4, mp.mpf(-3617) / 510, mp.mpf(43659) / 170, "43659/170"),
]

g4k_vals = []
for k, B4k, Ek, Elabel in hurwitz_cases:
    pow_deg = 4 * k
    e4k_i = 1 - (mp.mpf(2 * pow_deg) / B4k) * sum(
        sum(d ** (pow_deg - 1) for d in range(1, n + 1) if n % d == 0) * (q_i ** n)
        for n in range(1, 30)
    )
    G4k = 2 * mp.zeta(pow_deg) * e4k_i
    rhs = ((2 * varpi) ** pow_deg / mp.factorial(pow_deg)) * Ek
    g4k_vals.append((pow_deg, float(G4k), Elabel))
    check(abs(G4k - rhs) < mp.mpf("1e-28"),
          f"G_{pow_deg}(Z[i]) = ((2 varpi)^{pow_deg} / {pow_deg}!) * ({Elabel}) = {float(G4k):.12f}")

# Delta(i) = (E_4(i)^3 - E_6(i)^2)/1728 = E_4(i)^3 / 1728 = varpi^12 / (64 pi^12)
e4_i = 1 + 240 * sum(sum(d ** 3 for d in range(1, n + 1) if n % d == 0) * (q_i ** n) for n in range(1, 30))
delta_i = q_i * mp.fprod((1 - q_i ** m) ** 24 for m in range(1, 30))
check(abs(delta_i - (varpi ** 12) / (64 * (mp.pi ** 12))) < mp.mpf("1e-30")
      and abs(e4_i - 3 * (varpi / mp.pi) ** 4) < mp.mpf("1e-30"),
      f"Delta(i) = E_4(i)^3 / 1728 = varpi^12 / (64 pi^12) = {mp.nstr(delta_i, 12)} (691 cancels in G_12 = 2 varpi^12 / 53625)")

# ---------------------------------------------------------------------------------------------------
print("(4) Ramanujan tau(n), mod 691 congruence, and tau(n)^2 Rankin-Selberg identity")
NTAU = 250
coeffs_d = [1] + [0] * NTAU
for m in range(1, NTAU + 1):
    for _ in range(24):
        for j in range(NTAU, m - 1, -1):
            coeffs_d[j] -= coeffs_d[j - m]
tau = [0] + coeffs_d[:NTAU]


def sigma11(n):
    return sum(d ** 11 for d in range(1, n + 1) if n % d == 0)


check(all(tau[n] % 691 == sigma11(n) % 691 for n in range(1, NTAU + 1)),
      f"tau(n) == sigma_11(n) (mod 691) for all 1 <= n <= {NTAU}")

# Check Dirichlet series multiplication identity:
# (sum_{m>=1} tau(m)^2 m^{-s}) * zeta(2s - 22) == sum_n c_rhs(n) n^{-s}
# where L(s, Sym^2 Delta) * zeta(s - 11) has local inverse factor at prime p:
# (1 - p^{11} X) * (1 - (tau(p)^2 - 2 p^{11}) X + p^{22} X^2)
lhs_dir = [0] * (NTAU + 1)
for m in range(1, NTAU + 1):
    val = tau[m] * tau[m]
    for k in range(1, math.isqrt(NTAU // m) + 1):
        idx = m * k * k
        if idx <= NTAU:
            lhs_dir[idx] += val * (k ** 22)

# Multiply inverse Euler factors across primes p <= NTAU to build
# zeta(s - 11)^2 * L(s, Sym^2 Delta) = (sum tau(m)^2 m^{-s}) * zeta(2s - 22)
# Local inverse at p: (1 - p^{11} X)^2 (1 - A1 X + p^{22} X^2) = 1 - B1 X + B2 X^2 - B3 X^3 + B4 X^4
rhs_dir = [0] * (NTAU + 1)
rhs_dir[1] = 1
primes_tau = [p for p in range(2, NTAU + 1) if all(p % d for d in range(2, math.isqrt(p) + 1))]
for p in primes_tau:
    w = p ** 11
    A1 = tau[p] ** 2 - 2 * w
    # (1 - 2wX + w^2 X^2)(1 - A1 X + w^2 X^2)
    B1 = 2 * w + A1
    B2 = 2 * w * w + 2 * w * A1
    B3 = 2 * (w ** 3) + (w ** 2) * A1
    B4 = w ** 4
    bp = [1]
    pk = p
    while pk <= NTAU:
        r = len(bp)
        nxt = B1 * bp[r - 1]
        if r >= 2:
            nxt -= B2 * bp[r - 2]
        if r >= 3:
            nxt += B3 * bp[r - 3]
        if r >= 4:
            nxt -= B4 * bp[r - 4]
        bp.append(nxt)
        pk *= p
    new_rhs = rhs_dir[:]
    pk = p
    for r in range(1, len(bp)):
        coef = bp[r]
        for m in range(1, NTAU // pk + 1):
            if rhs_dir[m]:
                new_rhs[m * pk] += rhs_dir[m] * coef
        pk *= p
    rhs_dir = new_rhs

check(all(lhs_dir[n] == rhs_dir[n] for n in range(1, NTAU + 1)),
      f"(sum tau(m)^2 m^-s) zeta(2s-22) = zeta(s-11)^2 L(s, Sym^2 Delta) identically for all 1 <= n <= {NTAU}")

# Boson-fermion q-reciprocity (q/Delta = sum p_24(k) q^k vs Delta/q = sum tau(k+1) q^k)
# and Dyson's (1972) 5-fermion Vandermonde lattice formula for tau(n)
NPART = 60
p24 = [1] + [0] * NPART
for m in range(1, NPART + 1):
    for _ in range(24):
        for j in range(m, NPART + 1):
            p24[j] += p24[j - m]

ok_recip = (
    p24[1] == 24 and p24[2] == 324 and p24[3] == 3200
    and all(p24[k] > 0 for k in range(NPART + 1))
    and all(
        sum(p24[j] * tau[k + 1 - j] for j in range(k + 1)) == (1 if k == 0 else 0)
        for k in range(NPART + 1)
    )
)
check(ok_recip, f"24-boson partition p_24(k) > 0 and exact Cauchy reciprocity sum p_24(j) tau(k+1-j) = delta_{{k,0}} for k <= {NPART}")


def tau_dyson(n):
    lim = math.isqrt(10 * n) + 5
    xs = [[v for v in range(-lim, lim + 1) if (v - idx) % 5 == 0 and v * v <= 10 * n] for idx in (1, 2, 3, 4, 0)]
    total = 0
    for x1 in xs[0]:
        s1 = x1 * x1
        for x2 in xs[1]:
            s2 = s1 + x2 * x2
            if s2 > 10 * n:
                continue
            for x3 in xs[2]:
                s3 = s2 + x3 * x3
                if s3 > 10 * n:
                    continue
                for x4 in xs[3]:
                    x5 = -(x1 + x2 + x3 + x4)
                    if x5 % 5 == 0 and s3 + x4 * x4 + x5 * x5 == 10 * n:
                        tup = (x1, x2, x3, x4, x5)
                        vand = 1
                        for i in range(5):
                            for j in range(i + 1, 5):
                                vand *= (tup[i] - tup[j])
                        total += vand
    assert total % 288 == 0
    return total // 288


ok_dyson = all(tau_dyson(n) == tau[n] for n in range(1, 31))
check(ok_dyson, "Dyson A_4 Vandermonde sum (1/288) sum prod_{i<j}(x_i - x_j) == tau(n) for all 1 <= n <= 30")

# ---------------------------------------------------------------------------------------------------
print("figures")
# Figure 1: siegel-triangles
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
ds_plot = [row[0] for row in km_data]
sig_plot = [row[1] for row in km_data]
cls_plot = [row[2] for row in km_data]
ax.plot(ds_plot, sig_plot, "o-", color=BLUE, ms=4.5, lw=1.4, label="Σ r^(2)(T)/|Aut(T)| = σ₁(d)")
ax.plot(ds_plot, cls_plot, "s--", color=ORANGE, ms=4.0, lw=1.1, label="GL₂(ℤ)-reduced classes at det = d²")
ax.set_xlabel("d  (triangle area = d/2)")
ax.set_ylabel("count")
ax.set_title("Koecher–Maass orbit sum over ℤ[i] triangles", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper left", fontsize=8)

ax = axes[1]
ns_sub = np.arange(1, 41)
phi_vals = [euler_phi(int(n)) for n in ns_sub]
sig_vals = [sigma1(int(n)) for n in ns_sub]
psi_vals = [dedekind_psi(int(n)) for n in ns_sub]
ax.plot(ns_sub, sig_vals, "o", color=BLUE, ms=3.8, label="all sublattices σ₁(d)")
ax.plot(ns_sub, psi_vals, "s", color=AQUA, ms=3.5, label="cyclic sublattices ψ_Ded(d)")
ax.plot(ns_sub, phi_vals, "^", color=ORANGE, ms=3.8, label="primitive angles φ(d)")
ax.set_xlabel("index d")
ax.set_ylabel("arithmetic function")
ax.set_title("Sublattice counts σ₁, Dedekind ψ, Euler φ", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper left", fontsize=8)
save(fig, "siegel-triangles")

# Figure 2: ramanujan-rankin
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
ks_hur = [r[0] for r in g4k_vals]
vals_hur = [r[1] for r in g4k_vals]
labs_hur = [r[2] for r in g4k_vals]
ax.bar(ks_hur, vals_hur, width=2.2, color=BLUE, edgecolor=INK, lw=0.8)
for kdeg, vhur, lab in g4k_vals:
    ax.text(kdeg, vhur + 0.12, f"E_{kdeg//4}={lab}", ha="center", va="bottom", fontsize=7.8, color=INK)
ax.set_xticks(ks_hur)
ax.set_xticklabels([f"G_{k}" for k in ks_hur])
ax.set_ylim(0, 5.0)
ax.set_ylabel("lattice sum G_{4k}(ℤ[i])")
ax.set_title("Hurwitz multipole tower → (2ϖ)^{4k} E_k / (4k)!", fontsize=9.5)
ax.grid(axis="y", color=GRID, lw=0.6)

ax = axes[1]
ps_t = [p for p in primes_tau if p <= 241]
norm_tau = [tau[p] / (2.0 * (p ** 5.5)) for p in ps_t]
ax.stem(ps_t, norm_tau, linefmt="C0-", markerfmt="o", basefmt="k-")
ax.axhline(1.0, color=ORANGE, ls="--", lw=1.0, label="Ramanujan bound ±2p^{11/2}")
ax.axhline(-1.0, color=ORANGE, ls="--", lw=1.0)
ax.set_ylim(-1.25, 1.25)
ax.set_xlabel("prime p ≤ 241")
ax.set_ylabel("τ(p) / (2 p^{11/2})")
ax.set_title("Normalised Hecke eigenvalues of Δ (τ)", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="lower right", fontsize=7.5)
save(fig, "ramanujan-rankin")
print("done")
