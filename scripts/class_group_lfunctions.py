"""Note 16: class groups, off-line zeros and the weight-one Artin L-function at discriminant -23.

What it computes
  (1) D = -20 (class number 2): exact representation counts of Q_0(x, y) = x^2 + 5y^2 and
      Q_1(x, y) = 2x^2 + 2xy + 3y^2 up to n = 1000 matching r_0 + r_1 = 2(1 * chi_-20) and
      r_0 - r_1 = 2(chi_-4 * chi_5); Epstein zeta identities Z_{Q_0}(s) = zeta(s)L(s, chi_-20) +
      L(s, chi_-4)L(s, chi_5) and Z_{Q_1}(s) = zeta(s)L(s, chi_-20) - L(s, chi_-4)L(s, chi_5) at
      s = 2, 3 via Ewald splitting; and pole cancellation at s = 1 giving pi log(phi) / sqrt(5).
  (2) Symmetry is not critical-line stability (Davenport-Heilbronn): functional equation
      Lambda(s) = (sqrt(5)/pi)^s Gamma(s) Z_{Q_0}(s) = Lambda(1 - s); critical-line zero count
      N_0(60) vs. total rectangle zero count N(60) via argument variation; and certified off-line
      zero pair s_1 = 0.9329696975 + 15.6682495313i (winding number 1, |Z| < 1e-22) alongside
      1 - conj(s_1) = 0.0670303025 + 15.6682495313i.
  (3) D = -23 (class number 3): exact counts of R_0(x, y) = x^2 + xy + 6y^2 and R_1(x, y) =
      2x^2 + xy + 3y^2 up to n = 1000 matching r_0 + 2r_1 = 2(1 * chi_-23) and r_0 - r_1 =
      2 a_n(eta(z) eta(23z)); agreement of a_p with Frobenius traces tr rho(Frob_p) of
      x^3 - x - 1 mod p for all primes p < 1000 (p != 23); Ewald identity at s = 2; and
      Stark/Kronecker value L(1, eta(z)eta(23z)) = (2 pi / sqrt(23)) log(eps_23) where eps_23 is
      the real root of x^3 - x - 1 = 0.

What it shows
  Beyond class number one, a single lattice Epstein zeta function splits into a linear combination
  of Euler products. At D = -20, two Dirichlet L-function products with the identical functional
  equation interfere to produce zeros off the critical line (Davenport-Heilbronn). At D = -23,
  the class-character difference produces a non-abelian weight-1 Artin L-function of Gal(K/Q) = S_3.

Scope
  Binary quadratic forms of discriminants -20 and -23, their Epstein zeta functions and Artin/Hecke
  L-functions; no claim is made beyond classical analytic number theory.
"""
import math

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from common import AQUA, BLUE, GRID, INK, INK_2, ORANGE, check, save
from lfunctions import hurwitz_zeta

mp.mp.dps = 30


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
    """Dirichlet L(s, chi_D) via Hurwitz zeta (or digamma at s = 1 for D != 1)."""
    if D == 1:
        return mp.zeta(s)
    q = abs(D)
    if s == 1:
        return -sum(kronecker_symbol(D, a) * mp.digamma(mp.mpf(a) / q)
                    for a in range(1, q + 1) if kronecker_symbol(D, a)) / q
    s = mp.mpc(s)
    total = mp.mpc(0)
    for a in range(1, q + 1):
        c = kronecker_symbol(D, a)
        if c:
            total += c * mp.zeta(s, mp.mpf(a) / q)
    return total * (mp.mpf(q) ** (-s))


def epstein_2d(z, s, R2=26.0):
    """Epstein zeta Z(z, s) for unit-area lattice Z + Z z via Ewald splitting."""
    s = mp.mpc(s)
    x, y = mp.re(z), mp.im(z)
    mmax = int(math.ceil(math.sqrt(float(R2 / y)))) + 2
    acc = -1 / s - 1 / (1 - s)
    for m in range(-mmax, mmax + 1):
        rem = float(R2 * y - (m * y) ** 2)
        if rem < -1e-12:
            continue
        span = math.sqrt(max(0.0, rem))
        center = -float(m * x)
        for n in range(int(math.floor(center - span)) - 1, int(math.ceil(center + span)) + 2):
            if m == 0 and n == 0:
                continue
            q = ((m * x + n) ** 2 + (m * y) ** 2) / y
            if q <= R2:
                c = mp.pi * q
                acc += mp.gammainc(s, c) * (c ** (-s)) + mp.gammainc(1 - s, c) * (c ** (s - 1))
    return ((mp.pi ** s) / mp.gamma(s)) * acc


def eta_abs_sq(z):
    q = mp.exp(2j * mp.pi * z)
    prod = mp.mpc(1)
    k = 1
    while abs(q ** k) > mp.mpf("1e-35"):
        prod *= 1 - q ** k
        k += 1
    return ((abs(q) ** (mp.mpf(1) / 24)) * abs(prod)) ** 2


# ---------------------------------------------------------------------------------------------------
print("(1) D = -20 (class number 2): genus splitting and Epstein zeta")
N = 1000
r_q0 = [0] * (N + 1)
r_q1 = [0] * (N + 1)
rmax = math.isqrt(N) + 2
for x in range(-rmax, rmax + 1):
    for y in range(-rmax, rmax + 1):
        n0 = x * x + 5 * y * y
        n1 = 2 * x * x + 2 * x * y + 3 * y * y
        if 1 <= n0 <= N:
            r_q0[n0] += 1
        if 1 <= n1 <= N:
            r_q1[n1] += 1

ok_20 = True
for n in range(1, N + 1):
    divs = [d for d in range(1, n + 1) if n % d == 0]
    s_sum = 2 * sum(kronecker_symbol(-20, d) for d in divs)
    s_diff = 2 * sum(kronecker_symbol(-4, d) * kronecker_symbol(5, n // d) for d in divs)
    if r_q0[n] + r_q1[n] != s_sum or r_q0[n] - r_q1[n] != s_diff:
        ok_20 = False
        break
check(ok_20, f"D = -20: r_Q0 + r_Q1 = 2(1 * chi_-20) and r_Q0 - r_Q1 = 2(chi_-4 * chi_5) for all n <= {N}")

z_q0 = mp.mpc(0, mp.sqrt(5))
z_q1 = mp.mpc(0.5, mp.sqrt(5) / 2)
for s in (mp.mpf(2), mp.mpf(3)):
    Z0_ew = (mp.mpf(5) ** (-s / 2)) * epstein_2d(z_q0, s)
    Z1_ew = (mp.mpf(5) ** (-s / 2)) * epstein_2d(z_q1, s)
    t1 = mp.zeta(s) * L_dirichlet(-20, s)
    t2 = L_dirichlet(-4, s) * L_dirichlet(5, s)
    check(abs(Z0_ew - (t1 + t2)) < mp.mpf("1e-22") and abs(Z1_ew - (t1 - t2)) < mp.mpf("1e-22"),
          f"D = -20 at s = {int(s)}: Z_Q0 = {float(mp.re(Z0_ew)):.10f}, Z_Q1 = {float(mp.re(Z1_ew)):.10f} match L-product sums")

eps = mp.mpf("1e-8")
diff_s1 = ((mp.mpf(5) ** (-(1 + eps) / 2)) * epstein_2d(z_q0, 1 + eps)
           - (mp.mpf(5) ** (-(1 + eps) / 2)) * epstein_2d(z_q1, 1 + eps))
phi = (1 + mp.sqrt(5)) / 2
diff_exact = 2 * L_dirichlet(-4, 1) * L_dirichlet(5, 1)
check(abs(diff_exact - mp.pi * mp.log(phi) / mp.sqrt(5)) < mp.mpf("1e-25")
      and abs(diff_s1 - diff_exact) < mp.mpf("1e-7"),
      f"D = -20 pole cancellation at s = 1: Z_Q0 - Z_Q1 -> pi log(phi) / sqrt(5) = {float(mp.re(diff_exact)):.10f}")

# ---------------------------------------------------------------------------------------------------
print("(2) Davenport-Heilbronn off-line zeros of Z_{x^2+5y^2}(s)")


def Z_Q0_analytic(s):
    s = mp.mpc(s)
    return mp.zeta(s) * L_dirichlet(-20, s) + L_dirichlet(-4, s) * L_dirichlet(5, s)


def Lambda_Q0(s):
    s = mp.mpc(s)
    return ((mp.sqrt(5) / mp.pi) ** s) * mp.gamma(s) * Z_Q0_analytic(s)


fe_20 = max(abs(Lambda_Q0(s) - Lambda_Q0(1 - s)) / abs(Lambda_Q0(s))
            for s in (mp.mpc("0.3", "2.1"), mp.mpc("0.8", "15.0"), mp.mpf("2.3")))
check(fe_20 < mp.mpf("1e-25"), f"D = -20: Lambda_Q0(s) = Lambda_Q0(1 - s) (rel err {mp.nstr(fe_20, 3)})")


def eval_dir_vec(D, s_arr, terms=200):
    if D == 1:
        return hurwitz_zeta(s_arr, 1.0, terms)
    q = abs(D)
    tot = np.zeros_like(s_arr, dtype=complex)
    for a in range(1, q + 1):
        c = kronecker_symbol(D, a)
        if c:
            tot += c * hurwitz_zeta(s_arr, a / q, terms)
    return (q ** (-s_arr)) * tot


def eval_ZQ0_vec(s_arr, terms=200):
    return eval_dir_vec(1, s_arr, terms) * eval_dir_vec(-20, s_arr, terms) + \
           eval_dir_vec(-4, s_arr, terms) * eval_dir_vec(5, s_arr, terms)


# Critical-line zeros in 0 < t <= 60
t_line = np.linspace(0.5, 60.0, 1200)
s_line = 0.5 + 1j * t_line
z_line_vals = eval_ZQ0_vec(s_line, terms=150)
gamma_phase = np.array([float(mp.arg(((mp.sqrt(5) / mp.pi) ** (0.5 + 1j * float(t))) * mp.gamma(0.5 + 1j * float(t))))
                        for t in t_line])
hardy_20 = (np.exp(1j * gamma_phase) * z_line_vals).real
crit_zeros_t = []
for k in range(len(t_line) - 1):
    if hardy_20[k] * hardy_20[k + 1] < 0:
        rt = mp.findroot(lambda u: mp.re(Lambda_Q0(0.5 + 1j * u)),
                         (mp.mpf(float(t_line[k])), mp.mpf(float(t_line[k + 1]))), solver="anderson")
        crit_zeros_t.append(float(rt))

# Total zero count inside rectangle [-0.2, 1.2] x [0.5, 60.0] by argument principle
# Note Z_Q0(s) has no zeros on the boundary (pole is at s = 1 + 0i, below t = 0.5)
top_x = np.linspace(1.2, -0.2, 160, endpoint=False) + 1j * 60.0
left_y = -0.2 + 1j * np.linspace(60.0, 0.5, 1600, endpoint=False)
bot_x = np.linspace(-0.2, 1.2, 160, endpoint=False) + 1j * 0.5
right_y = 1.2 + 1j * np.linspace(0.5, 60.0, 1600, endpoint=False)
rect_pts = np.concatenate([right_y, top_x, left_y, bot_x, [right_y[0]]])
rect_vals = eval_ZQ0_vec(rect_pts, terms=200)
winding_rect = float(np.sum(np.angle(rect_vals[1:] / rect_vals[:-1])) / (2 * math.pi))
total_zeros = int(round(winding_rect))
check(abs(winding_rect - total_zeros) < 1e-3 and total_zeros > len(crit_zeros_t)
      and (total_zeros - len(crit_zeros_t)) % 2 == 0,
      f"rectangle 0.5 <= Im s <= 60: total zeros N = {total_zeros} > critical-line zeros N_0 = {len(crit_zeros_t)} "
      f"({total_zeros - len(crit_zeros_t)} off-line zeros)")

# Refine and certify the lowest off-line zero pair s_1 and 1 - conj(s_1)
s1_off = mp.findroot(Z_Q0_analytic, mp.mpc("0.93", "15.67"))
s1_sym = 1 - mp.conj(s1_off)
th_circ = np.linspace(0.0, 2 * math.pi, 181)
circ_pts = complex(s1_off) + 0.02 * np.exp(1j * th_circ)
circ_vals = eval_ZQ0_vec(circ_pts, terms=180)
wind_s1 = float(np.sum(np.angle(circ_vals[1:] / circ_vals[:-1])) / (2 * math.pi))
check(abs(Z_Q0_analytic(s1_off)) < mp.mpf("1e-24") and abs(Z_Q0_analytic(s1_sym)) < mp.mpf("1e-24")
      and abs(wind_s1 - 1.0) < 1e-3 and abs(mp.re(s1_off) - 0.5) > 0.4,
      f"certified off-line zero pair: s_1 = {float(mp.re(s1_off)):.10f} + {float(mp.im(s1_off)):.10f}i "
      f"(winding {wind_s1:.4f}) & 1 - conj(s_1) = {float(mp.re(s1_sym)):.10f} + {float(mp.im(s1_sym)):.10f}i")

# ---------------------------------------------------------------------------------------------------
print("(3) D = -23 (class number 3): S_3 Artin L-function and eta(z) eta(23z)")
r_23_0 = [0] * (N + 1)
r_23_1 = [0] * (N + 1)
r23_max = math.isqrt(N) + 3
for x in range(-r23_max, r23_max + 1):
    for y in range(-r23_max, r23_max + 1):
        n0 = x * x + x * y + 6 * y * y
        n1 = 2 * x * x + x * y + 3 * y * y
        if 1 <= n0 <= N:
            r_23_0[n0] += 1
        if 1 <= n1 <= N:
            r_23_1[n1] += 1

c23 = [0] * (N + 1)
c23[0] = 1
for k in range(1, N + 1):
    for j in range(N, k - 1, -1):
        c23[j] -= c23[j - k]
    if 23 * k <= N:
        for j in range(N, 23 * k - 1, -1):
            c23[j] -= c23[j - 23 * k]
a23 = [0] + c23[:N]

ok_23 = True
for n in range(1, N + 1):
    divs = [d for d in range(1, n + 1) if n % d == 0]
    if r_23_0[n] + 2 * r_23_1[n] != 2 * sum(kronecker_symbol(-23, d) for d in divs):
        ok_23 = False
    if r_23_0[n] - r_23_1[n] != 2 * a23[n]:
        ok_23 = False
check(ok_23, f"D = -23: r_R0 + 2 r_R1 = 2(1 * chi_-23) and r_R0 - r_R1 = 2 a_n(eta(z) eta(23z)) for all n <= {N}")

primes_23 = [p for p in range(2, N) if p != 23 and all(p % d for d in range(2, math.isqrt(p) + 1))]
trace_map = {3: 2, 1: 0, 0: -1}
counts_s3 = {2: 0, 0: 0, -1: 0}
ok_frob = True
for p in primes_23:
    roots = sum(1 for x in range(p) if (x * x * x - x - 1) % p == 0)
    if a23[p] != trace_map[roots]:
        ok_frob = False
        break
    counts_s3[a23[p]] += 1
    if p * p <= N and a23[p * p] != a23[p] ** 2 - kronecker_symbol(-23, p):
        ok_frob = False
        break
check(ok_frob, f"tr rho(Frob_p) of x^3 - x - 1 equals a_p(eta(z)eta(23z)) for all {len(primes_23)} primes p < {N}, p != 23")


def L_eta23(s):
    s = mp.mpc(s)
    C = 2 * mp.pi / mp.sqrt(23)
    lam = sum(a23[n] * (mp.gammainc(s, C * n) * ((C * n) ** (-s)) + mp.gammainc(1 - s, C * n) * ((C * n) ** (s - 1)))
              for n in range(1, 500) if a23[n])
    return lam / (((mp.sqrt(23) / (2 * mp.pi)) ** s) * mp.gamma(s))


z_23_0 = mp.mpc(0.5, mp.sqrt(23) / 2)
z_23_1 = mp.mpc(0.25, mp.sqrt(23) / 4)
diff_23_s2 = (mp.mpf(4) / 23) * (epstein_2d(z_23_0, 2) - epstein_2d(z_23_1, 2))
L2_23 = L_eta23(2)
check(abs(diff_23_s2 - 2 * L2_23) < mp.mpf("1e-22"),
      f"D = -23 at s = 2: Z_R0(2) - Z_R1(2) = 2 L(2, eta(z)eta(23z)) = {float(mp.re(2 * L2_23)):.12f}")

eps23 = mp.findroot(lambda x: x ** 3 - x - 1, mp.mpf("1.32"))
L1_23 = L_eta23(1)
L1_stark = (2 * mp.pi / mp.sqrt(23)) * mp.log(eps23)
kl_23 = (4 * mp.pi / mp.sqrt(23)) * mp.log(mp.sqrt(mp.im(z_23_1) / mp.im(z_23_0)) * eta_abs_sq(z_23_1) / eta_abs_sq(z_23_0))
check(abs(L1_23 - L1_stark) < mp.mpf("1e-24") and abs(kl_23 - 2 * L1_23) < mp.mpf("1e-24"),
      f"D = -23 Stark/Kronecker value at s = 1: L(1, eta*eta_23) = (2 pi / sqrt 23) log(eps_23) = {float(mp.re(L1_23)):.12f}")

# ---------------------------------------------------------------------------------------------------
print("figures")
# Figure 1: classgroup-zeros
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.34})

ax = axes[0]
ax.plot(t_line, hardy_20, color=BLUE, lw=1.4, label="Re(e^{iϑ(t)} Z_{Q₀}(½ + it))")
ax.axhline(0.0, color=INK_2, lw=0.8)
ax.plot(crit_zeros_t, [0.0] * len(crit_zeros_t), "o", color=BLUE, ms=4, zorder=4, label=f"on-line ({len(crit_zeros_t)})")
ax.plot([float(mp.im(s1_off))], [0.0], "s", color=ORANGE, ms=6.5, mec="white", mew=1.1, zorder=5,
        label=f"off-line pair at t = {float(mp.im(s1_off)):.2f}")
ax.set_xlim(0.5, 60.0)
ax.set_xlabel("t")
ax.set_ylabel("rotated Z_{Q₀}(½ + it)")
ax.set_title("D = −20 critical-line zeros vs. off-line pair", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper left", fontsize=7.5)

ax = axes[1]
sg_m = np.linspace(0.0, 1.05, 85)
tg_m = np.linspace(13.5, 17.8, 85)
Sm, Tm = np.meshgrid(sg_m, tg_m)
Zm = np.log10(np.abs(eval_ZQ0_vec((Sm + 1j * Tm).ravel(), terms=150)).reshape(Sm.shape) + 1e-12)
cs = ax.contourf(Sm, Tm, Zm, levels=np.linspace(-2.4, 0.8, 17), cmap="Blues_r", extend="both")
ax.axvline(0.5, color=INK, lw=1.0, ls="--")
ax.plot([float(mp.re(s1_off)), float(mp.re(s1_sym))], [float(mp.im(s1_off)), float(mp.im(s1_sym))],
        "s", color=ORANGE, ms=6.5, mec="white", mew=1.1, zorder=5)
ax.annotate("s₁", (float(mp.re(s1_off)), float(mp.im(s1_off))), textcoords="offset points", xytext=(-12, 5),
            fontsize=8.5, color=INK)
ax.annotate("1−s̄₁", (float(mp.re(s1_sym)), float(mp.im(s1_sym))), textcoords="offset points", xytext=(6, 5),
            fontsize=8.5, color=INK)
ax.set_xlabel("Re s")
ax.set_ylabel("Im s")
ax.set_title("log₁₀ |Z_{Q₀}(s)| off-line zero pair", fontsize=9.5)
cb = fig.colorbar(cs, ax=ax, shrink=0.85, pad=0.02)
cb.ax.set_title("log₁₀|Z|", fontsize=8)
save(fig, "classgroup-zeros")

# Figure 2: classgroup-artin
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
ps_small = [p for p in range(2, 160) if p not in (2, 5) and all(p % d for d in range(2, math.isqrt(p) + 1))]
p_q0 = [p for p in ps_small if r_q0[p] > 0]
p_q1 = [p for p in ps_small if r_q1[p] > 0]
ax.plot(p_q0, [p % 20 for p in p_q0], "o", color=BLUE, ms=5.5, label="x² + 5y² ({1, 9} mod 20)")
ax.plot(p_q1, [p % 20 for p in p_q1], "s", color=ORANGE, ms=5.5, label="2x² + 2xy + 3y² ({3, 7} mod 20)")
ax.set_yticks([1, 3, 7, 9, 11, 13, 17, 19])
ax.set_xlabel("prime p < 160")
ax.set_ylabel("p mod 20")
ax.set_title("Genus separation at D = −20", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="upper right", fontsize=8)

ax = axes[1]
tot_p = len(primes_23)
obs_f = [counts_s3[2] / tot_p, counts_s3[0] / tot_p, counts_s3[-1] / tot_p]
cheb_f = [1.0 / 6, 1.0 / 2, 1.0 / 3]
xs_bar = np.arange(3)
ax.bar(xs_bar - 0.16, obs_f, width=0.32, color=BLUE, label=f"observed (p < {N})")
ax.bar(xs_bar + 0.16, cheb_f, width=0.32, color=AQUA, label="Chebotarev (1/6, 1/2, 1/3)")
ax.set_xticks(xs_bar)
ax.set_xticklabels(["a_p = 2\n(3 roots)", "a_p = 0\n(1 root)", "a_p = −1\n(0 roots)"], fontsize=8.5)
ax.set_ylabel("fraction of primes")
ax.set_title("Frobenius classes of η(z)η(23z)", fontsize=9.5)
ax.grid(axis="y", color=GRID, lw=0.6)
ax.legend(loc="upper left", fontsize=8)
save(fig, "classgroup-artin")
print("done")
