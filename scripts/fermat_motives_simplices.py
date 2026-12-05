"""Note 19: Fermat hypersurfaces from the cubic (Note 06) to the quartic, Pham's simplices and lattice gluing.

What it computes
  1. Constructs Pham's simplicial join complex K_{4,3} = mu_4 * mu_4 * mu_4 (12 vertices, 48 edges,
     64 triangles) explicitly, verifies exact boundary matrices d1 * d2 = 0, and checks
     rank(d1) = 11, rank(d2) = 37, hence dim H_2 = 64 - 37 = 27 = (4 - 1)^3.
  2. Constructs all 48 projective lines over Q(zeta_8) on the Fermat quartic K3 surface X : sum x_i^4 = 0,
     builds the exact 48 x 48 intersection form G, verifies rank(G) = 20, Lorentzian signature (1, 19),
     and exact discriminant det(NS(X)) = -64 (gluing NS + T inside the rank-22 K3 lattice H^2).
  3. Counts projective F_p-points on X for all 45 odd primes p < 200 and matches
     #X(F_p) = 1 + p^2 + (5 + 3 chi_{-4}(p) + 6(chi_8(p) + chi_{-8}(p))) p + a_p(eta(4z)^6)
     identically, alongside Hodge character weight counts (1, 19, 1) and (21, 141, 21).

What it shows
  Stepping from the Fermat cubic curve (d = 3, Note 06, eta(3z)^2 eta(9z)^2) to the Fermat quartic
  K3 surface (d = 4) binds Pham's 2-simplices, Nikulin lattice gluing along (Z/8)^2, and the CM
  newform eta(4z)^6 of Note 17 into one Hasse-Weil L-function.
"""
import cmath
from itertools import product
import math

import matplotlib.pyplot as plt
from mpmath import mp
import numpy as np

from common import AQUA, BLUE, GRID, INK, INK_2, ORANGE, check, save

mp.dps = 30

# ---------------------------------------------------------------------------------------------------
print("(1) Pham's simplicial join complex K_{4,3} = mu_4 * mu_4 * mu_4")
verts = [(c, r) for c in range(3) for r in range(4)]  # 12 vertices
v_idx = {v: i for i, v in enumerate(verts)}

edges = []
for c1, c2 in ((0, 1), (0, 2), (1, 2)):
    for r1 in range(4):
        for r2 in range(4):
            edges.append(((c1, r1), (c2, r2)))
e_idx = {e: i for i, e in enumerate(edges)}

tris = [((0, r0), (1, r1), (2, r2)) for r0 in range(4) for r1 in range(4) for r2 in range(4)]
check(len(verts) == 12 and len(edges) == 48 and len(tris) == 64,
      f"Pham complex K_{{4,3}}: {len(verts)} vertices, {len(edges)} edges, {len(tris)} triangles")

d1 = np.zeros((12, 48), dtype=int)
for j, (u, v) in enumerate(edges):
    d1[v_idx[v], j] += 1
    d1[v_idx[u], j] -= 1

d2 = np.zeros((48, 64), dtype=int)
for k, (v0, v1, v2) in enumerate(tris):
    # boundary: [v1, v2] - [v0, v2] + [v0, v1]
    d2[e_idx[(v1, v2)], k] += 1
    d2[e_idx[(v0, v2)], k] -= 1
    d2[e_idx[(v0, v1)], k] += 1

check(np.all(d1 @ d2 == 0), "exact boundary chain condition d1 * d2 = 0")
rk_d1 = int(np.linalg.matrix_rank(d1.astype(float), tol=1e-9))
rk_d2 = int(np.linalg.matrix_rank(d2.astype(float), tol=1e-9))
rank_h2 = 64 - rk_d2
check(rk_d1 == 11 and rk_d2 == 37 and rank_h2 == 27 and 12 - 48 + 64 - 1 == 27,
      f"Pham reduced homology: rk(d1) = {rk_d1}, rk(d2) = {rk_d2}, dim H_2(K_{{4,3}}, Z) = {rank_h2} = (4-1)^3")

# ---------------------------------------------------------------------------------------------------
print("(2) The 48 lines on the Fermat quartic K3 surface and Nikulin lattice gluing")
zeta8 = cmath.exp(2j * math.pi / 8)
odds = [1, 3, 5, 7]
lines = []
for a in odds:
    for b in odds:
        lines.append(([1, zeta8 ** a, 0, 0], [0, 0, 1, zeta8 ** b]))
for a in odds:
    for b in odds:
        lines.append(([1, 0, zeta8 ** a, 0], [0, 1, 0, zeta8 ** b]))
for a in odds:
    for b in odds:
        lines.append(([1, 0, 0, zeta8 ** a], [0, 1, zeta8 ** b, 0]))
check(len(lines) == 48, "48 projective lines on x0^4 + x1^4 + x2^4 + x3^4 = 0 over Q(zeta_8)")

G = np.zeros((48, 48), dtype=int)
for i in range(48):
    G[i, i] = -2
    for j in range(i + 1, 48):
        M = np.array([lines[i][0], lines[i][1], lines[j][0], lines[j][1]], dtype=complex)
        rk = int(np.linalg.matrix_rank(M, tol=1e-9))
        if rk == 3:
            G[i, j] = G[j, i] = 1

eigs_G = np.linalg.eigvalsh(G.astype(float))
nz_G = [x for x in eigs_G if abs(x) > 1e-7]
pos_G = sum(1 for x in nz_G if x > 0)
neg_G = sum(1 for x in nz_G if x < 0)

# Select 20 independent lines and check exact integer determinant via Bareiss
basis_idx = []
for i in range(48):
    cand = basis_idx + [i]
    if np.linalg.matrix_rank(G[np.ix_(cand, cand)].astype(float), tol=1e-7) == len(cand):
        basis_idx = cand
    if len(basis_idx) == 20:
        break

G20 = G[np.ix_(basis_idx, basis_idx)].tolist()
def bareiss_det(mat):
    n = len(mat)
    A = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if swap is None:
                return 0
            A[k], A[swap] = A[swap], A[k]
            sign = -sign
        piv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
        prev = piv
    return sign * A[n - 1][n - 1]

det_ns = bareiss_det(G20)
check(len(nz_G) == 20 and pos_G == 1 and neg_G == 19 and det_ns == -64,
      f"NS(X) from 48 lines: rank = {len(nz_G)}, signature = ({pos_G}, {neg_G}), det = {det_ns} (glues via (Z/8)^2 to T of det +64)")

# ---------------------------------------------------------------------------------------------------
print("(3) Exact F_p point counts on X via eta(4z)^6 and Hodge character splits")
M_E = 250
e_c = [1] + [0] * M_E
for _ in range(6):
    for m in range(1, M_E + 1):
        for j in range(M_E, m - 1, -1):
            e_c[j] -= e_c[j - m]


def a_eta4_6(n):
    if n < 1 or (n - 1) % 4 != 0:
        return 0
    return e_c[(n - 1) // 4]


def kron_small(D, p):
    if D == -4:
        return 1 if p % 4 == 1 else -1
    if D == 8:
        return 1 if p % 8 in (1, 7) else -1
    if D == -8:
        return 1 if p % 8 in (1, 3) else -1
    raise ValueError(D)


primes_odd = [p for p in range(3, 200) if all(p % d for d in range(2, math.isqrt(p) + 1))]
ok_pts = True
pt_records = []
for p in primes_odd:
    p4 = [0] * p
    for x in range(p):
        p4[pow(x, 4, p)] += 1
    p4_2 = [0] * p
    for u in range(p):
        if p4[u]:
            for v in range(p):
                if p4[v]:
                    p4_2[(u + v) % p] += p4[u] * p4[v]
    aff = sum(p4_2[u] * p4_2[(-u) % p] for u in range(p))
    proj = (aff - 1) // (p - 1)
    hp = 5 + 3 * kron_small(-4, p) + 6 * (kron_small(8, p) + kron_small(-8, p))
    ap = a_eta4_6(p)
    pred = 1 + p * p + hp * p + ap
    if proj != pred:
        ok_pts = False
    pt_records.append((p, proj, hp, ap, proj - 1 - p * p - hp * p))

check(ok_pts and len(primes_odd) == 45 and next(r[1] for r in pt_records if r[0] == 5) == 0,
      f"#X(F_p) = 1 + p^2 + h(p) p + a_p(eta(4z)^6) exact for all {len(primes_odd)} odd primes p < 200 (#X(F_5) = 0)")

# Hodge character weight splits: a in {1, 2, 3}^m, m = 4 (surface) and m = 6 (fourfold)
surf_hodge = {1: 0, 2: 0, 3: 0}
for tup in product((1, 2, 3), repeat=4):
    s = sum(tup)
    if s % 4 == 0:
        surf_hodge[s // 4] += 1

four_hodge = {2: 0, 3: 0, 4: 0}
for tup in product((1, 2, 3), repeat=6):
    s = sum(tup)
    if s % 4 == 0:
        four_hodge[s // 4] += 1

check((surf_hodge[1], surf_hodge[2], surf_hodge[3]) == (1, 19, 1)
      and (four_hodge[2], four_hodge[3], four_hodge[4]) == (21, 141, 21),
      f"Fermat quartic Hodge splits: surface {(surf_hodge[1], surf_hodge[2], surf_hodge[3])}, fourfold {(four_hodge[2], four_hodge[3], four_hodge[4])}")

# ---------------------------------------------------------------------------------------------------
print("figures")
# Figure 1: fermat-pham
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
labels_ph = ["vertices\n(k=0)", "edges\n(k=1)", "triangles\n(k=2)", "H₂ rank\n(dim H̃₂)"]
vals_ph = [12, 48, 64, 27]
cols_ph = [BLUE, BLUE, BLUE, ORANGE]
bars = ax.bar(range(4), vals_ph, width=0.55, color=cols_ph, edgecolor=INK, lw=0.8)
for idx, val in enumerate(vals_ph):
    ax.text(idx, val + 1.5, str(val), ha="center", va="bottom", fontsize=8.5, color=INK)
ax.set_xticks(range(4))
ax.set_xticklabels(labels_ph, fontsize=8.5)
ax.set_ylim(0, 74)
ax.set_ylabel("count / rank")
ax.set_title("Pham complex K_{4,3} = μ₄ ∗ μ₄ ∗ μ₄", fontsize=9.5)
ax.grid(axis="y", color=GRID, lw=0.6)

ax = axes[1]
eigs_sorted = np.sort(eigs_G)
ax.plot(np.arange(48), eigs_sorted, "o", color=BLUE, ms=3.5)
ax.axhline(0.0, color=INK_2, lw=0.8, ls="--")
pos_idx = int(np.argmax(eigs_sorted > 1.0))
ax.plot([pos_idx], [eigs_sorted[pos_idx]], "s", color=ORANGE, ms=6.0, mec="white", mew=1.0,
        label=f"1 positive (+{eigs_sorted[pos_idx]:.1f}), 19 negative, 28 zero")
ax.set_xlabel("eigenvalue index (48 lines on X)")
ax.set_ylabel("intersection eigenvalue")
ax.set_title("Signature (1, 19) of 48 lines (det = −64)", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="lower right", fontsize=7.5)
save(fig, "fermat-pham")

# Figure 2: fermat-pointcounts
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"wspace": 0.34})

ax = axes[0]
ps_all = [r[0] for r in pt_records]
hs_all = [r[2] for r in pt_records]
for mod8, col, mk, lab in [
    (1, BLUE, "o", "p ≡ 1 (mod 8): h(p) = 20"),
    (3, AQUA, "s", "p ≡ 3 (mod 8): h(p) = 2"),
    (5, ORANGE, "^", "p ≡ 5 (mod 8): h(p) = −4"),
    (7, INK_2, "d", "p ≡ 7 (mod 8): h(p) = 2"),
]:
    px = [p for p, h in zip(ps_all, hs_all) if p % 8 == mod8]
    hx = [h for p, h in zip(ps_all, hs_all) if p % 8 == mod8]
    ax.plot(px, hx, mk, color=col, ms=4.8, label=lab)
ax.axhline(0.0, color=INK_2, lw=0.7)
ax.set_ylim(-8, 25)
ax.set_xlabel("odd prime p < 200")
ax.set_ylabel("NS trace multiplier h(p)")
ax.set_title("Néron–Severi Galois classes mod 8", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="center right", fontsize=7.3)

ax = axes[1]
rems = [r[4] for r in pt_records]
aps = [r[3] for r in pt_records]
ax.plot(ps_all, aps, "-", color=GRID, lw=1.0)
ax.plot(ps_all, rems, "o", color=BLUE, ms=4.0, label="#X(𝔽_p) − 1 − p² − h(p)p")
ax.plot(ps_all, aps, "x", color=ORANGE, ms=5.0, label="a_p(η(4z)⁶)")
ax.axhline(0.0, color=INK_2, lw=0.7)
ax.set_xlabel("odd prime p < 200")
ax.set_ylabel("transcendental trace b_p")
ax.set_title("Exact match to η(4z)⁶ across 45 primes", fontsize=9.5)
ax.grid(color=GRID, lw=0.6)
ax.legend(loc="lower left", fontsize=7.8)
save(fig, "fermat-pointcounts")
print("done")
