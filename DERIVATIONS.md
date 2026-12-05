# Reusable derivations

The derivations the notes rely on, each with its statement, its reading in physical terms, and where it is
proved or checked. Numbers `n.k` match the **Derivation n.k** boxes in note `n`; the others point at a theorem or
proposition in the note. Every script asserts the numbers it prints (`make check`).

## Impulses, packets and spectra (note 07, [`scripts/impulses_packets.py`](scripts/impulses_packets.py))

| | Statement | In physical terms |
|---|---|---|
| 7.1 | Poisson summation: `Σ f(x + n) = Σ f̂(k) e^{2πikx}`; for the heat kernel, `Σ (4πt)^{−1/2} e^{−(x−n)²/4t} = Σ e^{−4π²k²t} e^{2πikx}`; for the Gaussian at `x = 0`, `θ(1/t) = √t θ(t)`. | A comb of impulses that diffuses for a time `t` is a sum of waves, the `k`-th damped by `e^{−4π²k²t}`. |
| 7.2 | The character table mod 12 is a Hadamard matrix (`HHᵀ = 4I`), so `ψ(x;12,a) = ¼ Σ_χ χ(a) ψ(x,χ)` and `Σ_a ψ(x;12,a)² = ¼ Σ_χ ψ(x,χ)²`. | A prism: four orthogonal channels, energy conserved. |
| 7.3 | `−L′/L(s,χ) = Σ χ(n)Λ(n)n^{−s} = ∫ e^{−su} dψ_χ(e^u)`. | The L-function is the transfer function (Laplace transform) of the impulse train. |
| 7.4 | Explicit formula: `ψ(x) = x − Σ_ρ x^ρ/ρ − log 2π − ½ log(1 − x^{−2})`, and its form for `ψ(x,χ)`. | Each zero is a normal mode; the impulse train is the sum of its modes. |
| 7.5 | Landau: `Σ_{0<γ≤T} x^ρ = −(T/2π) Λ(x) + O(log T)`; under the Riemann hypothesis, `Σ x^{iγ} = −(T/2π) Λ(x)/√x + O(log T)`. | The zeros, played together, ring only at the logarithms of the prime powers: primes and zeros are a Fourier pair. |

## Light, cones and spheres (note 08, [`scripts/light_cone.py`](scripts/light_cone.py))

| | Statement | In physical terms |
|---|---|---|
| 8.1 | Modes of light in a periodic box: `2#{n ∈ ℤ³ : \|n\|² ≤ N} ~ Vω³/(3π²c³)`; multiplicity `2r₃(N)` at `ω = (2πc/L)√N`. | `c` converts counting lattice points into counting frequencies (Planck's `c³`). |
| 8.2 | Gauss: `r₃(n) = 12h(−4n)`, `24h(−n)` or `0` (squarefree `n > 3`); so `r₃(n) = (24√n/π) L(1, χ₋₄ₙ)` for `n ≡ 1, 2 mod 4`. | For squarefree `n`, the number of ways light fits a cubic box at pitch `√n` is a multiple of an L-value. |
| 8.3 | `(T, X, Y) = (a + c, b, a − c)` makes `b² − 4ac = X² + Y² − T²`; `SL(2, ℤ)` acts by integral Lorentz transformations. | Gauss's forms are integer vectors in 2+1 spacetime: definite = timelike (like the momentum of a massive particle), degenerate = lightlike, indefinite = spacelike. |
| 8.4 | Relative rapidity `cosh η = −B(f, g)/√(D_f D_g)`; for `x² + y²` and `x² + xy + y²`, `tanh η = ½`. In the rest frame of `x² + y²`, the form `x² + bxy + cy²` has Lorentz factor `(1 + c)/√\|D\|`. | In this dictionary the Gaussian and Eisenstein forms have relative velocity `c/2`; the nine class-number-one forms have speeds `0, ½, ⅓, √2/3, …, √1601/42`. `tanh d(i, ρ) = ½` is proved in Lean (`MorleySmithFormal/ModularSystole`). |
| 8.5 | `h(D) = (w√\|D\|/2π) L(1, χ_D)` counts the `SL(2, ℤ)`-orbits of primitive integer forms on the future mass shell of discriminant `D`. | The number of classes of integer vectors on a mass shell, up to integral Lorentz transformations, is an L-value. |
| 8.6 | `X ↦ AXA*` on Hermitian matrices preserves `t² − x² − y² − z²`; on light rays `vv*` it is a Möbius map of the sky. | Lorentz boosts move the stars by Möbius maps; `SL(2, ℤ[i])` is a lattice of boosts. |

## The zeros as energy levels (note 09, [`scripts/zeros_statistics.py`](scripts/zeros_statistics.py))

| | Statement | In physical terms |
|---|---|---|
| 9.1 | Riemann–Siegel: `Z(t) = 2 Σ_{n≤N} cos(θ(t) − t log n)/√n + (−1)^{N−1}(t/2π)^{−1/4}[C₀(p) + C₁(p)(t/2π)^{−1/2}] + O(t^{−5/4})`, `N = ⌊√(t/2π)⌋`. | At height `t`, `Z` is a chord of `√(t/2π)` pure tones. |
| 9.2 | Riemann–von Mangoldt: `N(T) = θ(T)/π + 1 + S(T)`; mean density `log(t/2π)/2π`. | A Weyl term: states counted by phase-space volume (Berry–Keating's `H = xp`). |
| 9.3 | Explicit formula with a Gaussian: `Σ_γ g_σ(γ − E) = d̄(E) − (1/π) Σ_n Λ(n) n^{−1/2} e^{−σ²(log n)²/2} cos(E log n) + ε`. | A trace formula: the level density is a mean term plus one oscillation per periodic orbit; the orbits are the prime powers. |
| 9.4 | Montgomery (a conjecture): pair correlation `1 − (sin πu/πu)²`, that of the Gaussian unitary ensemble. | Levels repel; the unitary class is that of systems without time-reversal symmetry. |
| 9.5 | Berry (a semiclassical formula): `Σ²(L) = (2/π²)[Σ_{p^k<E/2π} sin²(πLk log p/log(E/2π))/(k²p^k) + ∫₁^∞ sin²(πLτ)/τ² dτ]`. | Universal statistics at short range; at long range the shortest orbits, `log 2`, `log 3`, …, set the rigidity. |
| 9.6 | Independent spectra with relative densities `f_i` superpose with gap probability `E(s) = Π E_i(f_i s)`; spacing distribution `1 + E′(s)`. | Levels with different quantum numbers do not repel; the four characters mod 12 label four sectors. |

## Spheres (note 10, [`scripts/spheres.py`](scripts/spheres.py))

| | Statement | In physical terms |
|---|---|---|
| 10.1 | Harmonic polynomials of degree `l` in `d` variables have dimension `2`, `2l + 1`, `(l + 1)²` for `d = 2, 3, 4`, and are orthogonal on the sphere for different `l`. | Packets of angular momentum; `(l + 1)²` is the degeneracy of hydrogen's level `n = l + 1` (Fock). |
| 10.2 | A flash at every point of `ℤ³`: `u(0, t) = Σ r₃(N) δ(t − √N)/(4π√N) = t + Σ r₃(N) sin(2π√N t)/(2π√N)`; `r₃(N)/(4π√N) = L(1, χ_D)/ζ(2)` for squarefree `N ≢ 7 mod 8`. | Echoes at the times `√N`, each as loud as an L-value, none at `N = 4^a(8b + 7)`; the echoes and the tones carry the same integers. |
| 10.3 | `Σ_{x∈ℤ^d} K₄(x) q^{\|x\|²} = (2d(d − 1)/(d + 2)) θ^d ψ`, `K₄ = Σ xᵢ⁴ − (3/(d + 2))\|x\|⁴`, `ψ = η(z)⁸η(4z)⁸/η(2z)⁸`; for `d = 2, 3, 4`: `η(z)⁴η(2z)²η(4z)⁴`, `(12/5) η(z)²η(2z)⁷η(4z)²`, `4 η(2z)¹²`. | The hexadecapole of a shell is a coefficient of a modular form of weight `4 + d/2`. The crystal field of a simple cubic lattice is the nearest-neighbour field times `L(g, 9/2) = 0.888064766…` (rock salt: `1.0224521…`). |
| 10.4 | For squarefree `N ≢ 7 mod 8`: `a(N)²/N^{9/2} = L(5, F ⊗ χ_D)/L(5, F ⊗ χ₋₄)`, with `g = Σ a(N) q^N = η(z)²η(2z)⁷η(4z)²` and `F` the newform of weight 10 and level 2, the Shimura lift of `g`. Waldspurger's theorem gives the proportionality within each class of `N` in `ℚ₂ˣ` modulo squares; one constant for the seven classes is computed (`N ≤ 400`). | The size of a shell is an L-value at the edge of the critical strip; the square of its shape is an L-value at the centre. |
| 10.5 | Anisotropy `μ_d(N)` of a shell: `¼ cos 4θ_p` for `d = 2`; `μ₃² = (π²/100) L(5, F ⊗ χ_D)/(L(5, F ⊗ χ₋₄) L(1, χ_D)² √N)`; `\|μ₄(p)\| ≤ √p/(p + 1)` (Deligne). | In four dimensions shells are as round as random points, anisotropy about `1/√(number of points)`: this is the Ramanujan bound (Deligne). In space the same rate is conjectural, and the formula for `μ₃²` is computed. |
| 10.6 | Forms fixed by the 24 Hurwitz units have generating function `(1 + t¹²)/((1 − t⁶)(1 − t⁸))`, the count of newforms of weight `l + 2` and level 2; `Σ_x ⟨v, x·v⟩ q^{N(x)}` is the newform (`Φ ↦ η(z)⁸η(2z)⁸`, `Ψ ↦ F`). | State vectors fixed by the 24 Hurwitz units (octahedron, cube) are newforms; in the four cases computed the root number is a parity of the state. |
| 10.7 | The six rotations from `1 ± 2i`, `1 ± 2j`, `1 ± 2k` sum to `2(cos ϑJ_x + cos ϑJ_y + cos ϑJ_z)`, `cos ϑ = −3/5`, with eigenvalues `\|λ\| ≤ 2√5` on every degree `l ≥ 1` (Lubotzky–Phillips–Sarnak). | A walk by these rotations forgets its start as fast as a walk on a tree; they are the V gates of a quantum bit. |

## Four relations for a cubic lattice of impulses (note 11)

Note 11 restates derivations 10.2 and 10.4, with Gauss's count from note 08, as four lines for one system, a cubic lattice of impulses heard from one of its sites.

| Relation | Statement | Grade |
|---|---|---|
| Poisson duality | Σ E_N δ(t − √N) = t + Σ r₃(N) sin(2π√N t)/(2π√N), with E_N = r₃(N)/(4π√N) | classical, computed |
| Echo strength | E_N ζ(2) = L(1, χ_D) for squarefree N ≢ 7 mod 8 | classical, computed |
| Shell anisotropy | S_N L(5, F⊗χ₋₄) = L(5, F⊗χ_D), with S_N = a(N)²/N^{9/2} | classical within a class of N in ℚ₂ˣ modulo squares; one constant for the seven classes computed |
| Empty shells | E_N = 0 exactly when N = 4^a(8b+7) | "if": Lean ([`SilentShells`](https://github.com/rmorleysmith/morley-smith-formal/tree/main/MorleySmithFormal/SilentShells)); "only if": classical |

## Lattice metrics and the cosmological-term functional (note 12, [`scripts/lattice_divergence.py`](scripts/lattice_divergence.py))

`S(A, B) = tr(G − 1 − log G)`, `G = AB⁻¹`: the form of the emergent cosmological term of Bianconi's gravity from entropy, and twice the Kullback–Leibler divergence of `N(0, A)` from `N(0, B)`.

| | Statement | In physical terms |
|---|---|---|
| 12.1 | For `M(z) = (1/y)[[x² + y², x], [x, 1]]` (the Gram matrix of the basis `(z, 1)` divided by the covolume) and `G = M(z)M(w)⁻¹`: `det G = 1`, `tr G = 2 cosh δ(z, w)`, eigenvalues `e^{±δ}`, and `S = 2 cosh δ − 2 = \|z − w\|²/(Im z Im w)` (the point-pair invariant); `S = δ² + O(δ⁴)`, and the second-order term is the Fisher metric of `N(0, M(z))`, the hyperbolic metric. | A harmonic trap switched suddenly between thermal covariances `σ²M(z)` and `σ²M(w)` dissipates on average `k_BT (cosh δ − 1)`. |
| 12.2 | For `γ = (a b; c d) ∈ SL(2, ℤ)` with trace `t`: `S(M(z), M(γz)) = t² − 4 + (c(x² + y²) + (d − a)x − b)²/y² ≥ t² − 4`, with equality exactly when `c(x² + y²) + (d − a)x − b = 0`; for `\|t\| > 2` the least value is `5`, attained by `(2 1; 1 1)` at `z = i`. | A sudden switch between two bases of one lattice related by a hyperbolic `γ` dissipates on average at least `k_BT (t² − 4)/2`. |
| 12.3 | For hyperbolic `γ`, `t > 2`: `S_γ = t² − 4 = 4 sinh²(ℓ/2)` and `ℓ/√S_γ = (k/(h(D) f)) L(1, χ_D)` (Dirichlet), with `t² − 4 = Df²` and `ε_t = ε_D^k`. | `ℓ` and `S_γ` determine each other, and `ℓ/√S_γ` is `k/(h(D)f)` times `L(1, χ_D)`. |

Lean: 12.1 and 12.2 in `MorleySmithFormal/LatticeMetricDivergence`.

## Lorentz boosts, Burgers flow and Beltrami fields on a lattice (note 13, [`scripts/motion_and_flow.py`](scripts/motion_and_flow.py))

| | Statement | In physical terms |
|---|---|---|
| 13.1 | For positive definite symmetric `A`, `B` of determinant one, `(t, x, y) = ((a + c)/2, (a − c)/2, b)` lies on `t² − x² − y² = 1`; `½ tr(AB⁻¹) = γ_AB = cosh δ` and `S(A, B) = 2(γ_AB − 1)`. | `½ S mc²` is the relativistic kinetic energy of a body at rest in one lattice frame seen from the other; `≈ ½ mv²` when slow. |
| 13.2 | For `ad − bc = 1`: `S(M(i), M(γi)) = (a − d)² + (b + c)²` and `S + 4 = (a + d)² + (b − c)²`; the values are exactly the `n` with `n` and `n + 4` sums of two squares, reached by `r₂(n) r₂(n + 4)` matrices (halved for odd `n`). | The square frame reaches only the kinetic energies `½ n mc²` with `n = 0, 1, 4, 5, 9, 13, …`. |
| 13.3 | `g = (2 1; 1 1)` boosts the frames on its axis with `γ = 7/2`, speed `3√5/7`, rapidity `4 log φ = 2√5 L(1, χ₅)`; on the axis its powers have speeds `√5 F_4n / L_4n`; every hyperbolic element gives every frame `γ ≥ 7/2`. | For these speeds Einstein's rule for collinear velocities (the addition theorem of tanh) reads as the Fibonacci–Lucas addition formulas; no integral boost is slower than `0.958 c`. |
| 13.4–13.5 | `Θ = Σ_n (4πνt)^{−d/2} e^{−\|x − n\|²/4νt}` solves the heat equation; `u = −2ν∇ log Θ = (x − ⟨n⟩)/t` solves Burgers' equation (Hopf–Cole). | A point source at every lattice point: self-similar flows `u = r/t` in the Voronoi cells, then decay like the slowest tone. |
| 13.6–13.7 | Stream functions (plane) or curl eigenfields of one helicity (Beltrami fields, space) on one circle or sphere `\|k\|² = N` are steady Euler flows decaying as `e^{−4π²νNt}` under Navier–Stokes; dimensions `r₂(N)` and `r₃(N)` (per helicity). | An ideal fluid in a periodic cubic box has, for each handedness, an `r₃(N)`-dimensional space of steady Beltrami flows at wavenumber `2π√N`; `r₃(N) = (24/π)√N L(1, χ_D)` for squarefree `N ≢ 7 mod 8`, and none at `N = 4^a(8b + 7)`. |

Lean: 13.2 in `MorleySmithFormal/SquareFrameEnergies`; the bound in 13.3 is 12.2 (`MorleySmithFormal/LatticeMetricDivergence`).

## Lattice energy and equilibrium shapes (note 14, [`scripts/lattice_stability.py`](scripts/lattice_stability.py))

| | Statement | In physical terms |
|---|---|---|
| 14.1 | `Z(z, s) = Σ′ y^s / \|mz + n\|^{2s}` continues via `Θ_z(t) = t^{−1}Θ_z(1/t)` with `ξ(z, s) = ξ(z, 1 − s)`, pole `π/(s − 1) + c(z)`, and `Δ_hyp Z = s(s − 1)Z`, `Δ_hyp c = π`. | Pair-potential energy of a unit-density lattice; Ewald splitting pairs long-range spatial sums with short-time heat traces. |
| 14.2 | For all nine `h(D) = 1` fields: `Z(z_D, s) = w_D (√\|D\|/2)^s ζ(s) L(s, χ_D)`; the hexagonal lattice `D = −3` is strictly minimal among all nine on `Z(½)`, `c`, `Z(2)`, `Z(3)`, `Θ(1)`. | At fixed density, the hexagonal lattice minimises the energy across every inverse-power exponent. |
| 14.3 | `S` fixes `i` (`S′(i) = −1`) and `ST` fixes `ρ` (`(ST)′(ρ) = e^{−2πi/3}`), forcing `∇f = 0` at both; `2π/3` symmetry forces `Z_xx = Z_yy = (2/3)s(s − 1)Z(ρ, s) > 0`, `Z_xy = 0` at `ρ`, while `i` admits a saddle (`Z_xx < 0 < Z_yy`). | The square lattice is unstable to shear (`|z| = 1`); the hexagonal lattice has a positive isotropic shear modulus. Lean: `MorleySmithFormal/EllipticStationarity`. |
| 14.4 | `Θ_z(t) ≥ Θ_ρ(t)` for all `t > 0` (Montgomery), hence `Z(z, s) ≥ Z(ρ, s)` for all `s > 0` and `c(z) ≥ c(ρ)` (Rankin–Cassels–Ennola–Diananda), with equality only on the orbit of `ρ`. | Global ground state of 2D Wigner crystals (`s = ½`: `−1.96051578932` vs `−1.95013246000`) and Abrikosov vortex lattices (`β_A(ρ) = 1.15959526696` vs `β_A(i) = 1.18034059902`). |
| 14.5 | At unit covolume in `d = 4, 8, 16, 24`: `Z_{D_4,unit}`, `Z_{E_8} = 240·2^{−s}ζ(s)ζ(s − 3)`, `Z_{E_8⊕E_8} = 480·2^{−s}ζ(s)ζ(s − 7)`, and `Z_{Λ_{24}} = (65520/691)·2^{−s}(ζ(s)ζ(s − 11) − L(Δ, s))` all lie below `Z_{ℤ^d}`. | `E_8` and `Λ_{24}` are universally optimal (Cohn–Kumar–Miller–Radchenko–Viazovska); in `d = 24`, Ramanujan's `τ(n)` governs the departure from `σ_{11}(n)` (`MorleySmithFormal/RamanujanCongruences`). |

## Neutral sublattices and 2D ionic crystals (note 15, [`scripts/ionic_crystals.py`](scripts/ionic_crystals.py))

| | Statement | In physical terms |
|---|---|---|
| 15.1 | Every neutral charge assignment on `ℤ[i]/(1 + i)` or `ℤ[ω]/(1 − ω)` has energy `−2(q₀² + q₁²)(1 − 2^{1−s})ζ(s)L(s, χ₋₄)` or `−(3/2)(∑ q_r²)(1 − 3^{1−s})ζ(s)L(s, χ₋₃)` (mod-2/3 cosets, algebraic reductions, and mod-7 counterexample in `MorleySmithFormal/NeutralSublattices`). | Uniquely for `p = 2, 3`, neutrality collapses any multi-sublattice crystal to a single `L`-function product; fails at `p = 7`. |
| 15.2 | `(1 − p^{1−s})ζ(s) → log p` as `s → 1`, so `M_sq(1) = −π log 2` and `M_hc(1) = −(π log 3)/√3`. | Charge neutrality cancels the `s = 1` divergence of `Z(z, s)`, leaving finite `1/r²` energies. |
| 15.3 | At `s = ½`: `α_hc = 3(√3 − 1)\|ζ(½)\|L(½, χ₋₃) = 1.54221972…` and `−E_{AB₂}(½) = 3 α_hc = 4.62665917…`, matching direct real-space `C₃` and `C₆` neutral cluster summation. | Real-space electrostatics with zero monopole/dipole converges directly to the `L`-value product inside the critical strip. |
| 15.4 | At fixed `r_nn = 1`, `α_sq(s) > α_hc(s)` (`1.61554263 > 1.54221972` at `s = ½`); at unit ion density (`r_nn,hc = 0.87738268`), `α_hc,unit(s) > α_sq(s)` (`1.75775037 > 1.61554263`), crossing at `r_hc/r_sq = 0.95461407`. | Coordination number (`4` vs `3`) favours square at fixed bond length; packing density favours honeycomb when bond lengths relax. |

## Class-group L-functions and off-line zeros (note 16, [`scripts/class_group_lfunctions.py`](scripts/class_group_lfunctions.py))

| | Statement | In physical terms |
|---|---|---|
| 16.1 | For `D = −20` (`h = 2`): `Q₀(x, y) = x² + 5y²` represents `{1, 9} mod 20` and `Q₁(x, y) = 2x² + 2xy + 3y²` represents `{3, 7} mod 20` when coprime to `10` (Lean: `MorleySmithFormal/GenusSplitting`, plus `Cl(−20)` composition). | Two inequivalent planar orthorhombic lattices in the same quadratic field separate primes by genus characters. |
| 16.2 | `Z_{Q₀}(s) + Z_{Q₁}(s) = 2ζ(s)L(s, χ₋₂₀)` and `Z_{Q₀}(s) − Z_{Q₁}(s) = 2L(s, χ₋₄)L(s, χ₅)`; at `s = 1`, the poles cancel to `π log(φ) / √5 = 0.6760847835`. | Symmetrised combinations of lattice Epstein zetas recover Dirichlet products; genus differences have finite `1/r²` Coulomb/potential limits. |
| 16.3 | `Z_{Q₀}(s)` satisfies `Λ_{Q₀}(s) = Λ_{Q₀}(1 − s)` (`9.74 × 10⁻³¹`) yet breaks GRH (Davenport–Heilbronn): `53` zeros vs `39` on `Re s = ½` in `0.5 ≤ Im s ≤ 60`, with lowest off-line pair `s₁ = 0.9329696975 + 15.6682495313i` and `1 − s̄₁`. | Superimposing two distinct Euler products preserves `s ↔ 1 − s` duality while admitting off-critical-line spectral zeros. |
| 16.4 | For `D = −23` (`h = 3`): `½(Z_{R₀} − Z_{R₁}) = L(s, χ₃) = L(s, η(z)η(23z)) = L(s, ρ)` (`S₃ = Gal(x³ − x − 1)`), with `a_p = tr ρ(Frob_p)` (`p < 1000`), `Z_{R₀}(2) − Z_{R₁}(2) = 1.349599389296`, and Stark/Kronecker value `L(1, η(z)η(23z)) = (2π/√23) log ε₂₃ = 0.368409320716` (`cubic_class_diff` in Lean). | A non-abelian three-class lattice ensemble isolates a weight-1 cuspidal `S₃` Artin sector whose `s = 1` difference energy is set by the cubic unit `ε₂₃`. |

## Harmonic lattice sums, Hecke characters and periods (note 17, [`scripts/hecke_and_periods.py`](scripts/hecke_and_periods.py))

| | Statement | In physical terms |
|---|---|---|
| 17.1 | `ψ(a + bi) = (−1)^b (a + bi)²` on odd `a + b` (`0` on even) is `{±1, ±i}`-invariant and completely multiplicative on `ℤ[i]`, with `η(4z)⁶ = ¼ ∑ ψ(α) q^{N(α)}` (`n ≤ 4000`), `a_p = ±2(a² − b²)` on split primes (`|a_p| ≤ 2p`), and `Λ(s) = Λ(3 − s)` (`1.14 × 10⁻³¹`) (Lean: `MorleySmithFormal/GaussianHeckeChar`). | Weighting a square lattice sum by a quadratic angular harmonic yields a modular Hecke `L`-function obeying exact Ramanujan bounds. |
| 17.2 | For `ℂ/ℤ[i]`, `ϖ = Γ(1/4)²/(2√(2π)) = 2 ∫₀¹ (1 − x⁴)^{−1/2} dx = 2.62205755429212`, `η(i) = √(ϖ/(√2 π)) = 0.768225422326`, `L(η(4z)⁶, 1) = ϖ²/(4π) = 0.547109903807`, and `L(η(4z)⁶, 2) = ϖ²/8 = 0.859398227253`. | Critical values of the quadratic harmonic `L`-function reduce to rational multiples of `ϖ²/π^{2−s}` (Damerell/Deligne). |
| 17.3 | `K₄(x, y) = x⁴ + y⁴ − (3/4)(x² + y²)² = ¼ Re((x + iy)⁴)` (`GaussianHeckeChar`) generates `g₂(z) = η(z)⁴η(2z)²η(4z)⁴ = ¼ ∑′ (a + bi)⁴ q^{a²+b²}`, Hurwitz's sum `G₄ = 2ζ(4)E₄(i) = 4L(g₂, 4) = ϖ⁴/15 = 3.151212002154`, and critical values `ϖ⁴/(10π³)`, `ϖ⁴/(12π²)`, `ϖ⁴/(24π)`, `ϖ⁴/60`. | The 2D cubic/hexadecapole crystal-field potential evaluates to rational multiples of `ϖ⁴/π^{4−s}` across all four critical integers. |
| 17.4 | Over the `609` split primes `p < 10000`, `a_p/(2p)` matches the CM arcsine law `1/(π√(1 − x²))` (`KS = 0.0164`); `L(η(4z)⁶, 3/2 + it)` has `15` simple critical-line zeros in `0 < t ≤ 25` (`t₁ = 4.2053204286`). | Split-prime angles equidistribute on `S¹` rather than following the non-CM Sato–Tate semicircle. |

## Degree-two Siegel theta, Hurwitz multipoles and Ramanujan's tau (note 18, [`scripts/siegel_simplices_hurwitz.py`](scripts/siegel_simplices_hurwitz.py))

| | Statement | In physical terms |
|---|---|---|
| 18.1 | For `(u, v) ∈ ℤ[i]²` with Gram matrix `T = [[a, b], [b, c]]`, `ac − b² = (u₁v₂ − u₂v₁)²` is the squared double triangle area; `r₂^(2)(T)` vanishes off square determinants and equals Gauss's signed divisor count across `3,281` matrices (`MorleySmithFormal/SiegelSimplexArea`). | Degree-two Siegel theta series replace single-vector distances with two-body pair correlations and triangle areas. |
| 18.2 | Orbit-averaging over `GL₂(ℤ)`-reduced forms gives `∑ r(T)/\|Aut(T)\| = σ₁(d)` (`1 ≤ d ≤ 25`), leading to `ζ(2s)ζ(2s−1)`, Dedekind's `ψ_Ded(d)` (`ζ(2s)ζ(2s−1)/ζ(4s)`), and Euler's `φ(d)` (`ζ(2s−1)/ζ(2s)`). | Triangle sublattices of index `d`, cyclic sublattices, and primitive ray directions form an exact zeta hierarchy. |
| 18.3 | `G_{4k}(ℤ[i]) = 2ζ(4k)E_{4k}(i) = ((2ϖ)^{4k}/(4k)!) E_k` (`k=1..4`: `1/10, 3/10, 567/130, 43659/170`); `Δ(i) = ϖ^{12}/(64π^{12})` and `691` cancels out of `G₁₂ = 2ϖ^{12}/53625`. | Multipole crystal-field potentials at all spins `4k` evaluate via Hurwitz's elliptic Bernoulli numbers. |
| 18.4 | `τ(n) ≡ σ₁₁(n) (mod 691)` and `(∑ τ(m)² m^{−s}) ζ(2s − 22) = ζ(s − 11)² L(s, Sym² Δ)` identically for `n ≤ 250` (`hecke_sq_euler_cancel`, `hecke_sq_recurrence` in `MorleySmithFormal/SiegelSimplexArea`). | Rankin–Selberg squaring of Ramanujan's eigenmode ties `Δ` directly back to `ζ(s)`. |
| 18.5 | `q/Δ(q) = ∏(1 − q^m)^{−24} = ∑ p_{24}(k) q^k` (`p_{24}(k) > 0`) and `Δ(q)/q = ∏(1 − q^m)^{24} = ∑ τ(k+1) q^k` satisfy `∑_{j≤k} p_{24}(j) τ(k+1−j) = δ_{k,0}` (`k ≤ 60`); Dyson's `A₄` Vandermonde sum `(1/288) ∑ ∏_{i<j}(x_i − x_j)` over `x ∈ ℤ⁵`, `∑ x_i = 0`, `x_i ≡ i mod 5`, `∑ x_i² = 10n` reproduces `τ(n)` (`n ≤ 30`). | `1/Δ` is the partition function of `24` free bosonic oscillator towers (`∼ e^{4π√k}`), while `Δ` is its alternating fermionic/ghost reciprocal, mirroring `ζ(s)` vs `∑ μ(n)n^{−s}` and explaining why `τ(n)` oscillates in sign inside `\|τ(p)\| ≤ 2p^{11/2}`. |

## Fermat hypersurfaces, Pham's simplices and lattice gluing (note 19, [`scripts/fermat_motives_simplices.py`](scripts/fermat_motives_simplices.py))

| | Statement | In physical terms |
|---|---|---|
| 19.1 | Pham's join `K_{4,3} = μ₄ ∗ μ₄ ∗ μ₄` has `12` vertices, `48` edges, `64` triangles, `∂₁∂₂ = 0`, and `dim H̃₂ = 64 − 37 = 27 = (4 − 1)³` (`MorleySmithFormal/FermatSimplices`). | Combinatorial `2`-simplices realise the integral topological cycles of the Fermat quartic affine fibre. |
| 19.2 | The `48` projective lines on `x₀⁴ + x₁⁴ + x₂⁴ + x₃⁴ = 0` over `ℚ(ζ₈)` span `NS(X)` with rank `20`, Lorentzian signature `(1, 19)`, and `det = −64`, gluing along `(ℤ/8)²` to `T(X) ≅ ⟨8⟩ ⊕ ⟨8⟩`. | K3 string compactification lattice data emerges directly from line intersections on the quartic surface. |
| 19.3 | For all `45` odd primes `p < 200`, `#X(𝔽_p) = 1 + p² + h(p)p + a_p(η(4z)⁶)` (`h(p) ∈ {20, 2, −4}`, `#X(𝔽₅) = 0`), matching Hodge splits `(1, 19, 1)` on `X` and `(21, 141, 21)` on `Y ⊂ ℙ⁵` (`MorleySmithFormal/FermatSimplices`). | Arithmetic point counts isolate the transcendental `η(4z)⁶` factor (`L = ϖ²/8` at `s = 2`) from algebraic cycles. |

## Light and number (note 03, [`scripts/light.py`](scripts/light.py))

| | Statement | In physical terms |
|---|---|---|
| 3.1 | Newton's rule: the wavelengths at the eight confines of the colours are `λ₀ s^{2/3}` for `s = 1, 8/9, 5/6, 3/4, 2/3, 3/5, 9/16, 1/2`; this is Young's table of 1802, with `λ₀/λ₇ = 2^{2/3} = 59750/37640`. Newton's interval of fits, 1/89000 inch, is half of 570.8 nm. | Newton measured the wavelength of yellow light; the spectrum he saw spans eight equal semitones, a little under a minor sixth, and the eye's full band about an octave. |
| 3.2 | Orders `m` and `m + 1` of a grating are separate exactly when the band is narrower than `(m + 1)/m`; a quadratic medium doubles a frequency; for a comb `f_n = f_0 + n f_r`, `2f_n − f_{2n} = f_0`. | An octave of light is the interval between a frequency and its second harmonic; a comb that spans one measures its own offset, and the frequency of light is counted. |
| 3.3 | With `1/λ = R(1/m² − 1/n²)` every frequency ratio is rational; the series `m` spans `(m + 1)²/(2m + 1) = 4/3, 9/5, 16/7, 25/9`; Balmer's coefficients are `m²/(m² − 4)` and his number is `4/R`. | The lines of hydrogen are differences of the terms `R/n²`: arithmetic found in 1885, derived in 1913. |
| 3.4 | A periodic cubic box of side `L` has `2r₃(N)` tones of frequency `(c/L)√N`; `2 Σ_{N ≤ X} r₃(N) = (8π/3)X^{3/2} +` remainder; `2r₃(N) = (48/π)√N L(1, χ_D)` for squarefree `N ≢ 7 (mod 8)`; none at `N = 4^a(8b + 7)`. | The count of Rayleigh and Jeans is the volume term of the lattice point problem for the ball; the number of tones of one pitch is a class number (Gauss) and a value `L(1, χ_D)` (Dirichlet). |
| 3.5 | `∫ x³/(e^x − 1) dx = Σ 6/m⁴ = 6ζ(4) = π⁴/15`; `u = (8π⁵k⁴/15h³c³)T⁴`; `σ = 2π⁵k⁴/(15h³c²)`; quanta per unit volume `16π ζ(3)(kT/hc)³`. | Euler's sum of 1735 is the constant of the law of radiation; the first term is Wien's law, with 92.4% of the energy. |
| 3.6 | With `τ = kTL/hc` and `Z(s) = Σ r₃(N)N^{−s}`: `U = (hc/L)[(8π⁵/15)τ⁴ − 2τ + Z(2)/(2π³) − ρ(τ)]` exactly, with `ρ(τ) = 4π³τ³ Σ_{ξ≠0} coth(2π²τ\|ξ\|)/(\|ξ\| sinh²(2π²τ\|ξ\|)) ≈ 96π³τ³e^{−4π²τ}`; `Z(2) = 16.5323159598`, `Z(2)/(2π³) = −Z(−½)`. | Planck's term, the equipartition energy of the absent mode `n = 0`, and the regularised zero-point energy of the box with its sign reversed. |
| 3.7 | On the cubic torus `⋆d` on coclosed 1-forms has kernel the three constant forms and eigenvalues `±(2π/L)√N` with multiplicity `r₃(N)` each. | The tones of one pitch divide into `r₃(N)` of each handedness; the same eigenforms are the Beltrami flows of 13.7. |

## The hypercharge curve (note 06, [`scripts/standard_model.py`](scripts/standard_model.py))

| | Statement | In physical terms |
|---|---|---|
| 6.1 | For one generation with `N` colours and rational hypercharges, the non-zero solutions of the gauge anomaly conditions, up to scale, are the rational points of `X³ + Y³ = Z³`, `(X, Y, Z) = (y_e, y_u + (1 − N)y_Q, y_u + (N + 1)y_Q)`. There are three, collinear, a group of order 3 in which `u ↔ d` is negation. The curve is `y² + y = x³ − 7` (conductor 27, complex multiplication by `ℤ[ω]`); it has `p + 1 − a(p)` points modulo `p`, with `Σ a(n)qⁿ = η(3z)²η(9z)²`; `Λ(2 − s) = Λ(s)` and `L(1) = Ω/3 = 0.588879583…`, not zero, which by Coates–Wiles gives finitely many rational points (and, with the counts 6 and 9 modulo 5 and 7, exactly three). All classical. | The hypercharges of a generation are the rational points of one elliptic curve, the same for every number of colours; that they are fixed is visible in the central value of its L-function. Lean: the list of solutions (`MorleySmithFormal/Hypercharge`), and the count for `p ≡ 2 mod 3` (`MorleySmithFormal/FermatCubicModP`). |

## Earlier notes

| Where | Statement | In physical terms | Checked by |
|---|---|---|---|
| Note 01, Theorems 1–2 | Every character of `SL(2, ℤ)` is a power of the `η²` multiplier; `T ↦ e^{2πi/12}`, `S ↦ −i`. The pitch `p : SL(2, ℤ) → ℤ/12` is the abelianisation, with an explicit formula in the entries modulo 12 (Proposition 3). | The modular group has twelve "pitches". | Lean ([morley-smith-formal](https://github.com/rmorleysmith/morley-smith-formal), `tau-track/TauTrack/Tones`); [`twelve_tones.py`](scripts/twelve_tones.py) |
| Note 02, Theorem 1 | For class number one, `#{k ∈ O_D : N(k) = n} = w_D Σ_{d∣n} χ_D(d)`. | Plane waves of equal frequency on a periodic lattice are counted by a character. | [`lattice_waves.py`](scripts/lattice_waves.py) |
| Note 02, Proposition 2 | `Σ′ (−1)^{x+y}(x² + y²)^{−s} = −4(1 − 2^{1−s}) ζ(s) L(s, χ₋₄)`. | The energy of a square ionic crystal is a product of L-values at `s = ½`. | [`lattice_waves.py`](scripts/lattice_waves.py) |
| Note 02, §4 | `ψ(x, p/q) = Σ_m a_m g(x − md/q)` with Gauss-sum weights; `\|a_m\| = 1/√q` for odd `q`. | Talbot images and Schroeder diffusers are equally bright because `\|G(q)\|² = q`. | [`gauss_sums_waves.py`](scripts/gauss_sums_waves.py) |
| Note 04, §2 | `log L(σ + it, χ) = Σ_p Σ_k χ(p)^k p^{−kσ} e^{−ikt log p}/k`. | Each prime is a tone of frequency `log p`. | [`lfunction_picture.py`](scripts/lfunction_picture.py) |
| Note 04, §4 | For `f = η(z)²η(11z)²` and `Λ(s) = (2π)^{−s}Γ(s)L(f, s)`: `Λ(2 − s) = 11^{s−1}Λ(s)`, `L(f, 1) > 0`, and `11^{s/2}Λ(s)` is real on `Re s = 1`. | Hardy's function of a modular form: its zeros on the line are the sign changes of a real signal. | Lean ([morley-smith-formal](https://github.com/rmorleysmith/morley-smith-formal), `tau-track/TauTrack/ElevenFunctionalEquation`); [`lfunction_picture.py`](scripts/lfunction_picture.py) |
| Note 05, §3 | A hyperbolic `γ ∈ SL(2, ℤ)` gives a closed geodesic of length `2 arccosh(\|tr γ\|/2)`; the shortest is `4 log φ`, a loop of length `2 log φ` through `i` traversed in both directions. | The shortest periodic orbit on the modular surface belongs to the golden ratio. | Lean ([morley-smith-formal](https://github.com/rmorleysmith/morley-smith-formal), `MorleySmithFormal/ModularSystole`: the displacement formula and the bound `4 log φ`); [`golden_ratio.py`](scripts/golden_ratio.py) |
| Note 06, §3 | For one generation of fifteen fermions with `y_Q ≠ 0`, the four anomaly equations force `{y_u, y_d} = {2y_Q, −4y_Q}`, `y_L = −3y_Q`, `y_e = 6y_Q`; for `y_Q = 0` they give `y_L = y_e = 0`, `y_d = −y_u`. For rational hypercharges, without the gravitational condition, the cubic one is Fermat's `y_e³ + (y_u − 2y_Q)³ = (y_u + 4y_Q)³` (Lohitsiri–Tong), with the same solutions; for `N` colours it is `y_e³ + (y_u + (1 − N)y_Q)³ = (y_u + (N + 1)y_Q)³`. | For quantised hypercharge, consistency fixes the hypercharges of a generation up to one scale; the electric charges follow once the Higgs doublet is added. | [`standard_model.py`](scripts/standard_model.py); Lean ([morley-smith-formal](https://github.com/rmorleysmith/morley-smith-formal), `MorleySmithFormal/Hypercharge`); also Lean in [Physlib](https://github.com/leanprover-community/physlib) (`SM.SMNoGrav.One.accGravSatisfied`) |
