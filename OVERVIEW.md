# Overview and Map of Bridges

A quick-orientation guide to the 20 notes in [`l-functions-and-physics`](README.md) and the 23 formally verified Lean 4 modules in [`morley-smith-formal`](https://github.com/rmorleysmith/morley-smith-formal). For the compiled PDF version of this map, see [Note 00: Overview, recurring bridges and spectral map](pdf/overview-and-bridges.pdf).

```mermaid
flowchart LR
    T1["Tier I: Modular & Spectral<br/>(Notes 01–09)<br/>SL(2,Z)^ab = Z/12, chi mod 12,<br/>trace formula, GUE, Fermat cubic"]
    T2["Tier II: Geometry & Lattices<br/>(Notes 10–15)<br/>Light cone, Waldspurger, Bianconi<br/>entropy, rho-minimum, ionic crystals"]
    T3["Tier III: Class Groups & Periods<br/>(Notes 16–17)<br/>D=-20 off-line zeros, D=-23 S_3 form,<br/>psi on Z[i] -> eta(4z)^6, varpi"]
    T4["Tier IV: Siegel & Motives<br/>(Notes 18–19)<br/>Degree-2 Theta & area, Hurwitz G_4k,<br/>tau(n)^2 Rankin–Selberg, Fermat K3"]
    T1 --> T2 --> T3 --> T4
```

<p align="center">
  <img src="figures/overview-map.svg" alt="Four-tier visual architecture of Notes 00-19 and recurring bridges" width="760">
</p>

## Five Recurring Spines

| Spine | Where it appears | Core mechanism & physical reading |
|---|---|---|
| **1. Epstein zeta** | Notes 02, 03, 14–16, 18 | Pair-potential lattice sum `Z_L(s)` -> `h=1` factorisation -> neutral pole cancellation (`p=2, 3`) -> `h>1` genus splitting -> degree-2 triangle Gram sums & Koecher–Maass `ζ(2s)ζ(2s−1)`. |
| **2. Spectral rigidity & GUE** | Notes 04, 07, 09, 16, 17 | Single Euler products keep zeros on the critical line with GUE repulsion `(32/π²)s² exp(−4s²/π)`; mixing characters relaxes toward Poisson, while mixing distinct Euler products (`Z_{x²+5y²}`) breaks GRH despite `s ↔ 1 − s` symmetry. |
| **3. Characters & Galois symmetry** | Notes 02, 06, 10, 16, 17 | From abelian Dirichlet characters (`Q(ζ₁₂)`) to infinite-order Hecke Grössencharaktere (`ψ` on `ℤ[i]`, CM arcsine law) and non-abelian 2D `S₃` Artin `L`-functions (`η(z)η(23z)`). |
| **4. Ramanujan's `Δ`, `τ(n)`, & Waldspurger** | Notes 01, 04, 10, 11, 14, 18 | `SL(2,ℤ)` abelianisation (`ℤ/12`), `Λ₂₄` discrepancy in `d=24`, 3D shell anisotropy `a(N)²/N^{9/2} = L(5, F⊗χ_D)/L(5, F⊗χ₋₄)` across 7 dyadic classes, `691` cancellation with `G₁₂(ℤ[i])`, and `τ(n)²` Rankin–Selberg identity with `ζ(s)`. |
| **5. Fermat motives (`d = 3 → 4`) & simplices** | Notes 06, 17, 19 | Hypercharge anomaly cancellation (`d=3` cubic, `η(3z)²η(9z)²`) lifts to the Fermat quartic K3 surface (`d=4`): Pham's join complex `(12, 48, 64)` (`dim H̃₂ = 27`), `48` lines of signature `(1, 19)` (`det = −64`), Nikulin gluing along `(ℤ/8)²`, and `η(4z)⁶` with period `ϖ²/8`. |

## Lean 4 Companion Modules (23 total)

- **Root package (Mathlib only, 14 modules):** `HeckePropagation`, `RamanujanCongruences`, `ModularSystole`, `Hypercharge`, `SilentShells`, `FermatCubicModP`, `LatticeMetricDivergence`, `SquareFrameEnergies`, `EllipticStationarity`, `NeutralSublattices`, `GenusSplitting`, `GaussianHeckeChar`, `SiegelSimplexArea`, `FermatSimplices`.
- **TauCeti track (9 modules):** `Tones`, `LevelEleven`, `ElevenFive`, `ElevenFunctionalEquation`, `RamanujanTau`, `RamanujanLValues`, `Siegel`, `SiegelTheta`, `SymplecticGeneration`.
