# C1c: tail block (spec_tail.py)

Script: spec_tail.py (11 s CPU; reads orbit_Re50_64x32_R100_K3.npy). No production runs. No MORNING_RUNS entry: to make the numbers rigorous you need the spectral x̄ and a strain enclosure between nodes (same position as TAIL_CONSTANTS).
Labels: [PROVED] means the math is complete given the stated hypotheses. [INDICATIVE] means a grid sup of the FD orbit. [OPEN] means not done.

## 0. Splitting (a design decision; it has to hold for the whole NK set-up)
- Finite span: P = {|k| < k0} × {|m| ≤ M} × {ξ-polynomials of degree ≤ N}.
- Tail: Q = the ORTHOGONAL complement in L²(dξ dφ dτ).
  - In φ and τ this is just the Fourier complement.
  - In ξ it is the Legendre complement of P_N. It is not the Chebyshev coefficient tail. The finite span is the same, so x̄ and the finite certificate are unaffected.
- Q splits into Q_t (|k| ≥ k0), Q_φ (|k| < k0, |m| > M) and Q_ξ (the rest). The three are mutually orthogonal.
- **Row scaling [PROVED requirement].** The tail rows must be Q applied to G := r²Θ_φ·E, where E is the physical linearized vorticity equation. Only with this scaling do the following hold in dξ dφ:
  - ∂_t pairs to zero over a period;
  - Ū·∇ is skew (the (ξ,φ) Poisson bracket);
  - the tail Galerkin pairing ⟨QG, ψ⟩_{dξdφ} = ∫Eψ dA equals the physical energy pairing.

  The finite rows may keep the Θ³ device: they are P(Θ²G). The combined system {P(Θ²G) = 0, QG = 0} is equivalent to G = 0. The reason: QG = 0 gives G ∈ ran P, and the compression PΘ²P is positive definite because Θ² ≥ δ_min² > 0. Consequences:
  - ℬ = PΘ²DG·Q is banded, because Θ³Δ_f is polynomial.
  - The tail residual QG(x̄) is NOT zero. It carries the Θ⁻¹ geometric series, with the closed form in mtail_bounds.py.

## 1. Lemma T (time tail, Q_t) [PROVED in MID_LEMMA1; inputs INDICATIVE]
The bound is ‖𝒟_t⁻¹‖_{L²→L²} ≤ C_f/(k0Ω − Y0), where Y0 = a√(G_s/ν) + G and C_f = 1 + a/(2√(νG_s)).

**The task's "Y0 ≈ 13, k0 ≈ 35" is stale.** Y0 = 12.8 came from the old ½‖ω‖, mean-flow form. The proved lemma has G in full, and the orbit's sups are larger:

| inputs | Y0 | C_f | smallest k0 | resolvent at k0 = 55 / 60 |
|---|---|---|---|---|
| a = 1.381, G_s = 3.41, G = 6.82 (TAIL_CONSTANTS) | 19.57 | 2.87 | 52 | 1.96 / 0.85 |
| same +10% | 22.22 | 2.96 | 59 | – / 4.05 |

At k0 = 35 the margin is 35Ω − 19.57 = −6.2, so the tail is NOT coercive. **Use k0 = 60.**

## 2. Lemma Φ (angular tail, Q_φ) [PROVED modulo the boundary term B_R; constants INDICATIVE]
**Energy identity.** For ψ ∈ Q_φ with v = ∇^⊥ψ, work in the velocity form. The Galerkin pairing with test function ψ is the physical energy identity:

  Re⟨Lv, v⟩ = ν‖ω‖² + ∫v·S̄v dA + B_R ≥ ν‖ω‖² − ∫|S̄||v|² dA + B_R.

- There is no Biot–Savart gain here, so the round-6 argument (ν|k|³ > |∇Ω|) is not used. That argument is not rigorous for φ-modes, because Δ is not diagonal in φ under the wake map.
- **Flat coordinates.** ∫|S̄||v|² dA = ∫g|∇_fψ|² dξdθ, and ‖ω‖² = ∫w|Δ_fψ|² dξdθ, with w = e^{−2ξ}.

**Strain envelope.** Set q(ξ) := sup_{θ,t} r²|S̄|, and choose q̂ = A e^{γξ} ≥ q. Then g ≤ w·q̂.

**Integration by parts.** Put p = w·q̂ and J = ∫p|∇_fψ|². Then J = −∫pψΔ_fψ − ∫p′ψψ_ξ. At the wall ψ = 0; the boundary term at r = R is B_R.

**Per-slice φ-Poincaré.** Take ψ with φ-modes |m| > M, at fixed ξ. Then ∫ψ² dθ ≤ ε(ξ)²∫ψ_θ² dθ, with ε = (2 − δ(ξ))/(M + 1), and the weight is compatible because p depends on ξ only.

**Result.** With β = |γ − 2|, κ1 = sup q̂ε² and ε̄ = sup ε:
- J ≤ κ1‖ω‖²/(1 − βε̄)².
- Hence Re⟨Lv, v⟩ ≥ ν(1 − θ_φ)‖ω‖², where θ_φ = κ1/(ν(1 − βε̄)²).
- Tail inverse: ‖ω‖ ≤ ‖f‖_*/(ν(1 − θ_φ)). The tail norm is ‖ω‖_{L²(dA dt)}, and ‖·‖_* is its dual on Q_φ.

**M* derivation.** M* = min{M : θ_φ ≤ ½ for some γ}. It is computed with q from the FD orbit, ×1.1 safety.
- **Result: M* = 234** (γ = 0.55). Other values: θ_φ(M = 24) = 55, θ_φ(64) = 7.0, θ_φ(128) = 1.7.
- If q is cut at r ≤ 30, M* = 140. The local heuristic max_r r·Θ_max·√(|S|/ν) gives 158.
- **So M* ≈ 20–30 (Route B round 6) is FALSE.**
- The binding region is the far wake: q = r²|S| grows, from 3.4 at r = 1 to 85 at r = 31 and 251 at r = 100 [INDICATIVE; the value at r = 100 may be affected by the outer boundary]. A fixed φ-mode is an r-stretched, low physical wavenumber, and the sup over θ pays Θ_max ≈ 2, not the wake-cell Θ ≈ δ.
- Possible lever [OPEN]: a θ-dependent energy weight that exploits Θ ≈ δ where the strain lives. It breaks skewness, so it needs its own error term.

## 3. Lemma Ξ (Chebyshev tail, Q_ξ) [PROVED but crude; OPEN in useful form]
- Legendre Poincaré: ∫ψ_ξ² ≥ λ_ξ²∫ψ², with λ_ξ² = (2/L)²(N+1)(N+2).
- The weight w·q̂ breaks Legendre orthogonality, so only an unweighted chain works. It pays R and 1/δ_min:
  - θ_ξ = sup(g r)·R·ε_ξ²/ν, with ε_ξ² = Θ_max(1 + a′²)/(δ_min λ_ξ²).
- θ_ξ < 1 needs N ≈ 2000 (927 at N = 64). **Useless as it stands.** It needs a ξ-weight-compatible complement, for example a Jacobi or exponentially weighted polynomial complement, and matching row scaling.

## 4. Coupling constants [PROVED formulas; numbers from the polynomial δ]
- Θ⁻¹ = β(1 + 2Σρ^{|j|}cos jφ).
  - ρ_max = 0.7975 and β_max = 4.49, both at δ_min = 0.02508.
- **𝒞 = Q·DG·P** is NOT tail-small. The diffusion (ΘΔ_f contains Θ⁻¹) spills from finite modes near M into the tail. Its relative Schur row sum against the mean diagonal β n² is s(b) = 2ρ^{b+1}/(1−ρ):
  - s(0) = 7.9, s(10) = 0.82, s(30) = 8.9e-3, s(40) = 9.2e-4.
  - **So round 7's claim "‖𝒞‖ tiny from x̄ decay" is false** for the diffusion part.
- **Remedy:** put a buffer of b ≈ 40 φ-modes (s ≤ 1e-3) inside the finite matrix (M_fin = M* + b), or carry 𝒞 exactly through the Schur complement.
- **ℬ** is banded, with bandwidth 3 + (x̄'s φ-bandwidth) (see §0). ‖ℬ‖ needs the X_fin ↔ ‖ω‖_{L²} embedding constant (ASM R4) [OPEN].
- **Z contributions** (Schur closure): Z_tail ≤ ‖𝒜⁻¹ℬ‖·‖𝒟⁻¹‖·‖𝒞‖, with
  - ‖𝒟⁻¹‖ = max( C_f/(k0Ω − Y0), 1/(ν(1 − θ_φ)), [Q_ξ OPEN] ),
  - ‖𝒞‖ ≲ ν β_max (M_fin)² s(b) in the scaled rows.

## 5. Tests
- Python run, 11 s CPU. The numbers above come from spec_tail.py's output.
- mtail's Θ^{−p} Fourier coefficients are exact, and were previously checked against FFT.

## Open issues
1. B_R: the outer DtN boundary terms in the energy identity (advective flux ½∫U·n|v|², and the diffusion boundary terms). They are not bounded here.
2. Q_ξ needs a weight-compatible complement (§3).
3. M* ≈ 234 for Θ_max-uniform φ-tails is large. Either accept Nφ ≈ 270 + buffer 40 in the Z-bound finite block, or find the θ-weighted lever.
4. ℬ needs the finite↔tail norm embedding constant (ASM R4).
5. All q values are FD-grid sups. The r = 100 value dominates, and a rigorous q needs the spectral x̄.
