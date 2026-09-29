# TAU — trace of the velocity at r = R (item dtn-trace-tauR, prefix tau_)

This is pure mathematics. Nothing was run, no .py file was modified, and nothing was added to MORNING_RUNS.md.
Inputs: WBS.md §1–§3 (the C_BS bound, which is conditional on τ_R), ASM_THEOREM §9.1, and GBC.md (the ψ row is Λ = |m|).

## 0. Verdict first: §9.1 makes τ_R unnecessary for the NK closing [PROVED]
τ_R := max_{r=R}|u| appears in exactly one place: WBS §2, the harmonic correction inside the Biot–Savart constant C_BS.
- C_BS enters only through Lip(DF) ≤ 2(C_BS+1) (Lemma 2′ route).
- ASM_THEOREM §9.1 puts ∇ψ into X, with a = Σρ^{|k|} sup_D W|∇ψ_k|, where the sup is over the closed D, so r = R is included. It proves Lip(DF) ≤ 1 using only the seminorms a, b, c, d, via a pointwise product plus Wiener convolution.
- Neither Z₂ = ‖A‖_{Y→X} nor the closing inequality (1−Z₀)² > 4‖A‖²‖F‖_Y contains τ_R.
- Moreover τ_R is bounded by X itself: |u_k(x)| = |∇ψ_k(x)| ≤ W(x)^{-1}·ρ^{-|k|}a ≤ ρ^{-|k|}a, since W ≥ 1.

**So τ_R is not a gap on the §9.1 route.**

Caveat, not closed here: if a tail or approximate-inverse lemma (Z₁ tail) rebuilds ∇ψ from ω by a Poisson solve rather than through the graph norm, then a trace constant of this type comes back. §1 supplies that constant.

## 1. τ_R bound in terms of N_p (useful only for the Lemma 2′ route or a tail lemma)

### Setting
- Domain D = {1 < r < R}, R = 100.
- Δψ = −ω in D, with ω supported in D.
- ψ = const on r = 1 (no-slip).
- ψ-row at r = R: ∂_r ψ̂_m = −(|m|/R) ψ̂_m for every m. This includes m = 0, where Λ = 0 means ∂_r ψ̂_0 = 0.
- Weight convention as in WBS §1: |ω| ≤ N₃(1+|y|)^{-3/2} for k ≠ 0, and |ω| ≤ N₁(1+|y|)^{-1/2} for k = 0.

### Exact representation
The DtN condition Λ = |m| says that ψ continues harmonically to r > R: as r^{-|m|} modes for m ≠ 0, and as a constant for m = 0.
- Free-space part: ψ_f = −(1/2π)∫_D log|x−y| ω(y) dy, with u_f = K*ω and |K| = 1/(2π|x−y|).
- For r ≥ R, ψ_f consists of r^{-|m|} modes plus (M/2π) log r, where M = ∫_D ω. Its m ≠ 0 modes therefore already satisfy Λ = |m|.
- Set h = ψ − ψ_f. It is harmonic in r > 1 and has the form

  h = a₀ + b₀ log r + Σ_{m≠0} ĝ_m r^{-|m|} e^{imθ}.

  Here ĝ_m are the Fourier coefficients of g = −ψ_f|_{r=1}. The constant ψ|_{r=1} goes into a₀. This is the exterior Poisson kernel of the unit disk.
- The m = 0 DtN condition ∂_r ψ̂_0(R) = 0 forces b₀ = −M/(2π).

### Constants
(i) Free-space part at R: max_{r=R}|u_f| ≤ 0.46 N₃ for k ≠ 0, and 20.1 N₁ for k = 0. Source: WBS §2, at t = 1 + |x| = 101.

(ii) Harmonic modes m ≠ 0:
- |∇(ĝ_m r^{-|m|}e^{imθ})| = √2 |m||ĝ_m| r^{-|m|-1}.
- ∂_θ g = −∂_θψ_f = ∓u_{f,r} on r = 1. Integrating by parts gives |ĝ_m| ≤ max_{r=1}|u_f| / |m|.
- Hence |∇h_{m≠0}(R)| ≤ √2 · 2 Σ_{m≥1} R^{-m-1} · max_{r=1}|u_f| = 2√2/(R(R−1)) · max_{r=1}|u_f| = 2.857e-4 · max_{r=1}|u_f|.
- With max_{r=1}|u_f| ≤ 17.3 N₃ and 659 N₁ (WBS §2, t = 2), this gives 0.0049 N₃ and 0.188 N₁.

(iii) Mode m = 0: |∇(b₀ log r)|(R) = |M|/(2πR).
- ∫_D (1+r)^{-3/2} dA ≤ 2π · 16.30 and ∫_D (1+r)^{-1/2} dA ≤ 2π · 657.9. The integrals are from WBS §1; the weight bound uses (1+|y|) ≥ (1+r) on D, as WBS does.
- This gives 0.163 N₃ and 6.58 N₁.

### Result [PROVED, conditional on the WBS §1–§2 free-space numbers, which WBS marks PROVED]

  **τ_R ≤ 0.46 + 0.0049 + 0.163 = 0.628 · N₃   (k ≠ 0)**
  **τ_R ≤ 20.1 + 0.188 + 6.58 = 26.9 · N₁   (k = 0)**

These bounds are grid-independent. The only discretisation-dependent object is Λ = |m| itself, and that is exact for r^{-|m|} harmonics.

Consequence: WBS's "C_BS ≤ 2.6e3 + 142·τ_R/N" now closes, to C_BS ≤ 2.6e3 + 142·26.9 ≈ 6.4e3 in the k = 0 weight. That value is hopeless for Lip = 2(C_BS+1), which confirms the WBS recommendation to stay on §9.1.

Remark: the no-slip condition ∂_rψ = 0 at r = 1 is a solvability condition on ω. It was not used and is not needed for the upper bound.

## 2. Convention λ_e = ikΩ (read from code only) [VERIFIED by reading]
- orbit.py:60 `a.lam_e = 1j*k*Om; a.symbol()` — used by corb.py through `orbit.resid` (corb.py:71, 80, 83).
- orbit.py:68 `F = ... - adv - 1j*k*Om*O[k]`, so ∂_t ↔ +ikΩ, i.e. ω = Σ ω_k e^{ikΩt}. This is consistent with λ_e = ikΩ.
- ladjac.py:105 `a.lam_e = 1j*k*Om` and ladjac.py:166 `-1j*k*om[k]`, the analytic Jacobian used at corb.py:82.
- ladjac.py:148 and orbit.py:83 reset `lam_e = 0.0` for the k = 0 border.
- omann.py:18–19 `mu_of`: μ = sqrt(λ² + 2λλ_e), with λ = 1/(2ν) (omann.py:25). This is the Oseen ω-symbol from λ_e ω + ∂_x ω = νΔω, i.e. μ² = λ² + λ_e/ν.
- omann.py:47 and 61–71 give t = λ/μ = 1/sqrt(1 + 4νλ_e).
- The ψ row Λ = |m| is k-independent (GBC.md M2), as it should be.

corb.py itself contains no lam_e assignment. It inherits the convention from orbit.py and ladjac.py.

## Status
- Verified: the §9.1 reduction (τ_R not needed for Lip or the closing condition), the constants in §1 given the WBS inputs, and the code convention.
- Estimated or open: none within this item. The only open point is the tail-lemma caveat in §0.
