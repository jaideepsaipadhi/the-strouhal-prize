# 429 — C_S in closed form (Bessel K): sup ρ = 0.5168, half-plane limit exactly ½; C_S ≤ 1.232 (pressure/Laplacian part)

Status 2026-11-19. Closed form DERIVED; evaluated with mpmath (20–30 digits) on a grid (m ≤ 16384, k ∈ [60, 1e5]); tail bounds (m, k → ∞) OWED for rigour.
Script cs_closed.py. Replaces 396's finite differences (which were 1–4 % high at large m from grid error).

## Derivation (mode m ≥ 1, λ = ikΩ, α = √(λ/ν), Re α > 0)
- Vorticity form (λ − νL_m)ω = q (q = curl g), ψ = Δ⁻¹ω, no-slip ψ = ψ′ = 0 at r = 1 ⇔ ∫₁^∞ s^{1−m}ω_m ds = 0 (Quartapelle integral condition).
- ω = ω_D + A K_m(αr), ω_D = Dirichlet resolvent (ω_D(1) = 0) ⇒ ω(1) = A K_m(α), A = −⟨ω_D, s^{−m}⟩/D,
  **D = ∫₁^∞ s^{1−m}K_m(αs) ds = K_{m−1}(α)/α** (from d/dt[t^{1−m}K_{m−1}] = −t^{1−m}K_m).
- ⟨ω_D, s^{−m}⟩ = ⟨q, h⟩ with the adjoint h = (r^{−m} − K_m(ᾱr)/K_m(ᾱ))/λ̄ (h(1) = 0, since L r^{−m} = 0), and ⟨q, h⟩ = ⟨g, curl h⟩ (boundary term vanishes) ⇒
  **sup_g |ω_m(1)|²/‖g‖² = |K_m(α)|²‖∇h‖²/|D|²**, ‖∇h‖² = ⟨−Lh, h⟩ = ν⁻¹Re ∫ K̂ conj(h) r dr with two closed-form integrals:
  ∫₁^∞ K̂ r^{1−m} = K_{m−1}(ᾱ)/(ᾱK_m(ᾱ)), ∫₁^∞ r K_m(ᾱr)K_m(αr) dr = Lommel boundary term at r = 1.
- ρ(m, k) = ν²·2π m |ω_m(1)|²/‖g‖² — everything is Bessel K at α, ᾱ (orders m − 1, m, m + 1). Checked against 396's FD: 0.02953 vs 0.0297 (m 1), 0.5084 vs 0.512 (m 32).

## Values (ν = 0.04, Ω = 0.3825)
| k | 60 | 80 | 120 | 200 | 400 | 1000 | 1e4 | 1e5 |
|---|---|---|---|---|---|---|---|---|
| max_m ρ | **0.5168** (m 48) | 0.5135 | 0.5103 | 0.5076 | 0.5046 | 0.5026 | 0.50045 | 0.50006 |
- Decreasing in k, tending to **exactly ½** (the half-plane Stokes-layer value); for fixed k, ρ rises in m to a maximum near m ≈ |α|·const and then decays to ½ from above.
- ⇒ ν‖∇p‖ ≤ √0.5168‖g‖ = 0.719‖g‖, ν‖Δu‖ ≤ √(1 + 0.5168)‖g‖ = **1.232‖g‖**; with 396's 2ν‖∇u‖ term, C_S ≈ 1.29 (k_c = 60).
## Owed for an arb C_S
(a) the half-plane limit ρ → ½ as a lemma (explicit half-plane formula) with a curvature correction bound ρ ≤ ½ + C/|α|; (b) arb evaluation of the finite box
(acb Bessel K) for |α| below the threshold where (a) takes over. Both are 1-D, explicit; no PDE solve remains.
