# 740 — No closure redesign needed: in vorticity L² the boundary artefact disappears. Switch the NK state norm from velocity L² to vorticity L².

## Why vorticity L²
The Oseen closure (574) is a vorticity Robin condition, ω_r = λ(cos θ − 1)ω with λ = 1/2ν, imposed weakly. Its boundary term in the
enstrophy identity is ν∮ω ω_r = νλ∮(cos θ − 1)|ω|² ≤ 0, so it is dissipative **in enstrophy**. 739's trace mechanism lives in the
velocity/ψ energy, where a thin sheet has small E but a large trace. In ‖ω‖ that sheet is large, so there is nothing to amplify.

## Vorticity Gram (mT.py, NORM=W)
The Gauss weights are recovered from the export: Pw[n,q] = φ_n(r_q)·w_q·r_q. They agree across n to 2e-16, and Σ w_q r_q = 1151.5 =
(48² − 1)/2. Then ω_q = −(ψ″ + r⁻¹ψ′ − m²r⁻²ψ)(r_q) from the stored Bd profiles, and G_W,m = w_m Ωᵀ diag(w r) Ω.

| map | gain in velocity L² (E) | gain in vorticity L² |
|---|---|---|
| 1 step (s₀ = 0) | 14.4 | **1.076** |
| 9 steps | 18.4 | **1.69** |
| full period (s₀ = 0) | 18.0 | **8.24** (2nd 6.47) |
The one-step artefact is gone: 1.08 is the physical rate. The full-period 8.2 is genuine transient amplification of vorticity by the
wake's strain, and it grows smoothly with time. So m̃_W ≥ 8.24. The other start times are needed; the profile is expected to be smooth
and peak at s₀ = 0.

## What changes in the proof
- **State norm.** Everything (Ψ, b, Z₁, Z₂, M_T) is measured in ‖ω‖_{L²(disc)} instead of velocity L². The dense run measures in G_W, which is
  block-diagonal, so the inverse in Lanczos is cheap, unlike G_K (737).
- **Y one level up.** Residuals must be measured in H⁻¹ of the vorticity residual, ‖∇Δ⁻¹r‖, instead of ‖Δ⁻¹r‖.
  - Strip 48–150 (whm1.py): **1.16e-5** (was 1.24e-5 in the old V′). The residual is long-wave, so there is no loss.
  - Disc (1.52e-5) and gluing (2.58e-5): to be re-measured at the new level. The gluing correction varies on the d = 4 shell, so ∇ should
    cost ≲ 1×. The disc residual's boundary-layer content is the risk.
- **Z₂ (532) in vorticity L².** The quadratic term is −u·∇ω. Then ‖u·∇ω‖_{H⁻¹} ≤ ‖u‖₄‖ω‖₄ ≤ c‖ω‖^{3/2}‖∇ω‖^{1/2} (2D: ‖u‖₄ ≲ ‖ω‖_{4/3}
  locally, plus Ladyzhenskaya). Route C's duality/dissipation form carries over, with Γ = sup ν∫‖∇ω‖²/‖ω₀‖².
- **Lemma S / M_T (704).** Redo with m̃_W. Gap factor: the vorticity energy growth rate is the same strain bound, 1.05, so with 16 starts
  M_T,W ≲ 8.3·2.9 ≈ 24.
- **Budgets b, Z₁, Z₂, Y.** These have to be recomputed together in the new norm. Ratios matter, not absolute values.

## Status
The redesign the user approved turned out unnecessary. The boundary closure is fine in the norm it was built for. The cost is re-measuring
the disc and gluing parts of Y at one level higher, which is cheap here, and running the dense constants in G_W.

## Y at the new level (vorticity H⁻¹ of the residual)
| piece | old (V′ = ‖Δ⁻¹r‖) | new (‖∇Δ⁻¹r‖) |
|---|---|---|
| strip 48–150 | 1.24e-5 | **1.16e-5** (whm1.py) |
| gluing, orbit velocity (‖∇h‖ of the ψ-level residual h) | 2.39e-5 | **1.59e-5** (glue3.py) |
| gluing, production + ν terms | 1.9e-6 | ≲ 2e-6 (same order) |
| disc (yest48: radial η, m-tail, k-tail) | 1.52e-5 | **not yet**: yest48's duals are V′ (Green solve h with ‖g‖_{V′} ≤ ‖h‖) |

The disc is the open piece. Its dominant part is the k-tail at |m| ≥ 3 (8.9e-6 in V′). The H⁻¹/V′ ratio for an angular mode is
≈ |ξ| = √(m²/r² + k_r²). That is ≲ 1 at large r for low m, but up to m/r_c near the cylinder for high m, so the disc Y could rise by
2–5×. yest48 needs its KTW/CIEXACT duals redone with ‖∇h‖ (h is already computed: Green solve plus one derivative). That is the next step.
