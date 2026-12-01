# 674 — Lemma C (weighted transport coercivity), Lemma G (one-way gluing), and the reduction of b to a small inner certificate

## Lemma C (proved)
Let D ⊂ ℝ², b a divergence-free field on D, φ with |∇φ| ≤ 1 and b·∇φ ≥ c > 0 on D, ω ∈ ℝ, ν > 0, and
L v = iωv + b·∇v − νΔv for v ∈ H¹₀(D) (or v decaying, D = ℝ²). Put w = e^{−αφ}, α > 0, ‖v‖²_w = ∫ w|v|².
Then for every v,
  Re⟨Lv, wv⟩ ≥ γ(α)‖v‖²_w,  γ(α) = αc/2 − να²/4,
hence ‖L⁻¹‖_{w→w} ≤ 1/γ(α), maximal at α = c/ν with γ = c²/(4ν).
*Proof.* The iω term is imaginary. For advection, Re∫(b·∇v)wv̄ = ½∫b·∇|v|²w = −½∫|v|²div(bw)
= −½∫|v|² b·∇w = (α/2)∫(b·∇φ)w|v|² ≥ (αc/2)‖v‖²_w (no boundary terms in H¹₀).
For diffusion, Re∫(−Δv)wv̄ = ∫w|∇v|² + Re∫v̄∇w·∇v ≥ ∫w|∇v|² − α∫w|v||∇v| ≥ −(α²/4)‖v‖²_w by Young.
Add the two, then Cauchy–Schwarz in the w-inner product. ∎
**Corollary C′.** If P is bounded with ‖P‖_{w→w} ≤ p < γ(α), then ‖(L+P)⁻¹‖_{w→w} ≤ 1/(γ(α) − p). On a region
where φ ranges over an interval of length ℓ, the unweighted norm is within e^{αℓ/2} of the weighted one.

## Lemma G (one-way gluing, proved; 659 in lemma form)
For J = [[A, C],[D, B]] with A, B invertible, X = B⁻¹DA⁻¹ and ρ = ‖A⁻¹CB⁻¹‖·θ⁻¹ < 1 in the norm max(‖x‖, θ‖y‖):
‖J⁻¹‖ ≤ max(‖A⁻¹‖, ‖B⁻¹‖ + θ‖X‖)/(1 − ρ).
*Proof.* Block elimination. (I + A⁻¹CB⁻¹·(−D A⁻¹ … )) is a Neumann series in the feedback; the triangular part is
bounded row by row in the θ-max norm. ∎

## Where Lemma C applies in the cylinder flow (Re = 50, ν = 0.04), φ = x
c = inf u_x. P = production v ↦ u_v·∇Ω_b (Biot–Savart), so p ≲ |∇Ω_b|·(local Biot–Savart constant, ~ wake width).
| region | c (inf u_x) | |∇Ω_b| ~ d/b² | best γ at ℓ-budget e^{αℓ/2} ≤ 100 | C′ closes? |
|---|---|---|---|---|
| upstream/lateral, r ≥ 12 | ≥ 0.9 | ≲ 1e-3 | ≥ 0.04 | yes |
| wake, 12 < x < 50 | ≥ 0.6 | 0.24 → 0.03 | ≈ 0.03 | **no** (convectively unstable near wake) |
| wake, x ≳ 60–100 | ≥ 0.8 | ≲ 0.02 | ≈ 0.03–0.04 | yes / marginal |
The failure for 12 < x < 50 is physical: the near wake is convectively unstable at Re = 50, so no transport
coercivity can hold there. That region amplifies, and its gain must be computed. Lemma C cannot remove it.

## The reduction (proved modulo the certified numbers)
b ≤ Lemma G applied to: inner block A = linearization on Ω_in = {r ≤ 12} ∪ wake strip [0, 60] × [−6, 6]
(certified, harmonic-balance via 672's mean-flow splitting), outer block B = everything else (Lemma C′ where it
applies, plus the far-field certificates 638–646 on the wake beyond 60), and the one-way coupling measured as
in 657/662.
Size of Ω_in per harmonic: disc r ≤ 12 with m ≤ 4r (≈ 97 modes × 60 radial ≈ 6e3) plus a strip at h = 0.25
(240 × 48 ≈ 1.2e4), total ≈ 2e4 complex per harmonic, versus 2.8e5 for the full HB. With 672's splitting, only
single-harmonic blocks of ≈ 2e4 are factored: within this machine's reach.
What is NOT reduced: the convective gain through 12 < x < 60 and the absolute-instability core (r ≲ 5). Those are
the genuine physics of the shedding, and they stay in a finite certificate.
