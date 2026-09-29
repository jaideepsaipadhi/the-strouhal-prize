# ASM_OSCNORM: can an oscillation-adapted norm shrink K_1* to about 1/(kΩ)? (asm_oscnorm_, round 1, awaiting referee)
This is pure math. The only computation was a few seconds of floating-point 1-D quadrature for the envelope estimate in §3; it is NOT interval-certified. There is no MORNING_RUNS entry.
Notation follows ASM_ETACOUP: L_k = ikΩ − νΔ + ∂₁, K_k = L_k⁻¹, c_k = Re κ_k − 1/2ν ≈ νk²Ω². With ν=0.04 and Ω=0.3825: 1/c₁ = 171, 1/c₂ = 42.9, 1/c₃ = 19.2.

## 1. Proposition A (no-go for translation-invariant norms; PROVED)
The symbol of L_k is m(ξ) = ikΩ + ν|ξ|² + iξ₁. At ξ* = (−kΩ, 0), m(ξ*) = νk²Ω², the real minimum of |m| (it matches c_k to leading order). On L^p (1 ≤ p ≤ ∞), and on any Sobolev/Besov space with the same derivative count on both sides, a Fourier multiplier has operator norm ≥ sup|1/m| ≥ 1/(νk²Ω²).
So NO translation-invariant norm gives ‖K_k*‖ ≈ |∫K_k| = 1/(kΩ). The mean ∫K_k = 1/m(0) is only the ξ=0 value of the symbol.
Mechanism: this is a Doppler (Taylor frozen-flow) resonance. The field e^{i(kΩt − kΩx₁)} is carried at unit speed with no change in phase along the characteristics x₁ − t = const. Integration by parts in time or along streamlines of e₁ therefore gains nothing on this mode. Only viscosity damps it, at rate νk²Ω².

## 2. Proposition B (weighted norms do not help; PROVED for the free kernel)
Let W be any weight with W(x+z)/W(x) → 1 uniformly for |z| ≤ L as |x| → ∞, which covers all polynomial weights used here (W³, W², W). Then
‖K_k*‖_{W-weighted L^p} ≥ 1/c_k·(1 − o(1)) − (tail).
Proof sketch: use the wave packet h = e^{−ikΩx₁}φ((x−x₀)/L), with L ≫ 1/c_k and |x₀| → ∞. K_k*h = e^{−ikΩx₁}(K̃*φ_L), where K̃ has symbol 1/(ν|ξ−kΩe₁|²·… ) = 1/(νk²Ω² + iξ₁(1−2νkΩ) + ν|ξ|²). This is ≈ 1/c_k on the slowly varying envelope. The weight ratio across the packet tends to 1. ∎
A divergence-free velocity version (h_v = ∇^⊥(e^{−ikΩx₁}χ)) has comparable norm, because Ω = 0.38 is a low frequency, so an X norm with one derivative penalises it only by a factor of order (1+k²Ω²)^{1/2}. The ACTUAL orbit's harmonic ω̄_k in the wake has exactly this form (vortex street advected at about unit speed), so the resonant direction is physical and cannot be excluded by the choice of norm.

## 3. Best case for η_coup: resonance times envelope (INDICATIVE)
The only gain left over the ASM_ETACOUP bound M0·G₀ comes from G(y) = W²|∇ω̄₀| decaying along the finite upstream envelope. A transport-adapted estimate replaces the sup of G times ‖K‖_{L¹} with
  η_k(R) ≈ sup_x x^{3/2} ∫_R^x e^{−c_k(x−y)} G(y) y^{−3/2} dy,   G(y) = 24.7 y^{−1/2} (Oseen wake, F_D≈1.4).
This is sharp up to O(1) by Prop. B applied to the stretching term (h_v·∇)ω̄₀ with a resonant h_v.
Values from asm quadrature, floating point:
| R | k=1 | k=2 | k=3 |
|---|---|---|---|
| 50 | 766 | 156 | 66 |
| 100 | 477 | 105 | 46 |
| 200 | 311 | 73 | 33 |
| 1e4 | 42 | 10.5 | 4.7 |
| 1e6 | 4.2 | 1.06 | 0.47 |
| 1.8e7 | 1.00 | 0.25 | 0.11 |
So even the BEST oscillation- and transport-adapted norm leaves η_coup,1 ≈ 3e2 at R = 200, which is only about 1.6× below the sup-norm M0·G₀ ≈ 860. Since a_R ≥ 1, η_coup·a_R < 1 needs R ≈ 2e7. The ASM_ETACOUP §4 threshold (1e7–1e8) is confirmed.

## 4. Verdict
- η_coup·a_R < 1 at R ≤ 200 is NOT FEASIBLE in any norm: this is PROVED for translation-invariant norms (Prop. A) and for polynomially weighted norms against the free kernel (Prop. B). The quantitative size (§3) is INDICATIVE, because it rests on Oseen asymptotics for ∇ω̄₀ and not on x̄.
- The "|∫K_1| ≈ 1/(kΩ)" idea fails because of the resonance at ξ₁ = −kΩ. The oscillation-average gain holds only on data with no x₁-wavenumber near kΩ, and the orbit's own wake harmonics sit exactly there.
- Consequence: the mean-wake stretching must be put INTO the exterior operator. Invert L_k + (·_v·∇)ω̄₀ + (w̄₀·∇) exactly, via the Oseen-wake-linearized DtN, and bound the resulting operator's own resolvent, rather than treating it perturbatively. This is the ASM_ETACOUP recommendation, now with a no-go proof for the norm-change alternative. A second option is to move R into the far region where G₀(R)/c₁ < 1, which means R ≈ 2e7 and is infeasible.
- MISSING: a rigorous version of §3 with x̄-derived G, and the exterior-with-DtN transfer. Neither is needed for the negative verdict.
