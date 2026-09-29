# ASM_G0LB: lower bound for η_coup (asm_g0lb_, round 1, awaiting referee)
This is pure math. The only computation was asm_g0lb_consts.py, a few seconds of floating quadrature and closed-form evaluation. It is NOT interval-certified. There is no MORNING_RUNS entry.
Setting and notation follow ASM_ETACOUP §1 (whole-plane Lemma-2 model, row k = 1, r > R). X weights: W³|ω_k|, W²|∇ω_k|, W|v_k|, W = √(1+r)√(1+s). ν = 0.04, Ω = 0.3825, c₁ ≈ νΩ² = 5.85e-3.
T h = K_1 * 1_{r>R}[ (w̄₀·∇)h_ω  (advection, "A") + (h_v·∇)ω̄₀  (stretching, "S") ] (m = 0 column; the m = ±2 columns land in other rows, so they can only raise the norm).

## 0. Headline (changes the diagnosis)
The item asked for a lower bound built on a test function aligned with the wake and ∇ω̄₀, i.e. on the STRETCHING term. That term **cannot be saturated in X**. The M0·G₀ ≈ 860 figure (ASM_ETACOUP §4, ASM_OSCNORM §3) assumes that W|h_v| = ‖h‖ in the wake. But in the wake W ~ √r, while vorticity is charged W³ ~ r^{3/2}, so X-bounded velocities are about W² ~ r times smaller there (Prop. 2). The obstruction that survives, and can be proved, is the **ADVECTION term**: a Doppler shift of the resonance by the wake deficit, of size |w̄₀₁|/(νΩ) ≈ 6–9 at R = 200 (Prop. 3). So the verdict "Neumann on η_coup cannot close at R = 200" STANDS, but for a different reason and with a number about 100× smaller than 860.

## 1. Lemma 1 (dual lower bound; PROVED, trivial)
For every h ∈ X, h ≠ 0, and every x* with |x*| > R: η_coup,1 ≥ W³(x*)|(T h)_ω(x*)| / ‖h‖_X.
The same holds with a sup over x*, and with any lower-order component of the X_1 norm.

## 2. Prop. 2 (weight mismatch: the stretching term is not saturable; PROVED in the whole-plane model, B evaluated in floating point)
In the whole-plane model h_v = K_BS * h_ω. So |h_v(x)| ≤ ‖h‖_X·B(x), with B(x) := (2π)⁻¹∫ W(y)⁻³ |x−y|⁻¹ dy. B is finite because the angular integral of (1+s)^{-3/2} over a circle of radius r is O(r^{-1/2}).
Hence sup W|h_v| ≤ ‖h‖·min(1, W B), and the stretching part obeys
  η_S ≤ M0_1(R) · G̃₀(R),   G̃₀ := sup_{r>R} min(1, W B)·W²|∇ω̄₀|.
Proof: W³(x)|K*(h_v·∇ω̄₀)| ≤ ∫|K| (W³(x)/W³(y)) · (W B)(y) · W²|∇ω̄₀|(y), followed by the ASM_ETACOUP weight transfer (iii). ∎
Values on the axis (floating): W B = 0.58 (x = 50), 0.48 (100), 0.38 (200), 0.29 (400), decaying roughly like log x/√x.
The sharper point is about the resonant direction. A velocity with x₁-wavenumber Ω carries |h_v| ≲ |h_ω|/Ω. So resonant tests have W|h_v| ≲ ‖h‖/(W²Ω) ≈ ‖h‖/76 at x = 200, and non-resonant tests lose the 1/c₁ kernel gain (the gain is ≈ 1/Ω instead of 171).
Resonant stretching then gives at most about G₀/(W²Ω c₁) ≈ 3.9 at R = 200, before the lateral cancellation: ∂₂ω̄₀ has zero x₂-mean across the wake. This is INDICATIVE.
Non-resonant tests built from vorticity near the body (cheap in W³) reach the wake only as a multipole (W|h_v| ≲ 0.7/√x). They give about 0.7 G₀/(Ω√R) ≈ 0.2. This is INDICATIVE.
**Correction to ASM_OSCNORM Prop. B, last paragraph.** "A divergence-free velocity version has comparable norm" is false in X, because ω and v carry different weights (W³ vs W): the penalty is about W²Ω, not (1+Ω²)^{1/2}. Props. A and B themselves (scalar kernel) are unaffected.
**Consequence.** No test aligned with ∇ω̄₀ can prove η_coup ≳ 10². The stretching obstruction is NOT PROVABLE as stated and is probably O(1).

## 3. Prop. 3 (Doppler lower bound from the advection term; PROVED in the frozen-coefficient model)
Frozen model: w̄₀ ≡ −δ e₁ on the whole plane (δ > 0 is the deficit), and the S term is dropped (∇ω̄₀ ≡ 0).
Then K_1 T = −δ K_1 ∂₁ is a Fourier multiplier with symbol −iδξ₁/m(ξ), where m(ξ) = iΩ + ν|ξ|² + iξ₁. At ξ* = (−Ω, 0) we have m = νΩ², so |symbol| = δ/(νΩ).
A multiplier's L^p norm is at least the sup of its symbol modulus. With the wave packet h_ω = e^{−iΩx₁}φ((x−x₀)/L)/W³(x₀), where L → ∞ and |x₀| → ∞, as in ASM_OSCNORM Prop. B, this carries over to the weighted X → X_1 norms. The ∇h_ω and h_v components of ‖h‖ are O(Ω/W) and O(1/(W²Ω)) relative, so they are negligible. Result:
  η_coup,1 ≥ (δ/(νΩ))·(1 − o(1)).   ∎ (frozen model)
Mechanism: w̄₀₁∂₁ changes the transport speed from 1 to 1 − δ. That moves the Doppler resonance from x₁-wavenumber Ω to Ω/(1−δ). A Neumann series in w̄₀ about the speed-1 kernel is an expansion in δ/(νΩ), which is > 1 once δ > νΩ = 0.0153.

### Transfer to x̄. This is exactly the property of x̄ (G0 on the fitted solution) that is needed.
**(P)** There is a box D = [x_a, x_a + L] × [−b, b] ⊂ {r > R}, with L ≥ several multiples of 1/c₁ (L ≳ 500) and b ≳ 1/Ω (≈ 2.6, ideally ≥ the wake width σ = √(2νx) ≈ 4 at x = 200), such that on D:
 (P1) −w̄₀₁ ≥ δ (a uniform lower bound on the mean-wake velocity DEFICIT);
 (P2) |w̄₀₂| and |∂w̄₀| are small compared with δ over the scale 1/Ω, and W²|∇ω̄₀| ≤ G on D, so that the S term can be subtracted by Prop. 2.
Under (P), Lemma 1 with the packet localized in D gives
  η_coup,1 ≥ δ_eff/(ν_eff Ω) − (Prop.-2 S bound) − (envelope and cutoff errors),
where ν_eff Ω² = ν(Ω² + O(b⁻²) + O(L⁻²)) and δ_eff is the deficit averaged against the packet profile.
(P) is a property of x̄ in the far wake, NOT something G₀ = sup W²|∇ω̄₀| captures. It needs the deficit ū₀ − e₁ and not the vorticity gradient.

### Numbers (ESTIMATE; Oseen wake with F_D = 1.4 in place of x̄)
- δ = A₀(R) = F_D/(2√(πνR)) gives δ/(νΩ) = 9.1 (R = 200), 4.1 (R = 1e3), 1.0 (R ≈ 1.7e4).
- With the lateral loss (packet width σ_p = the wake width, profile average 1/√2): 5.8 (R = 200), 2.8 (R = 1e3), 0.7 (R = 1.7e4).
- The resonant S term, ≲ 3.9 before cancellation (§2), could add or subtract. The sign is fixed only by x̄'s profile.
So η_coup,1 ≳ 2–9 at R = 200 is the honest range. This is ≥ 1 with a margin, but it is NOT proved for x̄. The margin is eaten by the frozen-coefficient errors, because b is marginal: the wake width 4 is only ≈ 1.5/Ω.

## 4. Status
| piece | status |
|---|---|
| Lemma 1 (dual lower bound) | PROVED |
| Prop. 2 (X weight mismatch caps the stretching; W B values) | PROVED in whole-plane model; W B floating |
| "η ≈ 860 via the ∇ω̄₀ stretching" | NOT PROVABLE; the stretching test can reach only O(1–4) (INDICATIVE) |
| Prop. 3 Doppler lower bound δ/(νΩ) | PROVED (frozen-coefficient model) |
| η_coup,1 ≥ 1 for x̄ at R = 200 | ESTIMATE (2–9). It needs (P) on x̄, plus an evaluation of Lemma 1 on a packet in D. |
| exterior/DtN transfer (as ASM_ETACOUP caveat a) | MISSING |
Recommendation (consistent with ASM_OSEENDTN): the part to move into the exterior operator is the TRANSPORT (ū₀·∇), because that is where the provable obstruction sits. Once transport by ū₀ is inside L♯, the remaining stretching (h_v·∇)ω̄₀ is the ε_k term. By Prop. 2 it is much smaller in X than the old G₀ figures suggested, which is good news for ASM_OSEENDTN's ε_k.
Why no MORNING_RUNS entry: evaluating Lemma 1 on x̄ (a single 2-D quadrature of K_1 against a packet times x̄'s deficit) would turn the estimate into a proof. I am NOT absolutely sure it clears 1 once the lateral and envelope errors are bounded rigorously (b is marginal). By the standing rule, I keep attacking the gap mathematically.
