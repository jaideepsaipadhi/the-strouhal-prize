# ASM_DTNOM — Ω-derivatives of the k≠0 Oseen DtN maps, and the r=R near-field (item asm-lip-dtn-omega-bounds)

Pure mathematics. The only computation was a few seconds of closed-form evaluation (asm_dtnom_consts.py, asm_dtnom_consts2.py). No MORNING_RUNS entry.
Notation: ν = 0.04, R the DtN radius, σ = 1−cosθ ∈ [0,2], s = x₁−r, ρ = r−x₁ = −s, p = x₁+r, L₀ = ∂₁ − νΔ (real, steady).
Weights: the trace weight is W(R,θ)³ = (1+R)^{3/2}(1+Rσ)^{3/2} (isotropic, ASM_LIPSCHITZ §4 recommendation), in and out. Also the capped Ŵ from ASM_WRES.
ASM_LIPSCHITZ §4 gives the representation. Let ω = ω_k[g] be the decaying solution of (ikΩ + L₀)ω = 0 in r > R with ω = g on r = R. Then
  ∂_Ω Λ_k g = ∂_r w₁|_R, where (ikΩ+L₀)w₁ = −ikω and w₁|_R = 0,
  ∂²_Ω Λ_k g = ∂_r w₂|_R, where (ikΩ+L₀)w₂ = −2ik w₁ and w₂|_R = 0.

## 1. Three lemmas, all PROVED (standard)
- **K (Kato).** If (ikΩ+L₀)w = f, then L₀|w| ≤ |f| in the distributional sense. Reason: νΔ|w| ≥ Re(w̄Δw)/|w|, and Re(w̄·ikΩw)/|w| = 0. The bound is independent of Ω and of the sign of k.
- **MP (maximum principle).** Suppose U is a subsolution of L₀ on {r > R} with U → 0 at ∞, V ≥ 0 is a supersolution, and U ≤ V on r = R. Then U ≤ V. Apply the classical maximum principle on R<r<ρ₀ and let ρ₀ → ∞. V may grow at infinity.
- **B (boundary gradient).** If |w| ≤ V and w = V = 0 on r = R, then |∂_r w(R,θ)| ≤ ∂_r V(R,θ). Proof: divide |w(R+h)| ≤ V(R+h) by h.

**Consequence.** The bounds below hold for **every real Ω and every k ≠ 0**. The sup over the ball Ω ∈ [Ω̄ ± r] is therefore automatic.

## 2. Algebra of the barriers (exact identities, checked by hand)
- ∇p·∇s = 0 (parabolic coordinates). |∇p|² = 2(2−σ), |∇s|² = 2σ, Δp = −Δs = 1/r, ∂₁p = 2−σ, ∂₁s = σ.
- E = e^{γs} gives L₀E = γE[σ(1−2νγ) + ν/r] ≥ 0 when γ ≤ 1/2ν.
- f(ρ) = (1+ρ)^{-a} gives L₀f = σ|f'|(1 − 2ν(a+1)/(1+ρ)) + ν|f'|/r ≥ 0 when 2ν(a+1) ≤ 1.
- m(r) = 1 − e^{−μ(r−R)} with νμ = 1+δ gives L₀m ≥ μe^{−μ(r−R)}(δ − ν/R).

## 3. Λ′_k: PROVED, Λ′_k ≤ C′·k
From K: L₀|ω| ≤ 0 and L₀|w₁| ≤ k|ω|.

**(a) Power family.** Let C = ‖g‖(1+R)^{-3/2}. Then S = C f(ρ) with a = 3/2 is a supersolution. It equals ‖g‖W^{-3} **exactly** on r=R, because ρ = Rσ there. By MP, |ω| ≤ S.
Take G = (p+τ)f + η(1+ρ)^{-1/2} with η = 2/(1−3ν). Then
  L₀G ≥ f[(2−σ) − ν/r] + σ·η|g'|(1−3ν) + ην|g'|/r ≥ 2f,
using |g'| = f/2. Set V = (kC/2)·m·G. Using ∂_rG ≤ (2−σ)f ≤ 2f and G ≥ (τ+η)f:
  L₀V ≥ kC f[m + (μ/2)e^{−μ(r−R)}((τ+η)(δ−ν/R) − 4ν)] ≥ kCf ≥ k|ω|,
provided μ((τ+η)(δ−ν/R) − 4ν) ≥ 2. By MP and B:
  W³|∂_Ω Λ_k g| ≤ ‖g‖·k·(μ/2)[R(2−σ) + τ + η(1+Rσ)].
This is linear in σ, so its maximum is at σ=2 (upstream): C′ = (μ/2)(τ + η(1+2R)). The best τ gives **C′ = 5.95e3 (R=100), 1.17e4 (R=200)**. These values come from a closed form whose maximum sits at an endpoint, so the numbers are rigorous up to rounding.

**(b) Exponential family.** Take S_β = c_β e^{βs}, with c_β = max_u e^{βu}/W³(u), τ = 2/(β(1−2νβ)), and V = (kc_β/2)m(p+τ)e^{βs}. This gives
  ∂_rV(R) = (kc_β/2)μ(R(2−σ)+τ)e^{−βRσ}.
This family is good upstream: 13.3k at σ=2.

**Combined.** Every valid V bounds |w₁|, so the pointwise minimum over both families is also a bound: **Λ′_k ≤ 5.2e3·k (R=100), 1.04e4·k (R=200)**. The maximum sits at σ ≈ 1.55. It was found by a grid search over σ, so this number is INDICATIVE. The rigorous number is the one in (a).
- Capped Ŵ (h=1), exponential family only: Λ′_k ≤ 2.1e4·k (R=100) and 4.1e4·k (R=200). Grid, INDICATIVE.
- Downstream (σ=0) the bound is ≈ μR ≈ 2.7e3·k, while the frozen symbol predicts ≈ k. The factor R is **structural**. Kato cannot see the dispersive downstream decay e^{−νk²Ω²x} of ω_k, because the phase-rotation terms cancel exactly (checked for every phase e^{−iηx₁}). So the source k|ω| is not decaying along the axis, and V grows like x₁.

## 4. Λ″_k: PROVED formula, grid value
L₀|w₂| ≤ 2k|w₁| ≤ 2kV₁ ≤ k²c_β qE, with q = p+τ. With the same τ = 2/(γ(1−2νγ)) and a = 1−2ν/τ:
  L₀(q²E) = E[(2−σ)(2q−4ν) + q²γσ(1−2νγ) + (νq/r)(qγ−2)] ≥ 4a·qE.
Set V₂ = (k²c_β/4a)·m·q²E. This is valid if μ(τ(δ−ν/R) − 8ν) ≥ 4a, using ∂_r(q²E) ≤ 4qE. Then
  ∂_rV₂(R) = (k²c_β/4a)μ q(R)² e^{−βRσ}.
Minimizing over β on a grid gives **Λ″_k ≤ 1.64e7·k² (R=100, W³), 1.47e8·k² (R=200); capped Ŵ: 5.9e6·k² and 2.4e7·k²**. These are grid evaluations of a proved formula (INDICATIVE value).
The power family does **not** work at second order: its upstream source ~ρ^{-1/2} is not integrable along the upstream streamlines.
Effect on Lip: the term is r·Σρ^kΛ″_k|ω̄_k|_{X} ≲ 1.6e7·r·‖ω̄‖. This is harmless for r ≲ 1e-8.

## 5. M′_k, M″_k: NOT closed. Reduction and obstruction
- The ψ-row has ∂_Ω M_k g = ∂_r χ|_R, where −Δχ = w₁ in r>R and χ|_R = 0. With the exterior Poisson kernel,
  |∂_Ω M_k g(θ)| ≤ ∫_{|y|>R} (|y|²−R²)/(2πR|x−y|²)·|w₁(y)| dy.
  For large |y| this behaves like (2πR)^{-1}∫|w₁|. So M′_k needs a **weighted L¹ bound on w₁**, and M″_k needs one on w₂.
- The Kato barrier V₁ grows like x₁ on the wake, so ∫V₁ = ∞. **Kato cannot bound M′ at all.** A dispersive estimate is required:
  |ω_k| ≲ e^{−c k²x₁}(…) on the wake, with c ≈ νΩ² (true decay rate Re(1−√(1+4iνkΩ))/2ν).
- Candidate route (not done): use the exact form ω = e^{x₁/2ν}Σ_m c_m K_m(κ_k r)e^{imθ}. Its Ω-derivative is explicit, and an L¹ bound follows from Bessel asymptotics with |arg κ_k| > 0. Interval Bessel values would be a small computation. It is **not** proposed, because it is not yet certain to close the gap: the m-sum conditioning is e^{±R cosθ/2ν}.
- Design alternative: impose the ψ-closure through the velocity trace instead of the exterior Biot–Savart. This is not analyzed.

## 6. Near-field for L_ext at r=R
- ASM_K0 (M3) already gives K_near(R) = (2π)⁻¹·2w(1+log(1/(c₁w))) for the **velocity-level** kernel |z|⁻¹, valid at r = R. The claimed "log divergence" in ASM_LIPSCHITZ §6 is an artifact of the 1-D ray bound ∫ds/(s−R); in 2-D, |z|⁻¹ is locally integrable. I reuse that result and do not duplicate it. I checked the rectangle integral: ∫₀^h asinh(h/d)dd = h(asinh1 + √2 − 1) = 1.2956h. So the velocity/ψ-row part is **closed**, subject to the ASM_K0 referee.
- **Remaining genuine gap**: the ω-rows (ω and ∂_rω traces) need ∇𝔈 ~ |z|⁻² (and |z|⁻³ for ∂_rω). ∇𝔈 * F is a log-CZ integral, so it needs a Hölder seminorm [F]_α. Moving the rows inward does **not** separate sources from rows, because the forcing region must start at the row radius for the exact exterior representation. If a separation d is imposed anyway, the strip bound is ∫_{|z|≥d, strip w}|z|⁻²dA ≤ 4w/d (PROVED: split |s|<d and |s|>d). Status: MISSING. It needs [F]_α from the X gradient control (W²|∇ω| gives ∇²ψ only through CZ).

## 7. Status
| item | result | status |
|---|---|---|
| Λ′_k (W³ in/out) | ≤ 5.95e3·k (R=100), 1.17e4·k (R=200), all Ω | PROVED |
| Λ′_k combined | ≤ 5.2e3·k / 1.04e4·k | grid, INDICATIVE |
| Λ′_k (capped Ŵ) | ≤ 2.1e4·k / 4.1e4·k | grid, INDICATIVE |
| Λ″_k | ≤ 1.64e7·k² (W³), 5.9e6·k² (Ŵ), R=100 | formula PROVED, value grid |
| M′_k, M″_k | need a weighted L¹ bound on ∂_Ωω_k; Kato is impossible | MISSING, obstruction proved |
| L_ext near field, velocity level | via ASM_K0 K_near | closed (reuse) |
| L_ext near field, vorticity/gradient level | needs [F]_α | MISSING |

**Consequence for assembly.** In the recommended row weight, sup_k Λ′_k/(1+k) is ≈ 3e3–6e3, not the ≈1 of ASM_LIPSCHITZ §4. Lip is then ~1e4 unless the DtN rows are down-weighted by a factor ~1e-4 in Y, and that factor costs the same in ‖A‖ on those columns. The ≈1 estimate is only a symbol heuristic. The sharp truth probably lies between the two, but the rigorous number today is 6e3.
