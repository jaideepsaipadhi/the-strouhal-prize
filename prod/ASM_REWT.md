# ASM_REWT — DtN row reweighting vs Lip/||A|| (item asm-lip-dtn-reweight)
Pure math. The only computation was a closed-form evaluation taking under 1 s (asm_rewt_consts.py). No MORNING_RUNS entry.

## 1. Setup
Y_μ is ASM_YNORM's Y, with the k≠0 DtN ω-row group (Y4) multiplied by μ_k > 0. Write
α = ‖A restricted to all other row groups‖_{Y→X} and β_k = ‖A restricted to the Y4 row k‖ (at μ = 1).
L_k = Λ′*_k/|k|, the ℓ₁ ingredient. Y is an ℓ¹-sum of row groups, so ‖A‖_{Y_μ→X} = max(α, sup_k β_k/μ_k) exactly.

## 2. Theorem R (PROVED, elementary)
(a) Invariance. A_μ = A D_μ⁻¹ and F_μ = D_μ F. So Y₀ = ‖A F‖_X and Z₀ = ‖I − A DF‖_X do not depend on μ. Only Z₂ changes.
(b) Optimal weight. Lip_μ = 1 + m₁ + sup_k μ_k L_k (the c·d monomial; the other coefficients do not grow with μ). Then
  P(μ) = ‖A‖_μ·Lip_μ ≥ α(1+m₁) + sup_k β_k L_k =: P*,
with equality at μ_k* = β_k/α (take the "max" branches equal). Proof: if β_k/μ_k ≤ α for all k, then P ≥ α(1 + m₁ + μ_k L_k) ≥ α(1+m₁) + β_k L_k. Otherwise some β_j/μ_j > α, and then P ≥ (β_j/μ_j)(1 + m₁ + μ_j L_j) ≥ α(1+m₁) + β_j L_j. Taking the sup over k finishes the proof.
(c) Equivalence with a direct Z₂. For ANY μ, splitting A by row group gives
  ‖A(DF(x)−DF(x̄))‖ ≤ α·Lip_rest + sup_k β_k L_k (+ β-weighted ℓ₂ and m-terms).
So reweighting is exactly the blockwise Z2_direct of asm_nk_check3.py. Recommendation: keep μ = 1 and feed Z2_direct = α(1+m₁) + sup_k β_k L_k. This avoids fixing μ before A is known.
(d) Consequence. No choice of DtN row weight can do better than P*. The rigorous Λ′ enters Z₂ only through the product β·L. The gain over μ = 1 is P(1)/P* ≈ α(1+L)/(α+βL), which is about 1e2–1e3.

## 3. L in the ADOPTED weight Ŵ (h=1). NEW, PROVED
The rigorous 5.95e3·k of ASM_DTNOM is in the ISOTROPIC W³ trace weight, but X and Y use the capped Ŵ (ASM_WNORM: one weight everywhere). Naive conversion costs max W³/Ŵ³ on r = R, which is (201/2)^{3/2} ≈ 1.0e3. That gives about 6e6·k, which is useless.
Direct barrier, single exponential family with β = b/R:
- S = c·e^{βs}, with c = ‖g‖(1+R)^{-3/2}·max(e^{2b}/2^{3/2}, e^{b/R}). S ≥ ‖g‖Ŵ⁻³ on r = R, because Ŵ³ = 2^{3/2}(1+R)^{3/2} for Rσ ≥ 1 and Ŵ³ ≥ (1+R)^{3/2} otherwise. L₀S ≥ 0 because β ≤ 1/2ν.
- G = (p+τ)e^{βs}. L₀G = E[(2−σ) − ν/r + (p+τ)β(σ(1−2νβ) + ν/r)] ≥ 2E once τβ(1−2νβ) ≥ 1, using ∇p·∇s = 0. Also ∂_rG ≤ (2−σ)E, since ∂_r s = −σ.
- V = (kc/2)·m·G. With m from ASM_DTNOM §2, L₀V ≥ kS when μ(τ(δ−ν/R) − 4ν) ≥ 2. Kato, MP and B then give
  Ŵ³|∂_ΩΛ_k g| ≤ ‖g‖·k·2^{3/2}·max(e^{2b}/2^{3/2}, e^{b/R})·(μ/2)(2R+τ).
  (The output factor uses Ŵ³ ≤ 2^{3/2}(1+R)^{3/2}, e^{−bσ} ≤ 1 and R(2−σ) ≤ 2R.)
- The best b is ln(2^{3/2})/2 = 0.52: **L = Λ′_k/k ≤ 1.397e4 (R=100) and 2.784e4 (R=200)**, for all Ω≠0 and k≠0. These come from a closed form with endpoint maxima and a bisection upper bound on μ, so they are rigorous up to rounding. This supersedes the "2.1e4 grid, INDICATIVE" Ŵ value of ASM_DTNOM.
- MP decay is supplied by ASM_DTNOMD (Ω≠0).

## 4. Does NK still close? (arithmetic VERIFIED, inputs ESTIMATED)
Condition: 2Z₂Y₀ < (1−Z₀)², with Y₀ ≤ α‖F‖. Below, Z₀ = 0.5 and m₁ = 0. The left column is μ = 1; the right column is μ*.
| α | β | L | P(1) | P* | ‖F‖_Y cap μ=1 / μ* |
|---|---|---|---|---|---|
| 150 | 0.1 | 1.4e4 | 2.1e6 | 1.5e3 | 4e-10 / 5.4e-7 |
| 150 | 1 | 1.4e4 | 2.1e6 | 1.4e4 | 4e-10 / 5.9e-8 |
| 5000 | 1 | 1.4e4 | 7e7 | 1.9e4 | 4e-13 / 1.3e-9 |
Against the working target ‖F‖_Y ≤ 1e-9 (ASSEMBLY_LOG): at μ = 1 NK FAILS in every row. At μ* (or with Z2_direct) it CLOSES for α ≤ ~2e3 whenever β ≤ 1, and it is marginal (1.3x) at the worst-case α = 5000.
The value β ~ 0.1–1 is an ESTIMATE, not a bound. Heuristically, the response to Robin data g on r = R is g divided by the DtN symbol gap, which is O(1/ν) upstream and O(1) in the wake. β is a new REQUIRED certificate input.

## 5. Terms that reweighting does NOT fix
- ℓ₂ (the c_δc_h coefficient Σρ^kΛ″_k t_k(ω̄)) enters Z₂ as βℓ₂/w_Ω². In Ŵ, Λ″ ≲ 5.9e6k² (INDICATIVE), and t_k(ω̄) = sup_θ Ŵ³|ω̄_k(R)| is MISSING. If t₁ ~ 1–10, then βℓ₂ ~ 6e6–6e7, which would dominate Z₂ unless w_Ω ≳ 1e2. The w_Ω lever: Z₂(w) ≈ max(α₀, w a_Ω)(1+m₁) + βL/w + βℓ₂/w². The cost is w on the Ω row of A (a_Ω = ‖Ω row of A‖) and in Y₀. The St enclosure is Ω̄ ± r₀/w, which improves. This is now the binding open knob.
- m₁ and m₂ (ψ-row M′ and M″) are still MISSING (Kato obstruction, ASM_DTNOM §5). They enter as α·m₁, so reweighting the ψ rows gives the same invariant: ‖A_ψ‖·M′.

## 6. Status
| item | status |
|---|---|
| Theorem R (invariance, optimum P*, equivalence with Z2_direct) | PROVED |
| L ≤ 1.397e4 (R=100) and 2.784e4 (R=200) in capped Ŵ | PROVED (closed form) |
| NK closes at μ* for α ≲ 2e3 with β ≤ 1 at ‖F‖ = 1e-9 | ARITHMETIC VERIFIED; α, β ESTIMATED |
| β_k, a_Ω, t_k(ω̄), rigorous Λ″ in Ŵ, m₁, m₂ | MISSING |
