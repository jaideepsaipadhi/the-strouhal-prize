# ASM_THM_OMEGA — ω₀ → 0 at infinity is preserved by the Newton map (asm_thm_omega_limit, round 1, awaiting referee)
Pure math. Nothing was run. No MORNING_RUNS entry.
Notation: ASM_THEOREM §10 and ASM_K0N. a = 1/(2ν), W² = (1+r)(1+d), d(z) = |z| − z₁, |∇Φ(z)| ≤ C_Φ e^{−a d(z)/2}/|z| (ASM_K0N §1, PROVED), G = sup W²|g|.

## 1. The subspace and why it is closed [PROVED]
X⁰ := {x ∈ X : ω₀(x) → 0 as |x| → ∞}.
- (i) Adopted norm (§10.2, and also R-b, where e = sup W|ω₀| is part of the norm): W ≥ √(1+r) → ∞, so e < ∞ already forces |ω₀| ≤ e/√(1+r) → 0. **X⁰ = X.** The condition is automatic, and closedness is trivial.
- (ii) Norm with b₀ only (Lemma P setting): on X⁰, b₀ is a norm, and Lemma P gives e ≤ C_ω b₀. Take a Cauchy sequence in X⁰. It is Cauchy in e, so it converges uniformly with weight W, and the uniform limit of functions that vanish at ∞ also vanishes at ∞. So X⁰ is closed (complete). Without the condition, constants would have b₀ = 0, so X⁰ is the only correct domain anyway.

## 2. The k = 0 Oseen inverse lands in X⁰ [PROVED, explicit constant]
Take Lω = ∂₁ω − νΔω = ∇·g, ω = −∇Φ * g, with g extended by 0 into the cylinder and G < ∞. Then for |x| ≥ 2,
  |ω(x)| ≤ K·C_Φ·G·|x|^{−1/2},  K, evaluated at a = 12.5, ≤ 4.46 + 15.39 + 13.36 = 33.2.
This is weaker than W-decay, but it is fully proved and does not use the INDICATIVE C_I of ASM_N57. Its only job is to give the limit 0.
Proof. |g(y)| ≤ G/((1+|y|)(1+d(y))). Split the integral at |x−y| = |x|/2 into three regions (z = x−y):
- R1: |z| < |x|/2. Then |y| > |x|/2, so (1+|y|)⁻¹ ≤ 2/(1+|x|). By (T2) of ASM_K0N with b = a/2, ∫_{|z|<L} e^{−ad/2}/|z| ≤ 2π√(πL/a). With L = |x|/2 this gives ≤ 4π√(π/(2a))·|x|^{1/2}/(1+|x|) ≤ 4.46|x|^{−1/2}.
- R2: |z| ≥ |x|/2 and |y| < |x|/2. Then |∇Φ| ≤ 2C_Φ/|x|. Exactly, ∫₀^{2π} dθ/(1+r(1−cosθ)) = 2π/√(1+2r), so ∫_{|y|<ρ} dy/((1+|y|)(1+d(y))) ≤ 2π√(1+2ρ). With ρ = |x|/2 this gives ≤ 4π√(1+|x|)/|x| ≤ 15.39|x|^{−1/2} for |x| ≥ 2.
- R3: |z| ≥ |x|/2 and |y| ≥ |x|/2. Then |z| ≤ |y| + |x| ≤ 3|y|, so (1+|y|)⁻¹ ≤ 3/|z|. The angular average of e^{−aρ(1−cosθ)/2} is e^{−t}I₀(t) ≤ √(π/(8t)) with t = aρ/2, so ∫_{|z|>L} e^{−ad/2}|z|⁻² ≤ 2π√(π/a)L^{−1/2}. With L = |x|/2 and the factor 3, this gives ≤ 13.36|x|^{−1/2}. ∎
Other pieces of the k = 0 column of A:
- Drag Oseenlet column (ℝ(D) component): its vorticity is D·c·∂₂Φ, and |∂₂Φ| ≤ C_Φ/|x| → 0.
- Cylinder / parametrix corrections: layer potentials on a bounded curve Γ, ∫_Γ ∇Φ(x−y)μ(y)ds or ∇²Φ-type densities, are O(|x|⁻¹) → 0 for bounded μ.
- Finite-dimensional interior (FEM/spectral) pieces: compactly supported, or extended by the pieces above, so they also → 0.
- Neumann-series or ladder limits (ASM_CC telescoped series, B_out parametrix): each partial sum lies in X⁰, and the series converges in the X-norm, so the limit lies in X⁰ by §1.

## 3. Invariance [PROVED, modulo the form of A]
Suppose every k = 0 ω-output of A is built from the pieces of §2: whole-plane div-form kernel, D-column, bounded-curve layer potentials, compact/finite-rank terms, and X-norm-convergent series of these. Then A(Y) ⊂ X⁰. If x̄ ∈ X⁰, the Newton map T(x) = x − A F(x) maps X⁰ → X⁰. The closed ball B(x̄, r) ∩ X⁰ is complete, so the NK/Banach fixed point lies in X⁰ and satisfies ω₀ → 0. In the adopted norm (§1(i)) all of this is automatic once ‖A‖_{Y→X} < ∞ (e is part of that norm) and e(x̄) < ∞.

## 4. Caveats / what remains
- The variable-speed parametrix (ASM_BOUT fix F1) is not covered unless it is a norm-convergent series around the uniform Oseen kernel. If it instead uses a new kernel, that kernel needs the same |∇K(z)| ≤ C e^{−cd}/|z| bound. OPEN.
- e(x̄) < ∞ requires the numerical ω̄₀ to be continued outside r = R by the Oseen/DtN expansion (or cut off). Otherwise ω̄₀ is not defined at ∞. This is a bookkeeping item for the forward team (ff_/tail_). NOT CHECKED here.
- §2 gives |x|^{−1/2} decay, not the W-decay. The quantitative sup W|ω₀| bound is still ASM_N57 (C_I INDICATIVE); it is not needed for this item.
- Constants in §2 are hand-evaluated (a = 12.5), not checked by machine.
