# ASM_K0F — far-shell sum for ASM_K0N section 4 (asm_k0f_, round 1, awaiting referee)
Pure math. The only computation was a formula evaluation of about 1 s (mpmath quad of one 1-D integral). No MORNING_RUNS entry.
Notation as in ASM_K0N: a = 12.5, W² = (1+r)(1+d), d(z) = |z| − z₁, C_Φ = 18.195, ω = −∇Φ*g, and G = sup_{r≥R} W²|g| (data supported on r ≥ R).
**Claim.** For every x with ρ = |x| ≥ R ≥ 1: W(x)|ω(x)| ≤ C_Φ·C_tot(R)·G, with C_tot = C_F + C_N(R) (explicit, below).

## 1. Universal pointwise weight bound [PROVED]; this replaces the ASM_K0N §3 case split
By (T1), 1+d(x) ≤ (1+d(y))(1+d(z)). Also √(1+s)e^{−as/4} ≤ 1 for a ≥ 2, since the log-derivative is 1/(2(1+s)) − a/4 ≤ 0. Therefore, for all x and y,
  W(x)W(y)⁻² e^{−a d(z)/2}/|z| ≤ √(1+ρ) · e^{−b d(z)}/|z| · 1/((1+|y|)√(1+d(y))),   b = a/4 = 3.125.
This is valid for all |x|,|y| (no |x|=R restriction). The kernel coefficient is 1, whereas §3 had 2e^{−ad/2}+e^{−ad/4}.
Caution: if the factor √(1+d(y)) is dropped everywhere, the resulting bound grows like log(ρ/R) as ρ → ∞, because of the wake between 0 and x. Keeping the factor is what makes the sup finite (§3).

## 2. Region F: |y| ≥ max(R, ρ/2), using dyadic shells S_j = {2^{j−1}ρ ≤ |y| < 2^jρ}, j ≥ 0 [PROVED]
On S_j: |z| < (1+2^j)ρ, and (1+ρ)/(1+2^{j−1}ρ) ≤ 2^{1−j}. Using (T2) and √(1+2^j) ≤ √2·2^{j/2}:
  term_j ≤ √(1+ρ)/(1+2^{j−1}ρ) · 2π√(π(1+2^j)ρ/(2b)) ≤ 4π√(π/b)·2^{−j/2}.
Summing over j ≥ 0: **C_F = 4π√(π/b)/(1−2^{−1/2}) = 43.018**, independent of ρ and R.

## 3. Region N: R ≤ |y| < ρ/2 (non-empty only if ρ > 2R) [PROVED]
In this region ρ/2 ≤ |z| ≤ 3ρ/2. Then d(z) = z₂²/(|z|+z₁) ≥ z₂²/(3ρ). Also |y|d(y) = |y|²−|y|y₁ ≥ y₂²/2, so (1+|y|)√(1+d(y)) ≥ √A·√(A+y₂²/2), where A = 1+|y₁|.
Region N lies inside the square |y₁|,|y₂| < ρ/2. Integrate over y₂ first. The Gaussian e^{−β(x₂−y₂)²}, with β = b/(3ρ), is centred at x₂, and (A+y₂²/2)^{−1/2} is symmetric decreasing. By the Hardy–Littlewood rearrangement inequality,
  ∫ e^{−β(x₂−y₂)²}(A+y₂²/2)^{−1/2}dy₂ ≤ √2∫e^{−βs²}(s²+2A)^{−1/2}ds = √2 e^{βA}K₀(βA).
Then substitute t = βA over y₁ ∈ (−ρ/2, ρ/2):
  J_N ≤ √(1+ρ)(2/ρ)·2√2·β^{−1/2}∫₀^T t^{−1/2}e^tK₀(t)dt,  where T = β(1+ρ/2) ≤ b/6 + b/(6R).
Hence **C_N(R) = √(1+1/(2R))·4√2·√(3/b)·∫₀^{T_R} t^{−1/2}e^tK₀(t)dt**. The integrand is ~ −ln t·t^{−1/2} at 0 (integrable) and ~ t^{−1} at ∞. The upper limit is bounded, so there is no log(ρ).
Values: R = 200: T = 0.5234, integral = 4.4735, C_N = 24.83. R = 50: C_N = 25.01. R = 1: C_N = 35.59.

## 4. Totals [PROVED; numbers from the explicit formulas]
| R | C_tot = C_F+C_N | C_Φ·C_tot | L_ext ≤ 4C_ΦC_tot/(1+R) | Z₀ coupling = 4C_ΦC_tot·a₁(R)/(1+R) |
|---|---|---|---|---|
| 200 | 67.84 | 1234.4 | 24.57 | 24.57·a₁(200) |
| 50 | 68.03 | 1237.8 | 97.1 | 97.1·a₁(50) |
- This supersedes ASM_K0N §5's near-shell-only values (C_ΦC_sh = 338.9, Z₀ = 6.74·a₁, L_ext = 6.74 at R=200). The full exterior sup over r ≥ R is **3.64× larger**.
- The 1/(1+R) decay of Z₀ and L_ext is kept, because C_tot is bounded uniformly in R ≥ 1.
- Looseness (estimate, not proved): C_Φ is about 3.4× loose (ASM_N57); (T2) is used on nested discs in region F (roughly √2 overcount); the rearrangement plus square enlargement in region N. A realistic sharp value is probably at most 1/5 of these numbers. [ESTIMATED]

## 5. Consequences / what remains
- With the indicative a₁(200) ≈ 0.9 (ASM_K0N §6), Z₀ ≈ 22. This strengthens the recommendation: put the k=0 exterior linearized forcing into A (DtN rows), not into Z₀.
- Scope, as in ASM_K0N: whole-plane kernel only, with no cylinder correction; W|ω| output only. W²|∇ω| stays BLOCKED and W|∇ψ| stays MISSING.
- a₁(R) is still not evaluated.
