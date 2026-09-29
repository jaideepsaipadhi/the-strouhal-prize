# ASM_K0N — K_near / Lemma A in the N5.7 norms (asm_k0n_, round 1, awaiting referee)
Pure math. The only computation was a few seconds of formula evaluation (python one-liner). Nothing was run beyond that, and there is no MORNING_RUNS entry.
Notation (ASM_N57): a = 1/(2ν) = 12.5, W(x)² = (1+r)(1+d(x)), d(z) = |z| − z₁ ≥ 0, Φ = (2πν)⁻¹e^{a z₁}K₀(a|z|).
This answers referee caveat 1 on asm-k0: K_near was a pointwise sup bound, not in the Y₀/X₀ norms, and κ_W was only asserted.

## 1. Kernel for divergence-form forcing [PROVED]
Take Lω = ∂₁ω − νΔω = ∇·g with ω → 0. Then ω = −∇Φ * g, i.e. ω(x) = −∫∇Φ(x−y)·g(y)dy. This follows by integrating by parts against the fundamental solution; the decay of g ∈ W⁻² makes the boundary terms vanish.
The kernel is |∇Φ(z)| ≤ C_Φ e^{−a d(z)/2}/|z|, with C_Φ = 4.573a/π = 18.195 (ASM_N57 §1, reused).
- The singularity at 0 is |z|⁻¹, which is locally integrable in 2-D. So there is no log divergence at the rows r = R. This agrees with ASM_DTNOM.

## 2. Two tools [PROVED]
(T1) d is convex and positively 1-homogeneous, hence subadditive: d(x) ≤ d(y) + d(x−y).
(T2) e^{−t}I₀(t) = π⁻¹∫₀^π e^{−t(1−cosθ)}dθ ≤ min(1, √(π/(8t))). This uses 1−cosθ ≥ 2θ²/π² on [0,π]. Consequently
  ∫_{|z|<L} e^{−b d(z)}/|z| dz = 2π∫₀^L e^{−bρ}I₀(bρ)dρ ≤ 2π·2√(πL/(8b)) = 2π√(πL/(2b)).
Grid check: the ratio of the true value to the bound in (T2) has max 1.000, attained at t → 0.

## 3. Weight-ratio lemma (replaces the asserted κ_W) [PROVED]
Let |x| = R ≤ |y|, set z = x − y, and assume a ≥ 4. Then
  W(x)·W(y)⁻²·e^{−a d(z)/2} ≤ (1+R)^{−1/2}·[ 2e^{−a d(z)/2} + e^{−a d(z)/4} ].
Proof.
- Case d(z) ≤ d(x)/2. By (T1), 1 + d(y) ≥ (1 + d(x))/2. With 1+|y| ≥ 1+R this gives W(y)⁻² ≤ 2/((1+R)(1+d(x))). So W(x)W(y)⁻² ≤ 2/W(x) ≤ 2/√(1+R).
- Case d(z) > d(x)/2. Here W(y)⁻² ≤ 1/(1+R), and e^{−ad(z)/2} ≤ e^{−ad(z)/4}e^{−ad(x)/8}. Also √(1+s)e^{−as/8} ≤ 1 for a ≥ 4. ∎
So the effective κ_W is not "≤ 1": it is O((1+R)^{−1/2}), and it is proved.

## 4. Near-shell integral at r = R, output W|ω| [PROVED, explicit]
Take data supported in the shell R < |y| < 2R, so |z| < 3R, and let G = sup W²|g|. Then for every x with |x| = R:
  W(x)|ω(x)| ≤ C_Φ·C_sh·G,
  C_sh := (1+R)^{−1/2}[ 2·2π√(3πR/a) + 2·2π√(3πR/(2a)) ] ≤ 4π√(3π/a) + 4π√(3π/(2a)) = 10.912 + 7.716 = 18.63.
- The constant is independent of R, because the √R from (T2) cancels against the (1+R)^{−1/2} from §3.
- C_Φ·C_sh = 338.9 (rigorous; C_Φ itself is about 3.4× loose, see ASM_N57).
- The same proof works for any |x| ≥ R. For the far shells 2^jR < |y| < 2^{j+1}R, the case-1 factor improves to √(1+R)/(1+2^jR) against a kernel integral of order √(2^jR). This gives O(2^{−j/2}), which is summable [PROVED form; constant not summed here].
This is the N5.7-norm replacement of K_near(R) = 10.34. (The old number was the unweighted velocity-level sup bound; the two numbers are not comparable.)

## 5. Coupling data in Y₀ from the X norms (replaces G₁A₁, removes the M2 derivative) [PROVED]
In flux form the k=0 ← k=±1 forcing is g = v̄₁ω_h + h ω̄₁ (plus the conjugate pair, giving a factor 2). With the §8.4 weights (k≠0: W³|ω|, W|u|):
  W²|g| ≤ W⁻²(W|v̄₁|·W³|ω_h| + W|h|·W³|ω̄₁|) ≤ 2a₁(R)‖h‖_X/(1+R)   on r ≥ R,
where a₁(R) = sup_{r≥R} max(W|v̄₁|, W³|ω̄₁|). No gradient of v̄₁ enters, so G₁ is no longer needed.
Results for the near shell:
- (K0-Z, N5.7 norms): Z₀ ∋ 2·C_Φ·C_sh·2a₁(R)/(1+R) = 6.74·a₁(200) at R = 200.
- (K0-Y): the residual if u_E is omitted is ≤ 2C_ΦC_sh·a₁(R)²/(1+R).
- (K0-Z₂): L_ext ≤ 4C_ΦC_sh/(1+R).

## 6. What is NOT done
- W²|∇ω| output: blocked. ASM_N57 §3 proves this output is false for sup-W²|g| data (local CZ obstruction plus a wake log). The near-shell version inherits the local CZ obstruction. It needs the R-a/R-b norm decision first.
- W|∇ψ| output: the kernel is R_iR_jΦ (symbol ξ_iξ_j/(|ξ|²(iξ₁+ν|ξ|²))). It is |z|⁻¹ at 0, so the near-shell integral is finite by the same scaling. However, it has a non-wake |z|⁻¹ potential tail, and there is no explicit pointwise constant for it. MISSING.
- The value of a₁(200) in the new weights is not evaluated. The indicative guess W|v̄₁| ≈ 14·0.066 ≈ 0.9 would make the Z₀ term ≈ 6, which is worse than the old 0.69. The W³|ω̄₁| weight can only make it larger. [INDICATIVE, a warning]
  Conclusion: in honest norms the near-shell Z₀ coupling is not small at R = 200. Put the exterior linearized forcing DE into A (k=0 DtN rows) rather than into Z₀. This matches the ASM_K0 recommendation, now with stronger support.
- There is no cylinder correction; this is the whole-plane kernel, the same scope as ASM_N57.

## Status
| piece | status |
|---|---|
| div-form kernel ∇Φ, C_Φ = 18.195 | PROVED (reused) |
| weight-ratio lemma (κ_W → 3/√(1+R) structure) | PROVED |
| near-shell W\|ω\| at r = R, C_ΦC_sh ≤ 338.9, R-independent | PROVED |
| flux-form coupling G ≤ 2a₁‖h‖/(1+R) | PROVED |
| W²\|∇ω\| output | BLOCKED (N57 §3 norm decision) |
| W\|∇ψ\| output | MISSING (explicit constant) |
| a₁(R) value, Z₀ number | INDICATIVE (≈ 6, not small) |
