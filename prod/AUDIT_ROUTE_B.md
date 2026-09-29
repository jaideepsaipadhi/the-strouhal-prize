# AUDIT_ROUTE_B — adversarial audit of the Route B chain (item "audit", Sept 25)

Scope: ROUTE_B_RESIDUAL (rounds 1–7), ROUTE_B_CRUSH, ROUTE_B_CRUSH2, ROUTE_B_MATH, D3_EXTERIOR, GALDI_B §1, ASM_THEOREM, MORNING_RUNS, symmetry.py, spec_orbit.py (grep only).
NIGHT_LOG.md does **not exist** in /root/cyl/prod, so no refereed result from tonight could be taken into account.
Method: pure mathematics. The only computation was a few seconds of scalar arithmetic, shown inline. I ran no jobs and propose **no MORNING_RUNS entry**.

Grades:
- **FATAL**: the chain as written cannot close. A structural change is needed.
- **NEEDS-FIX**: correct in substance, but a proof step or a number is wrong or missing.
- **COSMETIC**: wording, conventions, naming.

Where ASM_THEOREM §7 already raised an item (R1–R6), I say so and add only what is new.

---

## FATAL

### F1. The residual budget ignores the exterior. ‖F(x̄)‖_Y is not ~1e-10; it is O(1e-2) or more.
ROUTE_B_RESIDUAL rounds 3–6 claim that "there is no tail term in the residual at all" and that the residual is about 1e-10. That holds only for the truncated problem on 1 < r < R, closed by the linear Oseen DtN at r = R. The theorem, however, is about Navier–Stokes on all of ℝ² \ B. Once x̄ is extended past R by its Oseen/DtN exterior field, it leaves three residual sources that the polynomial convolution never sees.

**(a) Neglected exterior nonlinearity.** The k = 0 far-wake deficit at R = 100 is |w| ≈ D/√(4πνR) ≈ 0.21 (ROUTE_B_MATH, Lemma B), so it is not small. The term w·∇ω in the wake is about 1e-4 to 3e-4 pointwise. With the Y-weight W⁴ ≈ (1+r)² ≈ 1e4 on the wake axis, this gives ‖F_ext‖_Y = O(1). Even with the weight W², it is about 1e-2. It decays only algebraically in R.

**(b) Exterior Reynolds stress.** The k = 0 far field in r > R is also forced by ⟨v₁ v̄₁⟩. Its size is (Lemma A itself) about K_ext(R)·A₁(R)². With A₁(100) ≈ 0.185·e^{−c₁·75} ≈ 0.12 and K_ext(100) = 1.09 (ν = 0.04), that is about 1.5e-2.

**(c) The k = 0 ψ far-field row is not transparent.** D3-q round 2 found this: the error is 17 and stays the same with uniform flow in the shell. The row treats the exterior ψ as harmonic plus a drag source, and ignores the wake vorticity that leaves through r = R. spec_mms confirms that the spectral code copies omann's outer rows exactly ("identical to omann (0.0)"). So x̄ inherits this defect.

Each of (a)–(c) is 3 to 5 decades above the NK budget ‖F‖ ≲ 5e-6 (B = 100, Lip = 10). The "4 decades of margin" in round 6 is therefore illusory.

**Concrete fixes** (all mathematics; none is a run):
1. **Move the exterior into the operator, not the residual.** Pose NK on the truncated domain, with the exact nonlinear-exterior DtN written as Λ_lin + 𝒩_ext(x). Here 𝒩_ext is the exterior solution operator's nonlinear part. It is quadratic and small at x̄ only through A₁(R)² and |w(R)|². Its value at x̄ is still a residual, so this alone does not rescue the budget.
2. **Therefore choose R large enough AND improve the exterior x̄ past linear Oseen.** Use a second-order far-wake expansion: Oseenlet plus the Oseenlet–Oseenlet interaction term (the known 2-D steady wake expansion, with deficit terms of order r^{−1/2} and r^{−1}·log r). With it, (a) becomes O(R^{−1}·R^{−1/2}·weight).
3. **Most honest alternative: weaken the Y-weight on the exterior region** (W² or W, as ASM §8.4 already suspects), and budget ‖F_ext‖_Y explicitly as a function of R before trusting any residual estimate.
4. **For (c):** add to the ψ row the Biot–Savart contribution of the exterior Oseen vorticity (D3-q round 2 already names this). Without it, x̄ does not approximate a solution of the whole-space problem at k = 0.

Until one of these is done, no NK inequality can close. The item is FATAL to the *budget claim*. It is not necessarily fatal to Route B.

### F2. The Schur closure has the wrong size for the time cut: ‖𝒞‖ is O(1), not "tail-small".
Round 7 (items 9–10) bounds ‖𝒞‖ by "x̄ coefficients beyond M − N_x̄ — tiny". That is true for the **spatial** cut m > M. It is false for the **time** cut k ≥ k₀. Multiplying a finite mode with k ∈ [k₀ − 8, k₀) by x̄_j (j = 1…8) lands at k ≥ k₀. So 𝒞 contains x̄₁, with |ω̄₁| ≈ 1.25, and ‖𝒞‖ = O(‖∇x̄₁‖). ℬ is O(1) for the same reason, and the loss from the Bernstein factor and the weight (sup W⁴ ≤ (1+R)⁴ on r ≤ R) makes ℬ larger still.

As written, the closure ‖𝒜⁻¹‖‖ℬ‖‖𝒞‖/μ < 1 would need μ = k₀Ω − Y₀ ≳ 100·O(1)·(conversion factor), that is k₀ in the hundreds or thousands.

**Concrete fix.** Do not use the global ‖𝒜⁻¹‖. Only the corner block P_top 𝒜⁻¹ P_top enters, where P_top = harmonics [k₀ − 8, k₀). That corner is expected to be about 1/(k₀Ω − Y₀) by the same Lemma 1 mechanism, and it is computable from the LU factors: solves with right-hand sides supported on P_top only. Write the closure as

  ‖𝒟⁻¹𝒞‖·‖P_top 𝒜⁻¹ P_top‖·‖ℬ‖ < 1,

and choose the norm scaling κ so that the H¹ tail and the sup-weighted top harmonics meet with an explicit embedding constant in **both** directions (ASM R4). This is NEEDS-FIX in principle, but the round-7 text as written is FATAL, so I list it here.

---

## NEEDS-FIX

### N1. Fix(S) parity statement in ASM_THEOREM §2.1 is sign-flipped for ω. The code is right.
S acts on vorticity as ω ↦ −ω∘R (pseudoscalar), shifted in time by T/2. So the harmonics satisfy

  ω_k(x₁, −x₂) = (−1)^{k+1} ω_k(x₁, x₂).

That means **k even (including 0): ω_k is ODD in x₂; k odd: ω_k is EVEN in x₂.** The same holds for ψ, and it holds for ψ∞ = r sin θ at k = 0.

- symmetry.py implements exactly c_{k,−m} = (−1)^{k+1} c_{k,m}. It is correct, and c₀ = 0 for even k kills circulation, as intended.
- ASM_THEOREM §2.1 ("odd k: ω_k odd in x₂; even k: ω_k even") is wrong in ω language. CRUSH §1 is correct only if "symmetric/antisymmetric" refers to the **velocity** field.

**Fix:** state the parity once, in the ω/ψ convention above. The phase row "restricted to the odd class" must read "k = 1, x₂-even ω class".

Equivariance also holds:
- the Oseen DtN (e₁·∇ commutes with x₂ ↦ −x₂);
- the drag Oseenlet (ψ odd in x₂) and the D-row (D is S-invariant);
- the phase row, since time translation commutes with S. This is why Fix(S) does not remove the phase kernel.

So Fix(S) is invariant under all rows. **Verified by hand.**

### N2. The Re unknown must go.
corb.py packs (D, Om, Re) as border unknowns, with ε as the continuation parameter. The theorem fixes ν = 1/25. The NK map must have unknowns (ψ, ω, Ω, D) only, and rows (equations, phase, D-row) only. Remove the ε-normalisation row, or the bordered system is square only by accident.

Also check that the D-row is an **exact** continuum identity. The Oseenlet amplitude at r = R equals the body force **plus** the exterior mean Reynolds-stress momentum flux (see F1b), which is about 4% of D at R = 100 (0.12²·√(νR)-width integral). If D is defined as the body force only, the D-row and the DtN row are mutually inconsistent at O(1e-2).

### N3. Lemma A: three repairs (in addition to ASM R2, geometry for R₀/2 < |x| < R₀)
1. **Forcing size.** F = −div(v₁⊗v̄₁ + c.c.), and |F| is not ≤ A₁², because it contains ∇v₁. Fix: keep the divergence form and move the derivative onto the kernel (|∇𝔈| ≲ |z|⁻²). Then only |v₁|² ≤ A₁² e^{−2c₁(r−R₀)} is needed, and the integral changes from ∫(s − R₀/2)⁻¹ to ∫(s − R₀/2)⁻², which is better.
2. **Amplitude convention (resolves ASM R6).** For a real field Σ v_k e^{iks}, the k = 0 Reynolds stress is v₁⊗v̄₁ + v̄₁⊗v₁, so the coupling is 2|v̂₁|² = a²/2, where a = 2|v̂₁| is the real amplitude. With 0.185 = |v̂₁|: ‖L₀⁻¹‖ ≲ 52 + 70·2·0.034 ≈ **56.8** (computed). It is neither 54 nor 62.
3. **Body.** 𝔈 is the free-space Oseen tensor, and the no-slip correction is missing. It is supplied by composing with the interior certified inverse. Prop D's second term K_ext A₁² b_in does this implicitly, and it must say so. The decay e^{−c₁(r−R₀)} of v₁ (Lemma 2) also carries a constant C_L2 ≥ 1 that is currently set to 1.

Numbers at the correct ν = 0.04, Ω = 0.3825: c₁ = 5.85e-3, K_ext(25) = **2.18**, K_ext(100) = **1.09** (computed; the docs give 2.4 and 1.21 at ν = 0.0431).

### N4. k = 0 constant and Prop D rest on contradictory exterior evidence
- Prop D uses η_in = 0.13 with an R^{−1/2} summable tail (Lemma C).
- D3-q measured that the k = 0 shell error does **not** decay (η 0.25 → 0.39), and attributes it to the ψ far-field row (F1c).
- b_in = 29.3 is also FD, at Re_c, with R = 200.

Both cannot be used. Fix: after the ψ-row repair (F1 fix 4), redo the k = 0 transfer as a mathematical bound on the repaired row. Until then, the "52 + 70A₁²" formula is INDICATIVE only. The k = 0 continuum operator is not boundedly invertible in L², because 0 lies in the Oseen essential spectrum. So the weighted-sup pair (Y: W⁴, X: W) must itself be proved to give a bounded inverse. D3-q's "log-divergent in R" is a warning that it may not.

### N5. Lemma 1 tail (k ≥ k₀): correct mechanism, four missing items
1. **The domain.** The ∂_s-pairing identity needs the tail posed on all of ℝ² \ B, or on the truncated domain with a DtN whose form Re⟨Λv, ∂_s v⟩ is controlled. Neither is written. On the truncated domain, U·∇ is **not** skew: the boundary term ½∮U·n|v|² ≠ 0 at r = R.
2. **Surjectivity.** Lemma 1 gives a lower bound only. Add a continuity argument: the homotopy U → e₁ keeps the bound, and the endpoint is invertible.
3. **Constants.** They must use U(t) of the orbit, sup over t, at ν = 0.04 (ASM R1). With the old G_s, ‖U‖, ‖ω‖ and ν = 0.04, Ω = 0.3825, k₀ ≈ 34.3 → **35** (computed). The true values need sup_t over x̄. Also, the numbers k₀ = 36 and Y₀ = 12.8 are mutually consistent only with Ω = 0.357 (Re_c), not with the orbit's Ω.
4. **The ∂_s-pairing gives L²→L².** The finite block is sup-weighted. See F2 for the coupling.

### N6. Spatial-tail coercivity (round 6, Risk 1) is argued in the wrong inner product
- U·∇ is skew in the **physical** L² (with Jacobian r²Θ_φ), but the projection Q onto m > M, j > N_r is orthogonal in the **flat** coefficient ℓ² of (ξ, φ). Q does not commute with the metric, and the commutator appears in the Schur blocks.
- Chebyshev high modes are not eigenfunctions of Δ, so "ν|k|²‖Qv‖²" is not a valid lower bound for ⟨−ΔQv, Qv⟩ in Chebyshev coefficient norms.
- Fix: define the tail by a smooth Fourier cutoff in φ only (which commutes with ∂_φ; the metric is a trigonometric polynomial of degree ≤ 3, so the commutator is supported in a band of 3 modes and is explicit). In ξ, **do not** use a Chebyshev-tail coercivity. Keep all ξ-modes of the angular tail in an H¹ energy estimate on the physical domain.

### N7. The comparison-matrix bound for the coupled LU (round 7, item 8) is expected to fail
The ccert agent's model: cell Péclet ≫ 1, so J is not an H-matrix, and ⟨T⟩⁻¹ is exponentially large (5.5e32 vs a true 3.8 on a 32² model). Mathematically I agree: ⟨T⟩⁻¹ is only sharp for H-matrices. Fix: go directly to the block-tridiagonal-in-k fallback. That route certifies ‖I − Ã DF‖ with Ã applied as LU solves plus a rigorous matvec defect, on the Schur-reduced system. It must also absorb F2's corner block.

### N8. Derivative loss (ASM R3, N4a, N4d): agreed, and the fix is forced
Two terms lose derivatives:
- (Ω − Ω̄)·ik(ω_k − ω̄_k);
- u·∇ζ.

Both are unbounded X → Y. Only the fixed-point form T(x) = x − A F(x) avoids adding ∂-norms to X. There A must be shown to map Y into the graph norm, and the tail part of A (Lemma 1 / H¹) supplies one derivative. That has to be proved for the corner block of F2 as well.

### N9. Rigor of sup-norm (Wiener) bounds
sup|f| ≤ Σ|f̂| is rigorous only if the coefficients are **enclosed**. Floating-point FFT convolution needs either interval/ball arithmetic or an a-priori FFT error bound (Higham-type), added per coefficient. The same applies to:
- Θ_φ⁻¹ = (1 − a²)^{−1/2}(1 + 2Σρ^m cos mφ): prove δ(ξ) = 1 − a(ξ) ≥ δ_min > 0 on all of [0, ln R] for the chosen polynomial δ, by interval evaluation, and enclose ρ;
- W⁴ via Jacobi–Anger: the remainder formula is fine, but e^{2ξ} over [0, ln 100] gives weights up to 1e4 that multiply every coefficient error.

The factor "2–3 overshoot" (round 5) is an estimate, not a bound.

### N10. Round 5 η₀ argument
"Galerkin ⇒ P_low F(x_pad) = 0 exactly" is false for the actual code, which does collocation on grids (spec_mms, np = 2N − 1). Under collocation, aliasing into low modes is nonzero. It is an a-priori estimate only. It is harmless if the Kantorovich check at full resolution is done a posteriori, which round 5 already says.

---

## COSMETIC
- **C1.** The name "A1(25)" in spec_orbit.py (line 112) is the Jacobi–Anger tail (3.9e-35). It collides with Lemma A's A₁(25) = sup|v̄₁| ≈ 0.185. MORNING_RUNS repeats "A1(25)=3.9e-35". Rename it, for example JA_tail, or a reader will think the exterior coupling vanishes.
- **C2.** ROUTE_B_MATH and CRUSH/CRUSH2 constants are at ν = 0.0431 (ASM R1). Relabel them as "at Re_c".
- **C3.** CRUSH2 §2's "middle band = 34 certificates" is superseded by round 6/7. Mark it withdrawn.
- **C4.** Round 5 corrects round 4's ω₆ slip. The harmonic data are consistent: ratio ≈ 0.12.

---

## Verified vs estimated in this audit
- **Verified (algebra/hand):**
  - Fix(S) parity and symmetry.py correctness (N1);
  - Fix(S) equivariance of the DtN, D and phase rows;
  - the factor 2 in the Reynolds stress (N3.2);
  - the monotonicity step in Lemma A's integral (√s/(s − a) is decreasing);
  - K_ext and k₀ recomputed at ν = 0.04 (seconds of scalar arithmetic).
- **Estimated (orders of magnitude only):** the F1 exterior residual sizes (1e-2 to O(1)) and ‖𝒞‖ = O(1) in F2. These are dimensional estimates, not bounds. They are large enough that the conclusion does not depend on constants.

## What remains (priority)
1. **F1:** decide the exterior treatment: repaired ψ row, second-order far field, and the Y-weight. Then budget ‖F_ext‖_Y(R) on paper **before** any residual run.
2. **F2:** rewrite the Schur closure with the corner block and two-way norm embeddings.
3. **N2, N5, N6:** remove the Re unknown and make the D-row exact; give the tail domain and surjectivity; replace the Chebyshev-tail coercivity.
4. **N4:** the k = 0 transfer on the repaired row.

**MORNING_RUNS:** nothing proposed. No computation is yet certain to close any of these gaps.
