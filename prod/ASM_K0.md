# ASM_K0 — the k = 0 (mean-flow) block assembled from its leaves (asm_k0_, round 1)

Pure math. The only computation was a few seconds of formula evaluation (python one-liner, numbers below). No MORNING_RUNS entry.
Sources: ROUTE_B_MATH (Lemma A, Lemma C, Prop. D), ROUTE_B_CRUSH §2–3, CRUSH2 §4, ASM_THEOREM §8.4/§9.2 (N5.7 norms), ASM_LIPSCHITZ §6.
Constants at ν = 0.04, Ω = 0.3825 (not Re_c; see R1): c₁ = νΩ² = 5.852e-3.

## 1. Verdict: Prop. D as written does NOT compose

  Prop. D:  ‖L₀⁻¹‖ ≤ b_in/(1 − η_in) + K_ext A₁² b_in

I found six mismatches.

**M1. Category error (the A₁² term is not an inverse-norm term) [PROVED].** L₀ = D_{x₀}F(x̄) is linear in h. The exterior Reynolds stress enters in two ways:
- F_ext(x̄) = −⟨(v̄₁·∇)v̄₁⟩ on r > R is *quadratic in x̄*, so it is a **residual (Y)** term.
- Its derivative in h₁ is 2⟨(v̄₁·∇)h₁⟩^sym, which is *linear in A₁*. It is an **off-diagonal k=0←k=±1 term and belongs in Z₀**, not in ‖L₀⁻¹‖.

So "+K_ext A₁² b_in" is placed wrong twice: it has the wrong power of A₁, and it sits in the wrong NK slot.

**M2. Lemma A is missing a derivative (units) [PROVED].** |F| = |(v₁·∇)v₁| ≤ A₁·sup|∇v₁|, not A₁². Fix: write |F| ≤ G₁A₁², where G₁ := sup_{r≥R}|∇v̄₁| / A₁(R). For x̄ this is an evaluation. In the wake, Oseen dispersion gives |ξ| ≈ Ω/U plus a transverse gradient ~ (2νs)^{−1/2}, so G₁ ≈ 0.4–0.6 [INDICATIVE].

**M3. Lemma A is applied at the wrong radius, and its geometry fails near the rows [PROVED].**
- The certificate domain is r < R = 200. The data support ρ = 25 is not the domain edge. Reynolds stress in 25 < r < 200 is interior data: F(x̄) evaluates it, or the coupled matrix contains it. It is not "exterior".
- So Lemma A is needed at R₀ = R. Its step "dist ≥ |y| − R₀/2" covers only |x| ≤ R/2 (red flag R2), and the response at the DtN rows r = R has a log singularity (ASM_LIPSCHITZ gap).
- Fix: split the sources into a near shell R < |y| < 2R and the far part |y| > 2R.
  - Far part (|y| ≥ 2R, so dist ≥ |y|/2): ≤ K_ext(2R)·e^{−2c₁R}·G₁A₁(R)², which is negligible.
  - Near shell: on a wake strip of width w = 2√(2νR) with weight e^{−2c₁t}, the kernel integral is ∫dA/|x−y| ≤ 2w(1 + log(2/(2c₁w))) (rectangle bound ∫₀^w 2 asinh(L/u) du, with the exponential giving the effective length). This gives

  K_near(R) = (2π)⁻¹·2w·(1 + log(1/(c₁w))),   valid for ALL x (including r = R).

**M4. Data coverage [PROVED].** b_in is a bound only for data supported in r ≤ ρ = 25. N5.7 needs the inverse on all of Y₀ = div(W⁻²)⊕ℝ, and the perturbation's Reynolds stress lives everywhere. Data in r > ρ has no bound anywhere in the tree. New named leaf: **B_out** = ‖L₀⁻¹‖ on data supported in r ≥ ρ. It is the exterior half of N5.7, MISSING; the heat model of ASM_THEOREM §9.2 makes it finite [INDICATIVE].

**M5. Norm pair of b_in [PROVED mismatch].** b_in = 29.3 is an FD bound in a different setting from the one N5.7 needs.

| | b_in = 29.3 was computed with | N5.7 needs |
|---|---|---|
| ν | 0.0431 (Re_c), not 0.04 | 0.04 |
| data | pointwise f | divergence form f = ∇·g, sup W²\|g\| (plus mass) |
| output | unweighted | (W\|ω₀\|, W²\|∇ω₀\|, W\|∇ψ₀\|) ⊕ ℝ(D) |

- The data change loses one derivative. So even on compact support, b_in does not bound L₀⁻¹∇·. The factor κ_Y ≤ W(ρ)² = 26 is valid only for the pointwise part and does not cure the derivative loss.
- The output is converted by κ_X ≤ W(R)² = 201 on r < R, and by the exact-exterior Oseen/multipole representation on r > R (Lemma C).
- Fix: b_in must be RE-CERTIFIED in the flux-data/N5.7-output norm pair. On a finite matrix this is just a different norm computation. The value 29.3 stays INDICATIVE only.

**M6. Tail sum double-counts, and its constant is only estimated [PROVED form].** η(103→200) = 3.5/25.8 = 0.136 is already inside b_in(200). The future doublings are η_j = 0.136·q^j for j ≥ 1, and the D3 step gives b(∞) ≤ b(200)·Π_{j≥1}(1 − η_j)⁻¹. (The old 1/(1 − 0.13Σ_{j≥0}2^{−j/2}) = 1/0.56 counted j = 0 again.) Rigour requires q from Lemma C's explicit constant C_C. The measured ratios, 0.82 and 0.77, are pre-asymptotic, so q = 2^{−1/2} is not yet proved.

## 2. Corrected assembly (formula)

Split g = φg + (1−φ)g with a cutoff φ at ρ. Each piece has norm ≤ ‖g‖, and the mass goes to the D border.

**(K0-inv)**  ‖L₀⁻¹‖_{Y₀→X₀} ≤ B_in + B_out,  where  B_in = b̃_in(ρ; R)·Π_{j≥1}(1 − η_j)⁻¹.

Here b̃_in is the re-certified interior bound (M5), and η_j = C_C R_j^{−1/2} in the same norm pair (Lemma C).

The exterior Reynolds stress is removed from the inverse and placed as follows:

**(K0-Y)**  Include the exterior correction u_E = 𝔈 ∗ F_ext(x̄) in x̄ (explicit fields, an evaluation). The DtN rows then carry its trace as an inhomogeneity. What is left in ‖F(x̄)‖_Y is only third-order/cross terms. If u_E is NOT included, the residual is

  ‖F_ext‖ contribution ≈ K_near·G₁·A₁(R)².

**(K0-Z)**  Z₀ ∋ 2·K_near(R)·G₁·A₁(R)·κ_W, where κ_W = W_out/W(R) ≤ 1 is the ratio of the input and output weights. This term is dropped if A contains the linearized exterior forcing DE in the k=0 DtN rows.

**(K0-Z₂)**  L_ext ≤ 2·K_near·G₁/W(R)² (replaces ASM_LIPSCHITZ's 2K_ext/W², same M2/M3 fixes).

## 3. Indicative numbers (formula evaluation only; the inputs are FD/estimates)

A₁(R) = A₁(25)·e^{−c₁(R−25)}, with A₁(25) = 0.185 or 0.37 (R6 convention). G₁ = 0.5.

| R | K_ext(R) (interior r ≤ R/2) | K_near(R) | A₁(R) | Y if u_E omitted | Z₀ term (K0-Z) |
|---|---|---|---|---|---|
| 200 | 0.77 | 10.3 | 0.066 / 0.133 | 2.3e-2 / 9.1e-2 | 0.69 / 1.37 |
| 400 | 0.54 | 13.4 | 0.021 / 0.041 | 2.8e-3 / 1.1e-2 | 0.28 / 0.55 |

For reference: K_ext(25) = 2.18 at ν = 0.04 (the old value 2.4 used Re_c).

Interior tail (D3 product, j ≥ 1) with b_in = 29.3 (old norms):

| q | b(∞) |
|---|---|
| 0.707 | 41.0 |
| 0.77 | 46.8 |
| 0.82 | 55.5 |

The old values were 52 and 52 + 70A₁².

**Indicative value:** B_in ≈ 41–56 in the OLD norm pair. B_out is unknown. Converting to the N5.7 norms may multiply this by up to κ_Yκ_X; this is unquantified, and the derivative loss must be re-certified.

## 4. Consequences (honest)

- **Serious [INDICATIVE but robust in order of magnitude].** If the exterior Reynolds stress is left out of x̄, it alone gives ‖F(x̄)‖ ~ 1e-2. That is about 300× over the ≲ 4e-5 NK budget. So u_E MUST be part of x̄ (tell spec_/nk_). A trace-only DtN model is not an adequate x̄.
- **Serious.** The Z₀ coupling at R = 200 is O(1) (0.7–1.4). Either A must include DE (the coupled certificate's k=0 DtN rows get the exterior Reynolds-stress Jacobian), or R ≥ 400. The e-folding length is 1/c₁ = 171, which is slow. The near-field bound K_near is crude (rectangle plus log), and a sharper one would help.
- Lemma A's far part is harmless. All the weight is in the near shell.

## 5. Leaf status

| leaf | status |
|---|---|
| (K0-inv) structure, (K0-Y)/(K0-Z)/(K0-Z₂) placement | PROVED |
| K_near formula | PROVED form (crude); G₁ INDICATIVE |
| b̃_in in N5.7 norms, ν = 0.04, flux data | MISSING (the old 29.3 is INDICATIVE, wrong norms) |
| B_out (exterior half of N5.7) | MISSING (heat model INDICATIVE) |
| C_C (Lemma C constant, gives q) | MISSING (form PROVED) |
| A₁(R) at R = 200 on the spectral x̄, R6 convention | MISSING (evaluation, forward team) |
| u_E in x̄ | NEW requirement for spec_/nk_ |
