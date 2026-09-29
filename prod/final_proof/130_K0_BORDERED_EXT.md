# 130 — k = 0 exterior, bordered: Oseenlet span ⊕ L² remainder, whole plane, real mean wake

2026-09-28, round v27, item 1 part A. Answers REFEREE "124/126/127" must-fix (3) and 124-AMEND (a), (b), (d).

- **Owned files:** this doc; `scripts/k0b_mean.py`, `k0b_ops.py`, `k0b_run.py`, `k0b_chk.py`, `k0b_vec.py`, `k0b_queue*.sh`; logs `k0b_mean.log`, `k0b_main.jsonl`, `k0b_chk.log`, `k0b_vec.log`, `k0b_queue*.log`.
- 02 and scripts/gal are untouched.
- Numbers are **FLOAT, IND** unless marked PROVED.
- ν = 2/65.

## 0. Verdict

1. **Solution space [PROVED].** X₀ = span{E_d, E_ℓ} ⊕ L²_σ(ℝ²). E_d and E_ℓ are the drag and lift Oseenlets of the reference, and neither is in L².
   - Data space: Y₀ = ℝ² ⊕ {∇·G : G ∈ L¹∩L²}, where L¹ comes from the weighted L² with decay weight (1+r)^s, s > 1.
   - The whole-plane Oseen-e₁ reference S_A is a bounded bijection-onto-image Y₀ → X₀ (Lemma R). The constants are explicit: ν⁻¹ = 32.5 and c_ν = 2.274.
   - This removes 124-AMEND (a) and (b): the unboundedness sits in exactly two modes, and those are bordered.
2. **Border structure [PROVED].** B is in divergence form, so it creates **no net force**. The bordered operator is block lower-triangular, [[I, 0], [K_rE, I + K_rr]]. Invertibility is therefore decided by K_rr on L² alone. The couplings ‖K E_d‖ and ‖K E_ℓ‖ only enter as constants (IND ≈ 1.4 and 0.2–0.5, §4).
3. **K_rr is bounded on the whole exterior [PROVED, qualitative].** The proof uses 83's kernel majorant |∇E| ≤ c_M/W², the weighted mean-flow bound N(w̄) = sup W|w̄| < ∞, and Stein–Weiss on the parabolic homogeneous group (Q = 3) (§3). So 124's "log growth" cannot continue indefinitely. The majorant constant is ≫ 1, so this gives no contraction.
4. **Signed whole-plane number: ‖K_rr‖_{L²σ} ≈ 2, NOT < 1** (§4, Oseen-e₁ reference, real pol_k16 mean flow):
   - R₁ = 30: **2.13**. R₁ = 50: **2.12**. R₁ = 100: **1.98–1.99**.
   - With the wake Gaussian part only: 2.55 / 1.97 / 1.59 / 1.20 at R₁ = 30 / 100 / 300 / 1000.
   - The decay is ≈ R₁^{−0.2}. Extrapolated (IND), ‖K‖ < 1 needs **R₁ ≳ 2–3·10³**.
   - 124's box values (0.34–0.69) were low because its Dirichlet walls at |y| = 4 wake widths delete the mechanism (§5). The referee's objection (a) is confirmed quantitatively.
5. **Mechanism [IND, diagnosed].** 99.9 % of ‖K‖ comes from the single term **S∂₂(w̄₁u₂)e₁**, the production term u₂∂_yū₁. It is driven by isotropic-scale (ℓ ~ x) inputs with |u₂|² ≈ 0.6–0.67 of the mass. The wake converts it into a line dipole F·u₂(x,0)δ′(y), and the Oseen response to that line dipole scales as F ν^{−3/4} ℓ^{−1/4}.
6. **Lift to 12/83's W-sup [PROVED negative].** L² does not embed in W-sup, and W-sup does not embed in X₀: flux data |G| ~ W⁻² produce non-L², x^{−1/2}-type responses (§6).
7. **Overall: k = 0 part A NOT CLOSED.** The bordered space and the reference inverse are CLOSED. The contraction FAILS (≈ 2) at every R₁ ≤ 300, including the 126 layout R₂ = 100.

## 1. Space, reference, border [PROVED]

**Reference.** S_A f = u solves (∂₁ − νΔ)u + ∇p = f, div u = 0 on ℝ², with symbol D(ξ) = iξ₁ + ν|ξ|². The exterior block is the parametrix one (105): whole-plane reference, and the coefficient w̄ cut to r > R₁.

**Oseenlets.** E_j = S_A(e_j δ_*), with δ_* a mollified delta supported in r < R₁.
- E_d ~ −(4πνx)^{−1/2}e^{−y²/4νx}e₁ + (2π)⁻¹x/r². Its ∫|E_d|² over the wake is ∫x^{−1}·√x dx = ∞.
- E_ℓ ~ (2π)⁻¹(−y, x)/r² + O(x⁻¹) wake. Its ∫|E_ℓ|² = ∞ (log).
- Neither is in L², which is referee (b).

**Lemma R (bordered reference).** Let f = F·δ_* + ∇·G with F ∈ ℝ² and G ∈ L¹∩L². Then S_A f = F·E + ũ, with

  ‖ũ‖_{L²} ≤ ν⁻¹‖G‖_{L²} + c_ν‖G‖_{L¹},  c_ν = (2π)⁻¹ I_ν^{½},  I_ν = ∫_{|ξ|<1}|ξ|²/|D|² dξ = 2π asinh(ν)/ν².

At ν = 2/65, c_ν = 2.274 and ν⁻¹ = 32.5.

*Proof.* Plancherel gives ‖ũ‖² = (2π)⁻²∫|P(iξ·Ĝ)|²/|D|².
- For |ξ| ≥ 1, use |ξ·Ĝ| ≤ |ξ||Ĝ| and |D| ≥ ν|ξ|², so |ξ|²/|D|² ≤ ν⁻².
- For |ξ| < 1, use |Ĝ| ≤ ‖G‖_{L¹}. In polar coordinates, ∫dθ/(cos²θ + ν²ρ²) = 2π/(νρ√(1+ν²ρ²)). This gives I_ν = ∫₀¹2π/(ν√(1+ν²ρ²))dρ, which is the stated closed form.
- The low-frequency integral is finite because the ridge ξ₁ ≈ 0 has width ν|ξ|² and height |ξ|⁻² ν⁻², so it contributes π/ν per unit ξ₂. That is exactly why flux data in L¹ give an L² velocity.
- Weighted form: ‖G‖_{L¹} ≤ (2π/((2s−1)(2s−2)))^{½}‖(1+r)^sG‖_{L²} for s > 1.

Injectivity on X₀ follows from the Liouville property for Oseen on tempered fields. ∎

The inequality is checked numerically in `k0b_chk.log`: 59.58 ≤ 69.0 + 107.0.

**Lemma Z (no border generation).** For u ∈ X₀, Bu = ∇·(w̄⊗u + u⊗w̄). This has zero net force, so its F-component in Y₀ is 0. Hence (I+K)(aE + ũ) = (a, K_rE a + (I+K_rr)ũ).
- The amplitudes a are fixed by the data's force (drag/lift change).
- ũ solves (I+K_rr)ũ = g − K_rE a.
- Therefore **‖K_rr‖ < 1 plus finite ‖K_rE‖ gives a bounded bordered inverse**. ∎

Caveat: Lemma R needs Bu ∈ L¹, which fails for u ∈ L², since w̄ ∉ L² along the wake. So the composite K_rr must be bounded directly (§3) or measured (§4).

## 2. Real mean flow (`k0b_mean.py`, `k0b_mean.log`)

**Source.** The k = 0 mode of pol_k16 (|R| = 4.8e-11, Ω = 0.441435) plus ψ_base. Velocity is u = ∇^⊥ψ, evaluated spectrally for r ≤ 98. Beyond that it is the Oseen asymptotic (Gaussian wake + source), with a C¹ blend on r ∈ [80, 98].

**Momentum-deficit fit.** ∫(1−ū₁)dy gives F_fit = 1.61 / 1.56 / 1.50 / 1.47 / 1.47 at x = 20 / 30 / 50 / 70 / 90. I use **F_far = 1.466**, not the 1.39 used in 124. The mean deficit exceeds Cd because the street's Reynolds stress carries momentum.

**Mismatch with the asymptotic.** Pointwise, DNS versus the Oseen asymptotic differs by 0.156 / 0.089 / 0.058 at r = 40 / 60 / 95, against |w̄| ≈ 0.2. So the far wake is **not** Gaussian by r = 100: the street-induced mean wake is wider. The far-field choice beyond r = 100 is therefore an ASSUMPTION (flagged in the Self-referee).

## 3. Boundedness of K_rr on the whole exterior [PROVED, qualitative; literature input flagged]

**Gauge.** Use the parabolic gauge |z|_p = |x|^{½} + |y|, homogeneous of degree 1 under (λ²x, λy), with homogeneous dimension Q = 3. Recall W² = (1+r)(1+s) with s = r − x. Checking three regions:
- wake region (|y| ≤ √x): W² ≈ x;
- wedge (√x ≤ |y| ≤ x): W² ≈ y²/2;
- elsewhere: W² ≈ r².

So **W² ≥ c(1+|z|_p)²** everywhere.

**Kernel bound.**
- (i) S_A∇·G = ∇E∗G, and |∇E(z)| ≤ c_M W(z)⁻² with c_M = 13.40 (83 §, far profile 6.7) for |z| ≥ 1. The local part is integrable with a bounded coefficient (Young).
- (ii) |w̄| ≤ N(w̄)/W on r > R₁. N(w̄) = sup W|w̄| < ∞: this holds for the wake x^{−1/2}, the source 1/r, and the DNS on compact r.
- Hence |K u| ≤ C·I₁(|z|_p⁻¹|u|) + (local), where I₁ is the order-1 fractional integral on the parabolic group (kernel |z|_p^{1−Q}).

**Conclusion.** By the Stein–Weiss (Hardy) inequality on homogeneous groups, ‖I₁(|z|_p⁻¹g)‖_{L²} ≤ C_SW‖g‖_{L²}. The conditions are α = 1 < Q/2 = 3/2, applied to the adjoint form. So **‖K_rr‖_{L²→L²} < ∞ on the whole exterior**.
- Literature input: Folland–Stein, *Hardy Spaces on Homogeneous Groups*; Ruzhansky–Suragan, *Hardy Inequalities on Homogeneous Groups* (2019). The group here is abelian ℝ² with anisotropic dilations.
- The constant C·c_M·N(w̄)·C_SW is ≫ 1 and is not evaluated.
- Consequence: window norms increase monotonically to a finite limit. 124's apparent log growth was Hölder loss plus the box.

## 4. Signed whole-plane numbers (`k0b_ops.py`, `k0b_run.py`, `k0b_main.jsonl`)

**Discretisation.**
- Periodic box = 3× the input window (x ∈ [−1.5R₁, X_in], |y| ≤ Y_in = max(1.2R₁, 5√(4νX_in)), r > R₁).
- T̂ is sampled on the box frequencies.
- **Low-frequency 3×3 form Q = M^HM is cell-averaged**, with the Lorentzian ridge integrated exactly via ξ₁ = νξ₂²tanφ. Point sampling is wrong by 4× here and does not converge (`k0b_chk.log`: averaged 59.576 / 59.575 / 59.576 at P = 3/5/8 and h = 4/2, versus point-sampled 251–257).
- Adjoint checked to 1e-15.

**Input and output classes.**
- Input is L²_σ (Leray on the box). The "free" class, with no divergence constraint, is an upper bound: 6.74 at R₁ = 100.
- Output is L²(ℝ²), which is ≥ the exterior-restricted norm.
- Norms come from `eigsh` on K*K (tol 1e-4).

| R₁ | X_in | h_x/h_y | wake | ‖K_rr‖_{L²σ} | ‖K E_d‖ | ‖K E_ℓ‖ |
|---|---|---|---|---|---|---|
| 30 | 120 | 1/0.3 | **real (pol_k16)** | **2.128** | — | 0.40 |
| 50 | 200 | 1/0.4 | **real** | **2.118** | 1.22 | 0.39 |
| 100 | 200 / 400 | 2/0.5 | real (= Oseen asympt. for r > 98) | **1.976 / 1.989** | — | 0.35 |
| 30 | 120 | 1/0.3 | Gaussian only | 2.552 | 1.51 | 0.48 |
| 100 | 200 / 400 / 800 | 4/1 | Gaussian only | 1.952 / 1.971 / 2.013 | 0.91 / 1.15 / 1.28 | 0.20 / 0.36 / 0.48 |
| 100 | 200 / 800 | 2/0.5 · 4/0.5 | Gaussian only | 2.000 / 2.032 | — | — |
| 300 | 1200 | 6/1.2 | Gaussian only | 1.593 | 0.89 | 0.27 |
| 1000 | 4000 | 25/4 | Gaussian only | **1.202** | 0.67 | 0.20 |

("—" means NaN in early runs, from an E-field singularity at the origin; this was fixed later.) The R₁ = 3000 run was OOM-killed on the shared 2-core box.

What the table shows:
- **R₁ law.** Exponents are 0.21 (30→100), 0.195 (100→300) and 0.23 (300→1000). ‖K‖ ≈ 1.2·(R₁/1000)^{−0.22}, which crosses 1 at R₁ ≈ 2.2·10³ (IND extrapolation).
- **Window ladder.** ‖K_rr‖ grows +1 % then +2 % per doubling of X_in. This is consistent with §3's finite limit, but the limit is not yet reached. Adding larger scales enlarges the sup slightly.
- **Resolution.** h 4→2 moves the value by 2.5 %.
- **‖K E_d‖** ladder: 0.91 → 1.15 → 1.28 (increments halving) points to a limit ≈ 1.4, i.e. finite. This is consistent with the second-order wake being x⁻¹ (L²).
- **‖K E_ℓ‖** is still rising (0.20 → 0.48). Its wake part O(x⁻¹) was omitted, so it is not converged.
- **Diagnosis** (`k0b_vec.log`, R₁ = 100 Gaussian):
  - The top singular vector has centroid x = 209, s.d. (137, 82), u₂-fraction 0.62, and 30 % of its mass in x ∈ [100, 150).
  - Split by component: ‖S∇·(T₁₂ only)‖ = **1.974**, T₁₁ gives 0.044, T₂₂ gives 0.
  - So K is essentially **u ↦ S_A P e₁∂₂(w̄₁u₂)**.

## 5. Why 124's box was < 1 and why R₁ helps only as R₁^{−1/4} [IND scaling]

**Line dipole.** Take an isotropic input of scale ℓ at x ~ ℓ (div-free, u₁ ~ u₂). The wake (width δ = √(4νx) ≪ ℓ) turns it into T₁₂ ≈ F·u₂(x,0)·δ(y)-line, since ∫w̄₁dy = −F. The response ∂₂ of the Oseen solution to a line source gives ∫|v̂|² ∝ F²∫|û₂(ξ₁)|²ν^{−3/2}|ξ₁|^{−½}dξ₁ (from ∫ξ₂²dξ₂/(ξ₁²+ν²ξ₂⁴) ∝ ν^{−3/2}|ξ₁|^{−½}). Hence

  ‖Ku‖/‖u‖ ~ F ν^{−3/4} ℓ^{−1/4}.

This matches the observed exponent 0.2–0.23 and the u₂ dominance.

**Why the box missed it.** 124's box had u = 0 at |y| = Y ≈ 4√(4ν(R₁+L)) (≈ 15–50). That excludes isotropic-scale u₂ (ℓ_y ≥ R₁). So 124's 0.34–0.69 measured only the subdominant wake-width modes.

## 6. Lift to the NK norm (12/83 W-sup) [PROVED statements]

- **L² ⊄ W-sup.** No global bound holds. Locally, |ũ(z)| ≤ ‖∇E(z−·)‖_{L²}‖T‖_{L²}, and ∫W⁻⁴ < ∞ (Q = 3 < 4), so ũ ∈ L^∞, but with no W-decay.
- **W-sup ⊄ X₀.** Flux data |G| ≲ W⁻² (07/83's Y_ext, e.g. v₀⊗v₀) have parabolic degree −2 and produce responses of degree −1 (x^{−½}). These are not in L² and are not Oseenlets: they are infinite-dimensional profile families.
- **Consequence.** An NK k = 0 row in X₀ needs data flux G ≲ W^{−3} (degree −3 ⇒ response degree −2 ⇒ L², since ∫|z|_p⁻⁴ < ∞ in Q = 3), or the profile family must be bordered. At k = 0 the actual quadratic data are:
  - k ≠ 0 Reynolds stresses: exponentially decaying downstream, so fine;
  - a²E⊗E (drag-change self-interaction): degree −2, the same as K E_d. It is finite numerically (§4) only because of the ∂₁-structure of wake-shaped T; this is not proved.

## Status

| item | status | evidence |
|---|---|---|
| X₀ = span{E_d, E_ℓ} ⊕ L²_σ; Oseenlets ∉ L² | CLOSED | §1 |
| bordered reference inverse Y₀ → X₀ bounded (ν⁻¹ = 32.5, c_ν = 2.274) | **CLOSED (PROVED)** | Lemma R; k0b_chk |
| no border generation by B; block-triangular bordered operator | **CLOSED (PROVED)** | Lemma Z |
| ‖K_rr‖_{L²σ} < ∞ on the whole exterior | PROVED qualitatively (83 majorant + Stein–Weiss, literature) | §3 |
| **‖K_rr‖ < 1 with real mean flow** | **FAILS: 2.13 / 2.12 / 1.98 at R₁ = 30 / 50 / 100** | §4 |
| R₁ law, crossing at R₁ ≈ 2–3e3 | IND (Gaussian wake, 4 points) | §4, §5 |
| mechanism = production term u₂∂_yū₁ (T₁₂), isotropic scale | IND diagnosed | k0b_vec.log |
| ‖K E_d‖ finite (≈ 1.4), ‖K E_ℓ‖ | IND / not converged | §4 |
| 124 box numbers | superseded (box removes the dominant mode) | §5 |
| lift X₀ ↔ W-sup | NEGATIVE both ways; data must be ≲ W⁻³ or profile-bordered | §6 |
| **k = 0 part A** | **NOT CLOSED: contraction fails by ×2 at R₁ ≤ 100** | |

**Minimal missing input (one of):**
- (i) Put the exterior edge at **R₁ ≳ 3·10³**. This is IND and needs the far mean wake there, which is not Gaussian-certified.
- (ii) Use a reference that contains the production term, L_w itself or at least ū₁∂₁ + u₂∂_yū₁, with a whole-exterior L²_σ inverse bound. This is the (T3)-type open statement of 124 §5, and it now carries the diagnosis of which term.
- (iii) Use a norm that penalises isotropic-scale u₂ relative to u₁ on the wake axis, e.g. an anisotropic weight or an Ḣ^{−s} in y. Not tested.

## Self-referee

1. **Whole plane versus exterior.** Output is measured on ℝ², an upper bound for the exterior block. Input is u ∈ L²_σ(box) with the coefficient cut at r > R₁, which is the parametrix exterior block. The Dirichlet condition at r = R₁ is not imposed (core's job). With it, the u₂-at-scale-ℓ mode is only mildly affected, since it lives at x ~ 2R₁.
2. **Periodic box**, 3× padding. The P-convergence of the reference form is checked at 1e-5, but the P-dependence of ‖K‖ itself was only checked for the fixed field. For Leray on the periodic box, Y_box = 7.2R₁ ≥ the mode scale.
3. **Beyond r = 98 the mean flow is the Gaussian/Oseen asymptotic with F = 1.466.** The DNS shows 30 % deviation at r = 95 (§2). At R₁ = 30–50 the real near wake gives *lower* ‖K‖ than the Gaussian model (2.13 vs 2.55), so the far-field assumption could move the R₁ ≥ 100 numbers by ~15 %. **The verdict "> 1" does not depend on this**: every run is ≥ 1.2.
4. **§3 is qualitative.** It relies on the Stein–Weiss inequality on homogeneous groups (literature, not re-proved here) and on 83's c_M majorant (IND there). It only shows finiteness.
5. **eigsh tol 1e-4.** Grids are coarse at R₁ = 1000 (h_y/σ ≈ 0.5). The R₁ = 3000 point is missing because of OOM, so the crossing R₁ is an extrapolation.
6. **K is linear in F.** Contraction at R₁ = 100 would need F ≲ 0.73, half the real deficit. No tuning of F rescues it.
