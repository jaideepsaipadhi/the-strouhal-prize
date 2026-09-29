# EWG_EXTERIOR — weighted decay beyond r = R via the Green/Cauchy representation (item ext-weighted-green, prefix ewg_)

Purely mathematical. The only computation was a few seconds evaluating the closed-form constants below
(scratchpad ewg_c2.py, double precision, not interval). **No MORNING_RUNS entry is proposed.** No small run closes
what remains (§8), because what remains needs mathematics.
Directive (for all 15 workers): hand over computation only when you are absolutely sure, with referee APPROVED in
MORNING_RUNS.md, that the small computation closes a specific gap.

Units: ν = 0.04, k₀ := 1/(2ν) = 12.5, Ω = 0.38249, R = 100. Ŵ(x)² = (1+r)(1+min(g(x),1)), where g(x) := |x| − x₁.
Harmonic k: L_k := ikΩ − νΔ + ∂₁ (the Oseen-periodic operator, linearized about e₁ beyond R), with κ_k = (k₀² + ikΩ/ν)^{1/2}.
Also a_k := Re κ_k and δ_k := a_k − k₀ > 0 for k ≠ 0.

## 0. Why the maximum principle lost e^{R/ν}, and why the Green representation does not  [PROVED]
A supersolution has to dominate the solution along the whole upstream side at once. The Green representation
transports each boundary point's data only along its own kernel, and that kernel carries the exact factor
e^{−k₀ g(x−y)}. Weights move through the kernel by Lemma W, which rests on the fact that g is subadditive.
Nothing in the argument compares upstream values with downstream values, so no e^{2k₀R} factor appears.

## 1. Lemma W (weight transport)  [PROVED]
g(y+z) ≤ g(y) + g(z), because |·| is subadditive and x₁ is linear. Also 1+min(a+b,1) ≤ (1+min(a,1))(1+min(b,1)), and 1+|y+z| ≤ (1+|y|)(1+|z|/(1+|y|)).
Hence, for |y| ≥ R and z = x − y:
  **Ŵ(x) ≤ Ŵ(y)·Ŵ_R(z),  Ŵ_R(z)² := (1+|z|/(1+R))(1+min(g(z),1)) ≤ 2(1+|z|/(1+R)).**
The cruder form Ŵ(x) ≤ Ŵ(y)Ŵ(z) also holds, but it loses R^{p/2}. The first version of the constants used it and gave values of 10⁵–10⁶; those were discarded.

## 2. Kernel bounds, every k  [PROVED]
s_k(z) = (2πν)⁻¹ e^{k₀z₁} K₀(κ_k|z|) solves L_k s_k = δ. The proof is the substitution ω = e^{k₀x₁}w, which gives L_k = −νe^{k₀x₁}(Δ − κ²).
From K_j(ζ) = ∫₀^∞ e^{−ζ cosh u} cosh(ju) du (Re ζ > 0) we get |K_j(κt)| ≤ K_j(at). Also e^{k₀z₁−at} = e^{−k₀g(z)−δt}. With t = |z| and u = at:
  |s_k(z)| ≤ (2πν)⁻¹ e^{−k₀g−δt} e^uK₀(u),
  |∇s_k(z)| ≤ (2πν)⁻¹ e^{−k₀g−δt} [k₀ e^uK₀(u) + |κ| e^uK₁(u)].
The Bessel bounds are e^uK₀(u) ≤ √(π/2u) for all u; e^uK₁(u) ≤ e/u for u ≤ 1 (since uK₁ ≤ 1); and e^uK₁(u) ≤ 1.5√(π/2u) for u ≥ 1.
Values (DLMF-exact square root, evaluated):

| k | 1 | 2 | 3 | 5 |
|---|---|---|---|---|
| δ_k | 5.85e-3 | 2.33e-2 | 5.21e-2 | 0.142 |
| 1/δ_k (decay length) | 171 | 42.9 | 19.2 | 7.0 |

For k = 0, δ = 0 and s₀ is the steady Oseen scalar kernel.

## 3. Two circle lemmas  [PROVED]
(C1) For x with |x| > R: ∮_{|y|=R} |x−y|^{−1/2} dS ≤ 4π√R.
  Proof: |x−y| ≥ ½|x*−y| (x* is the nearest point on the circle), and the chord is at least (2/π)·arc.
(C2) Gauss-type bound: ∮_{|y|=R} |n_y·(x−y)|/|x−y|² dS ≤ 2π, uniformly for |x| > R.
  Proof: x·y − R² = (r²−R²−|x−y|²)/2, and the exterior Poisson kernel (r²−R²)/(2πR|x−y|²) has integral 1.

## 4. Theorem G: Green/Cauchy representation  [PROVED]
Let ω solve L_kω = g in r > R, with the decay needed for the circle at infinity to drop out. That holds for k ≠ 0 by exponential decay. For k = 0 it holds when |ω| ≲ Ŵ⁻¹ and |∇ω| ≲ Ŵ⁻² (the X class): the term on the circle of radius ρ is O(ρ^{−1/2}).
The bilinear adjoint is L_k^t = ikΩ − νΔ − ∂₁, and L^t_y s_k(x−y) = δ_x. With φ = ω|_{r=R}, χ = ∂_rω|_{r=R} and n = e_r:
  ω(x) = ∫_{r>R} s_k(x−y) g(y) dy − ∮_{r=R} [ ν s_k(x−y) χ − ν φ ∂_{r_y}s_k(x−y) − cosθ_y s_k(x−y) φ ] dS_y.
**Calderón remark.** For an arbitrary pair (φ, χ), the right side defines u_G, which solves L_k u_G = g in r > R. Its exterior Cauchy data equal (φ, χ) minus the Cauchy data of an interior homogeneous field. That interior field vanishes exactly when the ω-DtN row holds, i.e. when χ = Λ_k φ.
So u_G *is* the exterior extension (G7), with no DtN operator norm needed. If the rows have defect ε, the extension moves by the same bounds of §5–6 applied to ε.

## 5. Theorem Ω: weighted vorticity beyond R  [PROVED, explicit constants]
Put X_tr = sup_θ Ŵ(R,θ)^p|φ| and Y_tr = sup_θ Ŵ(R,θ)^p|χ|. For the weights X uses (Y_tr ≤ Ŵ(R)·b_k·… ≤ 14.2 b_k), p = 3 for k ≠ 0 and p = 1 for k = 0 (component e).
Combining Theorem G, Lemma W, §2 and (C1)–(C2):
  **sup_{r>R} Ŵ^p|ω_k| ≤ C_φ X_tr + C_χ Y_tr + V_p sup_{r>R} Ŵ^p|g_k|**
with the following constants:
- C_χ = νT₀.
- C_φ = T₀ + νT₁.
- T₀ = 2^{p/2}(2πν)⁻¹√(π/2a)·A.
- νT₁ = 2^{p/2}(2π)⁻¹[2πe(|κ|/a)(1.02) + √(π/2a)(k₀+1.5|κ|)·A].
- For p = 3: A = 4π√R·G*, with G* = sup_t(1+t/(1+R))^{3/2}e^{−δt}.
- For p = 1: A = 6π√R, using t^{−1/2}(1+t/(1+R))^{1/2} ≤ t^{−1/2} + (1+R)^{−1/2}.
- V₃ = ∫_{ℝ²} Ŵ_R(z)³|s_k(z)| dz. It is bounded using the angular integral ∫e^{−k₀g}dφ ≤ √(π³/(2k₀t)) (FFA §2).

| k | p | C_φ | C_χ | V_p |
|---|---|---|---|---|
| 0 | 1 | 850 | 15.0 | **open (= Lemma O0, zero margin; see §8)** |
| 1 | 3 | 1848 | 32.7 | 3805 |
| 2 | 3 | 1136 | 20.0 | 334 |
| 3 | 3 | 1137 | 20.0 | 111 |
| 5 | 3 | 1138 | 19.9 | 34.4 |

For k ≥ 2, G* = 1 and the constants no longer depend on k. For k ≥ 1 they are uniform once δ_k ≥ 1.5/(1+R) (k ≥ 2 here).
The bound is uniform up to r = R, because the double layer is controlled by (C2).
Also [PROVED, FFA §3]: unweighted |ω_k| ≤ max_{r=R}|ω_k| when g = 0 (Kato).

**Sharpness [ESTIMATE, heuristic].** The constants are crude. The whole circle is integrated (A ∝ √R), and the e^{−k₀g} arc restriction is not used. A wake model, trace ~ X_tr R^{−3/2} with ω ~ trace·√(R/t)e^{−δt}, gives an intrinsic Ŵ³-amplification of about max(1, 1/(eδ_kR)) ≈ 0.6–1 for k = 1.
So the true constants are probably O(1–10), not 10³. The *growth* of V₃ at k = 1 (∝ 1/δ₁) is genuine: Ŵ³ is a poorly tuned exterior weight for k = 1, where the vorticity behaves like steady Oseen out to t ~ 171 > R.

**Negative remark [PROVED by the Oseen wake asymptotics].** For k = 0, sup Ŵ³|ω₀| is infinite whenever the drag is nonzero, since ω₀ ~ r⁻¹ in the wake. This is consistent with X, which uses e = sup Ŵ|ω₀| for k = 0. It must not be replaced by a d-type weight.

## 6. Theorem V: weighted velocity beyond R, k ≠ 0  [PROVED]
In r > R, v = K_BS[ω1_{r>R}] + h, where h is div- and curl-free, bounded, and h → 0 at ∞ (v_k → 0 for k ≠ 0).
(H) Exterior Poisson: h(x) = ∮(P − 1/(2πR))h dS, because the trace mean is h(∞) = 0. |P − 1/(2πR)|·2πR ≤ 2R(r+R)/(r−R)² ≤ 6R/r for r ≥ 3R. Hence
  sup Ŵ|h| ≤ √(2(1+6R))·sup_{r=R}|h|.
(BS) With |ω| ≤ D_ω(1+|y|)^{−3/2}, where D_ω = sup_{r>R}Ŵ³|ω_k|: split |y| < |x|/2 from the rest, and apply rearrangement with P_{3/2} = ½B(½,¼) = 2.622. This gives
  |K_BS(x)| ≤ 6.54 D_ω/√|x|.
Result, for R = 100:
  **sup_{r>R} Ŵ|v_k| ≤ 3.45·a_tr + 32.0·D_ω.**
- 3.45 = √(2·601/101).
- 32.0 = 9.29 (direct) + 22.7 (through the h-trace).
- a_tr = sup_θ Ŵ(R,θ)|v_k(R,θ)| is ≤ the X-component a_k by continuity.
- D_ω comes from §5.
There is no exponential loss. The √(1+6R) factor is absorbed by the trace weight Ŵ(R) ≥ √(1+R).

## 7. ∂_r at r = R for the DtN rows  [PROVED]
(a) The rows need no bound on the DtN operator (Calderón remark §4). The exterior normal derivative of the extension u_G equals χ, and χ is the one-sided value of X-bounded fields:
  |∂_rω_k(R,θ)| ≤ b_k Ŵ(R,θ)⁻²,  |∂_rψ_k| = |v_θ| ≤ a_k Ŵ⁻¹,  |∂_r v_k| ≤ A′_k Ŵ^{−3/2}.
  The last uses FFA Lemma A3, with its referee caveat on the "Ŵ varies ≤2×" step near the wake edge.
(b) If a trace-only bound is wanted (for example for the Laplace part Λ^Lap of the ψ-rows), note that Λ^Lap f = −R⁻¹H(∂_θ f), with H the circle Hilbert transform. From |cot(s/2)| ≤ 2/|s|:
  |Λ^Lap f(θ)| ≤ (2π^{α−1}/(αR))·[∂_θ f]_{C^α},  0 < α ≤ 1 (α = 1: ≤ (2/R) sup|∂_θ²f|).
  No sup-norm-only bound exists, since Λ is order 1. The same applies to ∂_r h in §6.
(c) Exterior Oseen-periodic Λ_k in L^∞(Ŵ³) (ASM ℓ₁): not needed under (a). A direct bound is still open (§8).

## 8. Verified vs estimated; what remains
- **PROVED (hand):** §0–§7 as marked. The constants are closed-form expressions, evaluated in double precision in seconds.
- **ESTIMATED:** the sharpness heuristic of §5 (true constants O(1–10)).
- **OPEN:**
  1. k = 0 volume term. This is Lemma O0: Y2 gives G with Ŵ²|G|, and the response in Ŵ¹ has zero margin; weighted A0 needs q′ > 3/2 while q′ = 3/2 is attained. Only the boundary part is closed here.
  2. k = 0 velocity. Ŵ¹ω₀ is too weak for Biot–Savart (the needed cancellation is ∫ω₀dx₂ = 0). The route is the Oseen-tensor Green formula with trace (v, ∂_rv, p). The p-trace can be recovered from X by the θ-momentum equation, ∂_θp = R e_θ·(−∂₁v − ν∇^⊥ω + f), and ∮E n dS = 0 kills the constant. ‖∇E‖ ≤ (2π)⁻¹[2/t² + 8k₀²√(π/(2k₀t))e^{−k₀g}] (k₀t ≥ 1) is derived, but the near-circle Oseen–Stokes remainder constant is not tracked.
  3. Sharper constants: arc restriction by e^{−k₀g}.
  4. The row-defect propagation (Calderón remark) must be written into the NK Y-bound bookkeeping.
- No MORNING_RUNS entry: no small computation closes items 1–4.
