# ASM_NORM — X-norm convention, Ω-weight, phase condition, Strouhal (assembly item asm-norm-convention, prefix asm_norm_)
Pure mathematics. Nothing was run; I only read spec_core.py, spec_orbit.py and asm_nk_inputs_indicative.json.
No MORNING_RUNS entry: no small computation closes a gap here. Directive followed: hand over computation only when absolutely sure, with the referee's agreement, that it closes a gap.
Builds on ASM_YNORM §1–2 (the fixed X/Y) and PHASE_BORDER §1–2. Nothing here duplicates them; this item fixes the conventions they left open.

## 1. Nondimensionalization (read from spec_core.py lines 6–12, 155–159)
- Cylinder of radius 1, so D = 2. U∞ = 1. ν = 2/Re, so ν = 0.04 at Re = 50 (the same as ASM_THEOREM §0).
- Time: τ = Ω t ∈ [0, 2π). The vorticity row is νΔω − J(ψ, ω) − Ω ∂_τ ω, so the period is T = 2π/Ω in convective units (radius/U∞).
- **St = f·D/U∞ = (Ω/2π)·2 = Ω/π, i.e. St = Ω·D/(2πU) with D = 2 and U = 1.** [PROVED: a definition check]
- **Harness consequence (ERROR in asm_nk_inputs_indicative.json):** that file uses D = U = 1, Om_bar = 0.9016 and St_scale = "1". That is the wrong convention for this project. The correct inputs are **St_scale = "2"** (the harness prints St_scale·Ω/(2π)) and **Om_bar = the forward team's Ω**. For the placeholder St = 0.1435 this gives Ω ≈ 0.4508, consistent with Ω_c = 0.3567 at onset (St = 0.1135). The file is INDICATIVE only, so no certified number is affected. Any final input JSON must use St_scale = "2".

## 2. The X-norm (fixed)
x = (U, Ω, D) with U = {ψ_k, ω_k}, |k| ≤ K plus the tail, as in ASM_YNORM §2:
  ‖x‖_X = a + b + c + d + e + w_D|D| + G(U),   **c = w_Ω|Ω|**,
where a, b, d, e are the Ŵ-weighted sup seminorms of ASM_YNORM §2 (Ŵ² = (1+r)(1+min(r−x₁,1)), ρ ≥ 1), and G is the graph term of ASM_THEOREM §8.2.
Every term is a nonnegative seminorm. a+b+d+e+G is a norm on the U-component (a controls ∇ψ_k, the wall row ψ_k(1) = 0 fixes the constant; b+e control ω). Adding w_Ω|Ω| + w_D|D| therefore gives a norm on the product space.
**Adopted: w_Ω = 1, w_D = 1.** Reason: ASM_YNORM §5 shows that rescaling w_Ω only moves a factor between Lip and the Ω-row of A. The cheap choice w_Ω = 1 also keeps the Ω-column of DF of size O(d(x̄)) (Lemma 2). The option w_Ω = 1+ℓ₁+m₁ remains available. If it is used, the harness input must be Om_weight = w_Ω.

**Lemma 1 (Ω and D enclosure).** For every x: |Ω − Ω̄| ≤ ‖x − x̄‖_X / w_Ω and |D − D̄| ≤ ‖x − x̄‖_X / w_D. Hence, if NK gives a zero x* with ‖x* − x̄‖_X ≤ r₀, then
  St* = Ω*/π ∈ [(Ω̄ − r₀/w_Ω)/π, (Ω̄ + r₀/w_Ω)/π].
Proof. ‖x−x̄‖_X is a sum of nonnegative terms, one of which is c(x−x̄) = w_Ω|Ω−Ω̄|. Drop the others. The same holds for D. ∎ [PROVED]
Remark: this is exactly asm_nk_check.py line 30 (dO = r0/w). So harness caveat 2 of the referee is closed for the X of ASM_YNORM, provided the harness input Om_weight equals the w_Ω actually used in computing ‖A‖, Z₀ and Lip.

**Lemma 2 (the Ω-column is bounded).** At k ≠ 0 the interior part of D_ΩF(x̄) is b̄ = {−ik ω̄_k}. In Y1 (Σρ^{|k|} sup Ŵ³|g_k|):
  ‖D_ΩF_int(x̄)·h_Ω‖_Y ≤ Σ_{k≠0} ρ^{|k|}|k| sup Ŵ³|ω̄_k| · |h_Ω| = d(x̄)·c(h)/w_Ω.
At k = 0 the term Ω∂_τω₀ is identically 0. The DtN rows add (ℓ₁+m₁)-type terms times the trace t_k(ω̄) ≤ d(x̄) (ASM_YNORM §3). So DF(x̄) is bounded X → Y in its Ω-column. [PROVED for the interior; the DtN part carries the named constants of ASM_YNORM]

## 3. The phase condition in F
F(x) = (F_U(U,Ω) [interior + wall + DtN rows],  g_D(U) − D,  p(U)), with
  **p(U) = Im Σ_j conj(φ_j) ω̂₁(z_j)**.
This is the forward team's discrete phase row: spec_orbit.py uses phiref = q/|q|² (the Hopf mode on the collocation nodes z_j), and the NK point is in mode 'fixRe'. It is a finite sum of point values, so it is a continuous linear functional on X, with no approximation:
  |p(h)| ≤ C_φ · sup Ŵ³|h_{ω,1}| ≤ (C_φ/ρ)·d(h),   C_φ := Σ_j |φ_j| Ŵ(z_j)^{−3}.
Y6 = |p| + |g_D − D|. The row is linear, so it contributes 0 to Lip. If C_φ/ρ ≫ 1, rescale φ by a constant, which is allowed because the zero set does not change. [PROVED]
FLAG for forward/nk_: at Re = 50 with Re fixed, F must contain only the Im row. The Re row (amplitude = eps) must be dropped, or else Re must be kept as an unknown. The square system is (U, Ω, D) against (F_U, g_D, p). Please confirm that 'fixRe' does exactly this.
The same rows (with the same C_φ) are used in the uniqueness statement too. p is S-invariant (PHASE_BORDER §3), so the whole setting restricts to Fix(S).

## 4. The phase condition is necessary: without it, Z₀ < 1 is impossible
**Proposition 3.** Let F₀ = (F_U, g_D − D), with no phase row and with Ω either fixed or unknown. Suppose there is a true orbit x* with F₀(x*) = 0 and v* := ∂_τ x* ≠ 0 (a genuinely periodic, non-steady orbit). Then no A (injective or not) and no r > 0 can satisfy the NK hypotheses Z₀ + Z₂r < 1, Y ≤ (1 − Z₀ − Z₂r/2)r with x* ∈ B(x̄, r).
Proof. T_s (time shift, (T_sU)_k = e^{iks}U_k, with Ω and D fixed) maps zeros to zeros: F₀(T_s x*) = T_s F₀(x*) = 0. The Ŵ-weights do not depend on τ, so every seminorm in §2 is T_s-invariant. Each seminorm is a ρ^{|k|}-weighted sum over k of per-harmonic terms, and (T_s x* − x*)_k = (e^{iks} − 1)x*_k with |e^{iks} − 1| ≤ 2. So ‖T_s x* − x*‖_X → 0 as s → 0 by dominated convergence over k (the sum for x* is finite). For small s ≠ 0, T_s x* ≠ x* (since v* ≠ 0 and the orbit is not steady) and lies in B(x̄, r*) for every r* > ‖x*−x̄‖. That gives a continuum of zeros, which contradicts the NK uniqueness conclusion. [PROVED]
Also, quantitatively: DF₀(x*)v* = 0, so ‖(I − A DF₀(x̄))v*‖ ≥ ‖v*‖ − ‖A‖·Lip·‖x̄ − x*‖·‖v*‖, i.e. Z₀ ≥ 1 − ‖A‖Lip‖x̄−x*‖. If Ω is unknown and there is no row, the system is underdetermined and DF₀ has the kernel (v*, 0, 0). [PROVED]

## 5. The phase condition makes DF(x̄) invertible, so Z₀ < 1 is attainable
**Proposition 4.** Assume (H1) D_UF_U(x*) : X_U → Y_U is Fredholm of index 0, (H2) Floquet multiplier 1 of x* is algebraically simple (in Fix(S) is enough), and (H3) transversality: p(v*) = Re Σ_j conj(φ_j) ω*₁(z_j) ≠ 0. Then DF(x*) : X → Y is invertible. Also, for every x̄ with ‖x̄ − x*‖_X < 1/(Lip·‖DF(x*)^{−1}‖), DF(x̄) is invertible, and A := DF(x̄)^{−1} gives Z₀ = 0. Any A with ‖A − DF(x̄)^{−1}‖·‖DF(x̄)‖ < 1 gives Z₀ < 1.
Proof. The D row has coefficient −1 in D, so it is block-triangular and eliminated exactly (D is determined by U). What remains is the bordered operator [[A_U, b],[p′, 0]] with b = D_ΩF_U, which is bounded by Lemma 2 and continuous in p′ by §3. Injectivity is the argument of PHASE_BORDER §2, which is a finite-codimension argument valid for any Fredholm index-0 A_U, not only in finite dimension. By (H2), ker A_U = span{v*} and ⟨w*, b⟩ ≠ 0. From DG(z,s) = 0 we get s = 0, then z = c v*, then c·p(v*) = 0, so c = 0 by (H3). Bordering by one row and one bounded column keeps index 0, so DG is injective and hence invertible (bounded inverse by the open mapping theorem). The perturbation statement is the Neumann series with ‖DF(x̄) − DF(x*)‖ ≤ Lip‖x̄ − x*‖ (ASM_YNORM §0, centred Lipschitz; this also holds centred at x* by the same monomial count). Z₀ = ‖I − A DF(x̄)‖ ≤ ‖A − DF(x̄)^{−1}‖·‖DF(x̄)‖. ∎ [PROVED given H1–H3]
Status of the hypotheses:
- H1: MISSING as a proof in the Ŵ spaces. It is plausible because it is an Oseen-type exterior operator with a DtN closure, but N5.7 (ASM_N57) shows that the k = 0 mapping properties are delicate. This is the same gap as ‖A‖ < ∞, and nothing new is added here.
- H2: numerical only. The bordered σ_min = 5.07e-8 (the unbordered isolated value 1.15e-9 is removed, ×44), PHASE_BORDER §4. It is not certified. It is also not an input to NK: a certified Z₀ < 1 implies DF(x̄) injective a posteriori, so H2 is a consistency expectation, not a lemma the final theorem needs.
- H3: measured, phase row on ∂_τx = 0.421 (old FD orbit, raw scaling). For the phiref of spec_orbit.py it is also true by construction: phiref is normalized so that ⟨φ, ω̂₁⟩ = eps > 0 is real and nonzero, so p(v) = Re⟨φ, ω̂₁⟩ = eps (to leading order in eps) is ≠ 0. [ARGUED; exact value on x̄ is a one-line read-off once x̄ exists]
Important logical point for the final theorem: Z₀ < 1 is VERIFIED by computation, not deduced from Prop. 4. Prop. 4 only shows that the phase-bordered F is not obstructed. Prop. 3 shows that the unbordered F is obstructed.

## 6. Summary for the harness (asm_nk_check.py inputs)
| input | value | status |
|---|---|---|
| Om_weight | 1 (= w_Ω of ASM_YNORM) | DECIDED |
| St_scale | **2** (D = 2, U = 1; St = Ω/π) | PROVED; the indicative JSON's "1" is wrong |
| Om_bar | forward team's Ω at Re = 50 (τ = Ωt convention) | pending x̄ |
| F rows | F_U, g_D − D, p = Im Σ conj(φ_j) ω̂₁(z_j) (Im row only) | DECIDED; forward to confirm 'fixRe' |
| C_φ = Σ|φ_j| Ŵ(z_j)^{−3} | finite (a finite sum) | value pending x̄/phiref |
Remaining: H1 (Fredholm index 0 in Ŵ spaces, tied to N5.7), the numerical values of C_φ and p(v̄) on the certified x̄, and the corrected JSON once inputs exist.
