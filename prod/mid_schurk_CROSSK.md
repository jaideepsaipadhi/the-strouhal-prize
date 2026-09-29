# mid_schurk: cross-harmonic Schur bound for the U^osc coupling (item mid-coerx-cross-k-schur)

Pure mathematics. The only thing run was mid_schurk_check.py (under 2 s): a sympy identity plus closed-form threshold evaluations. No MORNING_RUNS entry.
Tags: PROVED / INPUT / INDICATIVE / MISSING.

## 0. Setting
D = {|x|>1}. The linearisation about the orbit, in velocity form, split into time harmonics, is
  (L v)_k = D_k v_k + sum_{l != 0} C_l v_{k-l},
with:
- D_k v = ikΩ v − νΔv + (U_0·∇)v + (v·∇)U_0 + ∇p, the mean-flow block (mid_coerx X1);
- C_l w = (U_l·∇)w + (w·∇)U_l + ∇p_l, with U^osc = sum_{1<=|l|<=K} U_l e^{ilΩt} and U_{−l} = conj(U_l).
C_{kk'} := C_{k−k'}, and the diagonal is C_{kk} = 0 because U_0 sits in D_k.

Space: every block uses V := {v ∈ Ḣ¹(D)², div v = 0, v = 0 on r = 1} with ‖v‖_V := ‖∇v‖_{L²}. Data are in V' (the Ḣ⁻¹ norm). The same norm is used for k = 0 and k ≠ 0; this is deliberate (see §4, remark 2).

Inputs:
- (I_k), k ≠ 0: the solution map S_k : V' → V of D_k has norm ≤ c_k. mid_coerx X1 with mid_glue (1.2′) gives c_k = √(k²Ω²+(ν+G_s)²)/(ν|k|Ω) in the Ḣ form [ACCEPTED_WITH_CAVEATS, G_s INDICATIVE]. c_k is decreasing in |k|, so max c_k = c_1.
- (I_0): the k = 0 exterior solution map S_0 : V' → V has norm ≤ δ_0. [OPEN: steady exterior Oseen, mid_coerx §3 and mid_extpm1]
- h_l := sup_{x∈D} |x| ln|x| |U_l(x)|, for 1 ≤ |l| ≤ K. [INPUT: tail_/forward team]

## 1. Coupling lemma [PROVED]
**(C1)** For v, φ ∈ V: |<C_l v, φ>| ≤ ‖ |U_l||v| ‖_{L²} ‖∇φ‖.

Proof. Integrate by parts with div U_l = div v = 0 and v = φ = 0 on the wall. This gives
  <C_l v, φ> = −∫ (U_l⊗v + v⊗U_l) : ∇φ̄.
Since div φ = 0, a multiple of I can be subtracted: M = U⊗v + v⊗U − (U·v)I is traceless and symmetric. Then
- |M|_F = √2 |U||v| (sympy identity, mid_schurk_check.py);
- the pairing only sees the symmetric part Dφ, and ‖Dφ‖ = ‖∇φ‖/√2 for φ ∈ V.
∎ (This is the same constant as mid_cdf, re-proved here independently.)

**(C2) Log-Hardy.** For v ∈ V: ∫_D |v|²/(r² ln² r) dx ≤ 4 ‖∇v‖².

Proof. Put s = ln r and f(s) = v(e^s, θ), so f(0) = 0. Then r dr |∂_r v|² = |f'|² ds, and ∫|v|²/(r² ln² r) r dr = ∫ |f|²/s² ds. The 1-D Hardy inequality with constant 4 finishes it. ∎

**Hence** ‖C_l‖_{V→V'} ≤ 2 h_l. This holds uniformly for every pair (k, k'), including k = 0 and k' = 0.

The weight is needed. Without it, V does not embed in L² (2-D exterior, mid_norms), and a bound of the form ‖U_l‖_∞‖v‖ is not available on V.

## 2. Theorem (cross-k Schur) [PROVED given I_k, I_0, h_l]
Let H_1 := sum_{1<=|l|<=K} h_l and H_2 := (sum_{1<=|l|<=K} h_l²)^{1/2}.

(a) **k ≠ 0 sub-block.** The Schur test on the matrix t_{kk'} = c_k · 2h_{k−k'} has row sums ≤ 2c_1H_1 and column sums ≤ 2c_1H_1. So
  q_≠ := ‖S_≠ C_≠≠‖ ≤ 2 c_1 H_1.
If q_≠ < 1, then H := D_≠ + C_≠≠ is uniquely solvable on ℓ²(V) and
  ‖H⁻¹‖ ≤ ĥ := c_1/(1 − q_≠).
(Solvability goes through the fixed point v = S(f − Cv). Each v_k = S_k(g_k) is the H¹ block solution, so D_k v_k is defined. Uniqueness follows from the block uniqueness.)

(b) **Coupling to k = 0.**
- ‖C_{0≠}‖_{ℓ²(V)→V'} ≤ 2H_2, because (C_{0≠}v) = sum_{k'} C_{−k'} v_{k'} and Cauchy–Schwarz applies.
- ‖C_{≠0}‖_{V→ℓ²(V')} ≤ 2H_2.

(c) **Schur closure.** Define
  **θ_k := 4 δ_0 ĥ H_2² < 1** (explicit smallness condition, together with q_≠ < 1).
If it holds, L is invertible on V ⊕ ℓ²(V). In the sum norm,
  ‖L⁻¹‖ ≤ B_P + B_Q, where B_P = (δ_0 + 2δ_0H_2ĥ)/(1 − θ_k) and B_Q = ĥ(1 + 2H_2B_P).
This is the ASM_SCHUR §1 algebra with a = δ_0, G = 2δ_0H_2, c = 2H_2 and d = ĥ.

Compared with a plain Neumann series on the whole block diagonal (the condition 2 max(δ_0, c_1)H_1 < 1), the Schur form puts δ_0 only into the product θ_k, so a large δ_0 is tolerated when H_2 is small.

(d) **Exterior-only variant.** Suppose U^osc is kept exactly inside r < R (certified), so that only U_l·1_{r>R} is treated as a perturbation. Then (C1)–(C2) still apply with the global Hardy inequality, using h_l(R) := sup_{r>R} r ln r |U_l|. Everything above holds with h_l → h_l(R). A commutation or trace term at r = R does not arise, because the cutoff multiplies the coefficient, not v.

## 3. Numbers [INDICATIVE]
Inputs: ν = 0.04, Ω = 0.3825, G_s = 2.83.
- c_k = 189, 97, 67, 53, 45 for k = 1..5.
- The q_≠ < 1 condition requires **H_1 < 1/(2c_1) ≈ 2.6e-3**.
- Whole exterior: the vortex-street amplitude |U_1| ~ 0.1–0.3 at x ~ 20 already forces h_1 ≳ x ln x |U_1| ~ 5–20. The perturbative treatment therefore **FAILS by 3–4 orders of magnitude**. This is consistent with mid_extpm1 (q ~ 6.4 at R = 25) and ASM_SCHUR §2 (c ~ 2.4 is not small).
- Exterior-only variant (d), with the model h_1(R) ~ 0.3 R ln R e^{−(R−20)/171} (decay length 1/(νΩ²) from DTN_HARMONIC_v2; amplitude guessed): 2c_1h_1(R) ~ 32 at R = 2000, 2.2 at R = 2500, 0.15 at R = 3000.
  - So R* ≈ 2.7e3 for q_≠ alone, higher once θ_k (which needs δ_0) is included.
  - This is far above mid_extpm1's R* ~ 180. The two use different norms: mid_extpm1 uses E_k-type norms with L² control, and V does not have that. See remark 2.

## 4. Remarks
1. What this proves: a rigorous, explicit sufficient condition (q_≠ < 1 and θ_k < 1) coupling the X1 blocks with the k = 0 block. It does not show the condition holds; §3 indicates that it holds only at very large R.
2. Why the numbers are bad, and the lever: c_1 ~ 1/ν comes from X1 being in pure Ḣ¹, and the Hardy loss r ln r comes from V lacking L². In the per-k norm E_k = ν‖∇v‖² + |k|Ω‖v‖², the k ≠ 0 ↔ k' ≠ 0 coupling is γ ≤ ‖U_l‖_∞/√(ν|k'|Ω) with no Hardy weight (PROVED by (C1) and ‖v‖ ≤ ‖v‖_{k'}/√(|k'|Ω)). But this needs block inverses d_k^E in E_k norms, which X1 does not provide. An E_k-norm version of X1 is MISSING. The naive energy estimate needs |k|Ω ≳ a²/(4εν), which is the Lemma-1 regime and does not reach low k. The k = 0 row can still take the weight-free bound γ_{0k'} ≤ ‖U_{k'}‖_∞/√(ν|k'|Ω) (PROVED). Only C_{≠0}, which acts on v_0 ∈ V, needs a weight, and there δ_0's own norm decides: if the k = 0 Oseen bound controls ‖v_0/w‖, use sup w|U_l| in place of 2h_l.
3. Recommended mixed variant: use E_k norms for k ≠ 0 and V for k = 0. Then θ_k = δ_0 · γ_{0≠} · ĥ^E · γ_{≠0}, with γ_{0≠} ≤ (sum_{k'} ‖U_{k'}‖²_∞/(ν|k'|Ω))^{1/2} and γ_{≠0} ≤ (sum_k (‖U_k‖_∞+2η_k)²/(ν|k|Ω))^{1/2}, where η_k = sup r ln r |∇U_k| (PROVED by the other-way integration by parts plus C2). This removes the 1/ν from c_1 but keeps a Hardy weight on ∇U_k.

## 5. Remains
- δ_0 (k = 0 exterior Oseen, OPEN).
- Rigorous h_l(R), η_k and ‖U_l‖_∞ enclosures (tail_).
- An E_k-norm version of X1 (d_k^E).
- The G_s caveat is inherited from X1.
No computation proposed. Hand-over rule respected: a run only when absolutely sure, with referee agreement, that it closes the gap.
