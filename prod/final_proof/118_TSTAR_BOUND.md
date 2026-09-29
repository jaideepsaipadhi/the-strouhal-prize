# 118 — The tail inverse g_T on T* (round v23)

2026-09-28. Inputs: ROUND_V22_CONTEXT, 109 §1.3–1.4, 71 (T1), 78 (g_T = 73.1/0.85 = 86), 62 §4 (the (b) loss), 91, 97, REFEREE "108–112". No other file edited.

New scripts (float, IND):

| script | log | content |
|---|---|---|
| `tsb_ratio.py` | `tsb_ratio_p1.0.log` (partial: m = 0, k = 200 and 240; the sandbox killed the run at 9.7 min) | the transfer constant rc² = λ_max(G_T′, G_T) on 109's proxy |
| `tsb_level2.py` | `tsb_level2.log` (small m = 101 and 50; L80f m = 0 and 219; the m = 400 run may still be appending) | on T\* in 97's exact 1-D model: S2, Λ, sin², the Stokes-Schur coercivity, and ν‖Σ^S⁻¹‖ |

## 0. Result

**g_T(T\*) ≤ 1.16·g_T is NOT proved.** It is reduced to one production input, and every other ingredient is proved or better on T\* than on T_B.

| route | ratio g_T(T\*)/g_T | ρ̂ | status |
|---|---|---|---|
| A. Transfer lemma (§1): coset map T_B → T\* | **rc² ≈ 4.2–4.5** (≈ 1/sin²) | 3.8 | PROVED, useless |
| B. Direct energy estimate on T\* (§2) | **≤ (1 − 0.15)/(1 − q\*)**, which is ≤ 1 iff q\* ≤ 0.15 | **0.861** (at ratio 1) | REDUCED to q\* |
| thresholds | ×1.063 (ρ̂ = 0.913), ×1.163 (ρ̂ = 0.998) | — | IND (91 recursion) |

## 1. Route A: the transfer lemma [PROVED; negative]

**Lemma 118-A.** Let Π\*: T_B → T\*, t ↦ t − Jc(t), and rc² := sup ‖AΠ\*t‖²/‖At‖² = λ_max(G_T′, G_T). Then g_T(T\*) ≤ rc²·g_T(T_B).

*Proof.*
- A tail datum f defines the functional φ\*(t\*) = ⟨f, At\*⟩, with φ\* = 0 on J.
- The solution x of Lx = φ\* does not depend on the complement, and u\* = Π\*u_B. So ‖Au\*‖ ≤ rc·‖Au_B‖.
- u_B solves the T_B Schur problem with the datum t ↦ ⟨f, AΠ\*t⟩. Its dual norm is ≤ rc‖f‖.
- g_T(T_B) bounds ‖Au_B‖ by the minimal-L² representative, i.e. by the dual norm. ∎

**Value.** rc² = 4.22 (k = 200) and 4.50 (k = 240), with λ_min = 0.998 (doc 80, m = 0; `tsb_ratio_p1.0.log`). This is ≈ 1/sin²(0.222). So route A is exactly the naive angle loss, and ρ̂(86·4.5) = 3.83. **Any transfer argument through T_B loses the angle.** §1.4's quotient-norm route has the same defect: the datum φ\* differs from φ_B by the J-part ⟨f, AJc t⟩. So the quotient-norm Schur inverse is not complement-independent for field data.

## 2. Route B: direct coercivity on T\* [algebra PROVED; inputs IND]

**Lemma 118-B (angle-free Stokes Schur).** On T\*, the tail-row Stokes cross vanishes (L^S_tc = 0, by the definition of T\*). So for u ∈ T\*:

  Σ\* = L^S_tt + B_tt − B_tc L_cc⁻¹ L_ct,  and  Re⟨L^S u, Au⟩ = ν‖Au‖²  (exactly; the ikΩ term is imaginary).

The only Schur loss is P\* := B_tc L_cc⁻¹ L_ct. It is transport-only on the tail-row side. There is no Stokes P and no sin²/γ_Σ factor.

Checked in the 1-D model: coer/ν = 1.0000 and ν‖Σ^S⁻¹‖ = 1.0000 on T\* at every (m, k) (`tsb_level2.log`). The adjoint-cross residual is ≤ 9e-13.

**Level-2 inputs of 71 on T\*, in 97's exact model (`tsb_level2.log`):**

| layout, m | S2: T_B → T\* (k = 200 / 290) | Λ: T_B → T\* | sin²(J, T\*) |
|---|---|---|---|
| L80f, 0 | 0.861 → 0.803 / 0.799 | 6.76 → 7.22 | 0.205 / 0.181 |
| L80f, 219 | 0.746 → 0.670 / 0.668 | 7.19 → 7.70 | 0.227 / 0.199 |
| small, 101 | 3.415 → 3.070 / 3.066 | 9.55 → 10.07 | 0.361 / 0.285 |

On T\*, S2 is 7–10 % smaller and Λ is 5–7 % larger. So γ_T(T\*) ≥ γ_T(T_B) on these inputs: ‖T\*‖ ≤ 73.1.

**Conclusion of route B.** g_T(T\*) ≤ 73.1/(1 − q\*), where q\* := λ_max(sym P\*)₊/γ_T. The ratio to 86 is 0.85/(1 − q\*).
- ≤ 1 iff q\* ≤ 0.15. Then ρ̂ ≤ 0.861.
- ≤ 1.16 iff q\* ≤ 0.267.

A crude bound q\* ≤ κ_c·73.1 = 0.047·73.1 ≈ 3.4 does not close. It uses ‖B_tc‖ on the full core response with no skew-cancellation. The sharp q\* needs the transport core (C̃ with x̄).

## 3. Far-element p lever
p ×2 (109 §1.3): κ_c = 0.032 and threshold ×1.26. So route B then needs only q\* ≤ 0.33. I did not rerun p ≈ 1.3–1.35× (p 26–27). The proxy Setup exceeds the 10-min sandbox limit at this machine speed. For the pod: `OMP_NUM_THREADS=1 python3 scripts/tsb_ratio.py 1.35 > scripts/tsb_ratio_p1.35.log` and `px13_tstar.py 1.35`. Expected (interpolated, IND): κ_c ≈ 0.040, threshold ≈ ×1.2.

## 4. Status table

| item | status | evidence |
|---|---|---|
| Transfer lemma 118-A (g_T(T\*) ≤ rc²g_T) | CLOSED (PROVED); value 4.5, negative | §1, tsb_ratio |
| §1.4 quotient-norm route | CLOSED (negative): the field datum is complement-dependent | §1 |
| Stokes Schur on T\* is angle-free (coercivity ν) | CLOSED (PROVED identity + numerical check) | §2, tsb_level2 |
| Level-2 S2 and Λ on T\* ≤ / ≥ T_B | REDUCED (IND, 1-D model; 71-T1's proof assumes local/clamped tail fields, and T\* has core parts) | §2 |
| g_T(T\*) ≤ 1.16·g_T | **REDUCED to q\* = λ_max(sym B_tc L_cc⁻¹L_ct)/γ_T ≤ 0.267** (≤ 0.15 gives ratio ≤ 1, ρ̂ ≤ 0.861) | §2 |
| ρ̂ with a proved bound | FAIL (3.83 via route A); 0.861 conditional on q\* ≤ 0.15 | §0 |
| p 26–27 | OPEN (pod command given) | §3 |

## 5. Self-referee
- **S1.** 118-A is sharp only up to the product of two sups. Even the one-sided rc ≈ 2.1 gives ρ̂ = 1.81, so route A is dead either way.
- **S2.** 118-B's identity needs T\* to be defined with the *same* pairing as the Schur rows (⟨·, A·⟩). 109's T\* is. With −Δ vs −PΔ (71 R-blocker 7), the γ conversion applies unchanged.
- **S3.** The level-2 comparison is a Galerkin evaluation in a truncated model. It is not 71-T1's proof. T1 on T\* needs a separate argument, because T\* fields are not clamped at the run ends (71 §89 boundary term).
- **S4.** tsb_ratio covers only m = 0 (the run was killed). rc² is monotone in 1/sin², and sin² is smallest at m = 0, so the omitted rows would give smaller values. This does not change the negative verdict.
- **S5.** 62's 15 % (b) loss was measured for T⊥-type tails. q\* on T\* is a new quantity. It is plausibly smaller, because its tail-row factor B_tc has no Stokes part, but this is unverified.
