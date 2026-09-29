# 63 patch — A6′ / A13 repointed to 78's joint (T ⊕ Ê) Schur block

2026-09-28 (v3, round v22: Changes 3–4 amended per REFEREE "round v21 — 91"). Answers REFEREE "82" §1 BLOCKER ("repoint 63's A6′ and A13 to 78 §4; delete the 'L_EE⁻¹ exact (59)' cell"). **63_NORM_A.md itself is NOT edited**; apply the four replacements below. 02 not edited. Derivations and numbers: 91_A13_V2.md, `scripts/a13b_fc_kp.py`.

Line numbers refer to 63_NORM_A.md as of 2026-09-28 (after 82's amendment).

## Change 1 — line 4 (amendment header)
**Replace**
> **Amended by 82 (2026-09-28):** block-table rows A6′ and A13 and §3.1's E-ii sentence now carry the E(ii) replacement terms derived in 82 §1 (REFEREE 71–73 gap). Nothing else changed.

**with**
> **Amended by 82, then re-pointed by 91 (2026-09-28):** block-table rows A6′ and A13 and §3.1's E-ii sentence now point to 78 §4 (one Schur block over T̂ = T ⊕ Ê with the certified C). 82 §1's Gauss–Seidel attachment is WITHDRAWN (its premise, an exact L_EE⁻¹ on 𝒱, is false by 78 F1). Nothing else changed.

## Change 2 — line 99 (row A6′), whole row
**Replace** the row beginning `| **A6′** | energy time tail GP-E (E-ii only), attached block-Gauss–Seidel …` **with**

| **A6′** | Ê time tail (E-ii only; 78 F1: Ê = {v ∈ H², div v = 0, v = 0 on ∂D}, ψ″(R₁) and flux free), inside **one Schur block over T̂ = T ⊕ Ê** against the same certified C (78 §4.1): A_D = [[C + CL_{cT̂}Σ̂⁻¹L_{T̂c}C, −CL_{cT̂}Σ̂⁻¹], [−Σ̂⁻¹L_{T̂c}C, Σ̂⁻¹]]. Ê rows of A: a_GS = θ_g dΓ̂_E(m̂_gt λ_tc + λ_gc), a_GT = θ_g Γ̂_E m̂_gt d, a_GE = θ_g Γ̂_E d; Ê columns: a_SE = d(κ_ct g_T ℓ^Y + κ_cg Γ̂_E), a_TE = θ_T g_T ℓ^Y d | ‖Σ̂⁻¹‖ blocks ≤ g_T d, g_Tℓ^Y d, Γ̂_E m̂_gt d, Γ̂_E d with d = 1/(1 − ρ̂), ρ̂ = m̂_gt ℓ^Y (78 §4.2); λ_gc := ‖wL_gcC‖_{band L²→Y_E} is a **composite** (norm-product fallback ℓ_gc^X·κ_Q^B ≈ 2e3 is unusable) | 78 §2, §4, 91 §2 | per unit (78 plug-ins): a_GS 62.6θ_g, a_GT 61.4θ_g, a_GE 1.22θ_g, a_SE 37.1, a_TE 1.85θ_T; Stokes-scale λ_gc ≈ 1.36 c_nn (91 §2.3; placeholder 1, a_GS +0.7 %) | algebra PROVED (78 §4.1, REFEREE 78–79); Σ̂⁻¹ bounds PROVED given ρ̂ < 1; **joint block NOT certified** (ρ̂ rests on composites); values IND; g←P̃ OPEN (REFEREE 78); §8 NK numbers SUPERSEDED | certinv band composites r₁, r₀ (→ λ_gc, κ_gct, s_gc), λ_tc^B; basis-only σ_ct (91 §3); Ê constants at the adopted α |

## Change 3 — line 106 (row A13), whole row
**Replace** the row beginning `| **A13** | wall class 𝔄_w, 𝔅_w …` **with**

| **A13** | wall class 𝔄_w, 𝔅_w (Z₀ entries Z_tc, Z_ct; **not** ‖A‖ blocks) — **E-i only**. Under **E-ii** there are **no separate A13 entries**: in 78's joint Schur block the core↔time-tail couplings are c←g = t←g = g←t = g←g = **0** in Z₀ (exact), and what remains is (i) the ε-rows g←c = θ_gεA_g, t←c = θ_TεA_t, c←c = εA_c with A_g = dΓ̂_E(m̂_gtβ + ℓ_gc^X), A_t = dg_T(β + ℓ^Yℓ_gc^X), A_c (78 §0.1 item 9; κ_cg inside), and (ii) the invertibility condition **ρ̂ = m̂_gt ℓ^Y < 1** of Σ̂ (not a Z₀ entry) | §3 (E-i); 78 §4.2–4.3 and 91 (E-ii) | 30 §6.2, this file; 78, 91 | E-i: unknown; crude 𝔄_w ≤ 8.0e-3·κ_band; crude 𝔅_w^J ≈ 20 (too weak, §3.4). E-ii: **ℓ_gc^X = w⁺f_c ≤ 2.02** (f_c ≤ 0.114, Lemma 69-G, PROVED; enters only ε-amplified, ≤ 4 % of A_g); A_g 63.9, A_t 183, A_c 2111 / 373 (78, IND); pure T↔Ê loop m_gtℓ^Y_tg = **0.12** (main row; 82's 0.96–2.6 withdrawn); **σ_ct(doc 80) ≥ 0.990** (C-R lower bound, 91 §3.3); Stokes-core proxy on doc 80: λ_tc^B ≈ 2.90 (L_tc Stokes cross 1.98), κ_c ≈ 1.16 → **ρ̂ ≈ 3.4** (91 §3.4, IND) | E-i: values OPEN. E-ii: zeros and formulas PROVED (78). **Norms:** all core data in Y_S (A-dual over J); ‖L_tcC‖_{Y_S} = ‖L_tcC‖_{L²} because C reads only Π_{AJ}f (Lemma 91-N, PROVED). **Lemma 91-T′ PROVED given the composites κ_c = ‖L_tcCL_ct^S‖ and λ_tc^B (Y_S → Y_T, incl. the L_tc Stokes cross)**, replacing κ_P^B; v2's "PROVED given λ_tc^B, σ_ct" holds only as the corollary κ_c ≤ λ_tc^B σ_ct with σ_ct measured in Y_S. ρ̂ < 1 needs λ_tc^B < 0.94 (κ_c = 0) / 0.52 (κ_c = 0.5) — **OPEN; FAILS on the proxy for doc 80's hierarchical tail**; passes (IND) only with the adjoint-Stokes-orthogonal tail T* plus far-element p ×2 (91 §3.6) | orbit, certinv (band composites r₁, r₀ with data Gram G_J⁻¹, λ_tc^B, κ_c, κ_cg; spec 91 §3.5); basis/architecture (tail choice T*, far p) |

## Change 4 — line 120 (§3.1, second sentence onward)
**Replace**
> Under E-ii there is no Bessel layer loop in D, and 𝔄_w, 𝔅_w are replaced by the time-direction core↔GP-E band terms of 47 §6 / 59 §4, now derived in the 75 Schur gluing in **82 §1** (e_c, e_t ↔ 𝔄_w; f_c ↔ 𝔅_w; see the A13 row).

**with**
> Under E-ii there is no Bessel layer loop in D. The time-direction core↔time-tail coupling of 47 §6 / 59 §4 is absorbed into **78 §4's single Schur block over T̂ = T ⊕ Ê**: its Z₀ entries between c, t and g vanish exactly, and it survives only as ε-amplifications (A_g, A_t, A_c) and the invertibility loop ρ̂ < 1 (see the A13 row and 91). 82 §1's Gauss–Seidel form (e_c, e_t, f_c, f_t) is withdrawn; its requirement f_c ≲ 1e-3 does not arise (91 §2.3), and at the Stokes scale it is not met (91 §2.2, IND).

## Not changed (checked)
- Line 21 (verdict row 6) and lines 270–280 speak of E-ii's target ≤ 1.1e-10 "before the core b-slot is known". They do not cite 82 §1 and are left alone; note they predate 78 §8 (whose NK numbers are themselves superseded, REFEREE 78–79).
- §3.2–§4 (𝔄_w, 𝔅_w procedure) are E-i only and unaffected.

## Status (v3)

| item | status | evidence |
|---|---|---|
| Changes 1, 2, 4 (text) | CLOSED (Change 4 relabelled IND per REFEREE v21) | this file |
| Change 3 label (REFEREE v21 must-fix 3) | CLOSED: it now carries Lemma 91-N / 91-T′ and the norm caveat | 91 §3.0–§3.1 |
| Values in Change 3 | IND (proxy); ρ̂ < 1 OPEN | 91 §3.3–§3.4 |

## Self-referee
- Change 2's A6′ row still quotes "λ_tc" in a_GS and "certinv band composites r₁, r₀ … λ_tc^B; basis-only σ_ct". This is consistent with 91-T′, since σ_ct is now only needed through κ_c. The A6′ row is left as it is so that 63 changes minimally. The deciding input list is the one in Change 3.
- None of these numbers are PROVED closure numbers. The row says FAIL on the proxy, not "not closable": certinv on the real C̃ decides.
