# 98 — g←P̃: the A-block pressure column into the time tail Ê (round v22, item A5)

2026-09-27. Answers REFEREE "referee of 78–79" (g←P̃ CORRECTION, MAJOR) and 02 l.711. Inputs: 78 §§2, 4.2, 5; 66 §3 and R1; 59 §§1–2; 72 §1; 08 §2 (χ); 18 (W, p̂); `scripts/extnorm_choice.json`. Script: `scripts/gpt_ptilde.py` (arb, <1 s), log `cert/gpt_ptilde.log`. **02 was not edited, and neither was any other proof file.**

## 0. Result

**Decision: fix (b).** g←P̃ is booked as an explicit constant, and the bound needs **no boundary condition on P̃ at either circle**. Fix (a) (Q_DD) is analysed in §2 and kept only as an optional refinement, because its zero depends on a restriction of the P̃ unknown space that is not available.

| entry | 78 (claimed) | 98 (PROVED formula; constant arb, 78 plug-ins IND) |
|---|---|---|
| g←P̃ | 0 | **Γ̂_E d G_P θ_g/θ_P = 0.0476 θ_g/θ_P** |
| t←P̃ | (not listed) | g_Tℓ^Y d G_P θ_T/θ_P = **0.0719 θ_T/θ_P** |
| c←P̃ | (not listed) | d(κ_ct g_Tℓ^Y + κ_cgΓ̂_E)G_P/θ_P = **1.443/θ_P** (κ_Q^B = 1e3) |
| G_P | — | **C_tr·√K_E/(1+K_E) = 0.038908** (K_E = 290); C_tr = 0.664861 (arb) |

These are ≈ 4.6 % of the corresponding lift entries (g←ℓ = 1.03), so they fit easily inside the row-g/ℓ slack. Across the K_E range 206–349, g←P̃ = 0.056–0.043.

## 1. The column

**Statement of the defect (referee, confirmed).** Let q ∈ H¹(A) and let q̃ be its zero extension to D. Then 1_A∇q = ∇q̃ − [q]·n δ at the circles where q ≠ 0. The Ê rows are strong and Leray-projected (78 F1): P L v = P f in H. So the P̃ column contributes the datum P(1_A∇P̃). Against φ ∈ H this is

  ⟨1_A∇q, φ⟩ = ∮_{99} qφ_r − ∮_{98} qφ_r.

With Q_D, only the r = 99 term vanishes. 78 §5.1's "= 0" is therefore false.

**Lemma 98-1 [PROVED].** For every q ∈ H¹(A), with no boundary condition,

  ‖P(1_A∇q)‖_{L²(D)} ≤ ‖∇q‖_{L²(A)} ≤ C_tr·sup_A W|∇q|,  where C_tr² := ∫_A W⁻² dx.

*Proof.* P is an orthogonal projection, so ‖P‖ = 1. Then apply Cauchy–Schwarz with the weight. ∎

**C_tr, computed exactly.** W² = (1+r)(1+r−r cos θ), and ∫₀^{2π}dθ/(1+r−r cos θ) = 2π/√(1+2r). Hence

  C_tr² = 2π∫_{98}^{99} r dr/((1+r)√(1+2r)) ∈ [0.442040184957 ± 3e-13]  (arb).

The closed-form bound 2π·98/(99√197) = 0.443137 is also valid, because the integrand is decreasing. This gives **C_tr = 0.664861**. The crude √|A|/W_min is 2.500, so using the weight inside the integral gains ×3.8.

**Harmonic weights.** The Ê data norm is (Σ_{|k|≥K_E} k‖·‖²)^{½}, with w_k = |k|^{½}. The P̃ slot in the e group carries ω_k = (1+K_E)^{1−s}(1+|k|)^s (split norm, extnorm_choice s = 1). The same bound holds under 12's ℓ¹(1+|k|). Then

  ‖wP(1_A∇P̃)‖_{Y_E} ≤ C_tr·sup_{k≥K_E}(√k/ω_k)·‖P̃‖_{X_P}.

√k/(1+k)^s is decreasing for k(2s−1) > 1. That holds for s ≥ ¾ and k ≥ 3. So the sup sits at k = K_E: **√290/291 = 0.058520**, confirmed by the script at k = K, K+1, 2K and 100K for s = ¾ and s = 1. The p̂ component sup W|P̃| is not used; only sup W|∇P̃| is.

**Entries.** P̃ enters DF only in the Ê rows (among the T̂ rows; see F-1 below). Through A_D's columns (78 §4.2) this gives the three entries of §0, exactly as for the lift in 78 §5.2 with G_ℓ replaced by G_P. There is no Z₂ term, since the column is linear.

## 2. Fix (a), Q_DD (Dirichlet at 98 and 99): analysis

| check | result |
|---|---|
| g←P̃ | = 0 exactly if P̃ ∈ H¹₀(A): 1_A∇q = ∇q̃ with q̃ ∈ H¹(D), and P kills it. t←P̃ = c←P̃ = 0 as well |
| Ê space, its inverse (59 §2 / 78 §2.3: Γ_E, x_A, y, z), K_E | **unchanged.** None of them contains P̃; the rows are Leray-projected |
| four structural zeros (c←g, t←g, g←t, g←g) | **unchanged.** They are Schur algebra over T̂ (78 §4.1), which is P̃-free |
| Lemma 3′ (66 §3.1) | survives. It needs p̃ ∈ H¹ with p̃(100) = 0. χ(98) = 0 (08 §2), so χp̃ has no layer at 98 either way, and range(Q_DD) ⊂ range(Q_D) |
| P←t = 0 | survives: Q_DD is an orthogonal projection, so Q_DD(I−Q_DD) = 0 and ‖Q_DD‖ = 1 |
| C_TA | unchanged: ‖R_t‖ = ‖(I−Q_DD)L u_t‖ ≤ ‖L u_t‖ |
| **cost** | The zero is a **column** statement, so it needs every P̃ in X_P to satisfy P̃(98,·) = 0, not just A's outputs. The reduced pressure's trace at r = 98 is a function of θ per harmonic, whereas a gauge removes only a constant. So restricting X_P to H¹₀(A) loses the true solution (representability). Keeping X_P unrestricted puts a harmonic-extension residual (I − ∇⁻¹Q_DD∇)P̃ ≠ 0 on the P̃←P̃ diagonal |

Verdict: (a) is sound for everything the referee asked about, but it moves the problem into the P-block. (b) costs 0.048 and changes nothing else.

## 3. Flags for other owners

- **F-1 (78/66 owner).** The same objection applies to the **99 pin**. If X_P is not restricted to q(99) = 0, a ∮_{99} term appears too. Lemma 98-1 covers both circles, so the g/t/c←P̃ entries above are valid **with no pin at all**. 78's "Dirichlet at 99 is load-bearing" sentence should be deleted for g←P̃; it remains load-bearing only for the Lemma 3′ / P-block use in 66 R1.
- **F-2 (T owner, possible MAJOR).** If the T rows at |k| < K_E also carry the P̃ column (Petrov–Galerkin tests Ay ∈ A(T)), the same jump term enters Σ_tt's data. Taking Y_T ≤ L² unweighted in k, the direct entry is ≤ g_T d C_tr·θ_T/θ_P ≈ 86·2.08·0.665 = **119 θ_T/θ_P** (IND). That is not small. It must either be shown to be structurally absent (if the T rows are pressure-free, i.e. Leray, with P̃ in the P-row only) or be booked. 78 does not discuss it.

## 4. Status

| item | status | evidence |
|---|---|---|
| 78 §5.1 "g←P̃ = 0" | **WITHDRAWN** (referee confirmed) | §1 |
| Lemma 98-1 (g←P̃ bound, no BC) | **CLOSED** (PROVED) | §1 |
| C_tr = 0.664861 | **CLOSED** (arb) | `cert/gpt_ptilde.log` |
| g←P̃ = 0.0476, t←P̃ = 0.0719, c←P̃ = 1.443 (θ-scaled) | REDUCED: formula PROVED, value IND via 78's Γ̂_E, d, ℓ^Y, κ (joint block not certified, 78 §4.2) | script |
| fix (a) Q_DD | analysed; not adopted (X_P representability) | §2 |
| F-1 (99 pin), F-2 (T rows) | OPEN, flagged to owners | §3 |

## 5. Self-referee

- *Is ‖P‖ = 1 on the right space?* Yes. P is the L²(D) orthogonal projection onto H, and 1_A∇q ∈ L²(D) for every q ∈ H¹(A). The Ê datum norm is ‖wPf‖ (78 §2.1).
- *Is the bound wasteful?* The m = 0 trace part is an exact gradient (it extends by a constant), and per mode P recovers a factor ≈ tanh(|m| ln 98)/coth(|m| ln(99/98)) of the energy. That factor tends to 1 as |m| → ∞, so the gain is limited. It is not needed, because the entry is already 4.6 % of g←ℓ.
- *Is the weight direction right?* Y_E carries √k and X_P carries (1+k)^s ≥ √k, so the ratio is < 1 and largest at K_E. This would fail only if P̃ had no k-weight, i.e. G_P = 0.665·17.0: check this if the final extnorm drops the (1+|k|) factor on p̂.
- *Plug-ins.* Γ̂_E, d, ℓ^Y, κ_ct, κ_cg are 78's IND values, and the entries scale linearly with them. When 78 §4.2 is certified, re-run with the new numbers (they are inputs at the top of the script).
