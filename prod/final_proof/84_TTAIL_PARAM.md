# 84 — 78 §4–§8 redone under the exterior norm (A0 part 2): joint T⊕Ê Schur block, θ windows, Z₀, Z₂, target, thresholds for the pending edge constants

2026-09-28, round v22. Answers ROUND_V22_CONTEXT item A0 part 2 and REFEREE "78–79" (verdict: "§8 is superseded and must be re-run after the 79 norm decision"; open items "α ≥ s", "e→c, t reverse cost", "g←P̃ r = 98 trace", "ℓ←g trace").

**02_LEAF_LEDGER.md, 78 and every other proof file are NOT edited.** 78's scripts (`a4b_ttail.py`, `a4b_assemble.py`) are imported and not modified. Everything below is FLOAT and INDICATIVE unless it is labelled PROVED.

**Norm used** (A0, `scripts/extnorm_choice.json`, status FINAL, 83_EXTERIOR_NORM.md): **SPLIT, s = α = 1, ρ = 1, K_E = 290**:

  ‖v‖_X = Σ_{|k|<K_E}(1+|k|)N(v_k) + (Σ_{|k|≥K_E}((1+|k|)N(v_k))²)^{½}.

A0 supplies C_alg = 1.5 (PROVED, K_E ≥ 32) and r_c = f_ec = 1 (PROVED). The Ê weight is w_k = |k|^α with α = 1. The alternative norms are also run, for the verdict table: SP¾ (split, s = ¾), S1 and S¾ (weighted ℓ² throughout), and L1 (12 as it stands).

**Scripts** (all mine; each < 10 min on the 2-core box):

| script | output | content |
|---|---|---|
| `scripts/r78_param.py` | `r78_param.log/.json` | 78 §4–§7 entries parametric in (norm, α, K_E): Ê design, joint block, A_c/A_t/A_g, C_TA, E_x (routes (i)/(ii)), G_ℓ, M_P, T-row Lip rows re-booked in the norm (+ §5.2 sharpening). Note: the log predates the SP norms and the §5.2 sharpening; the SP numbers are in the logs below. |
| `scripts/r78_nk.py` | `r78_nk.log/.json` | first verdict pass (norms L1/S¾/S1, α ∈ [½, 1.75]) — superseded by r78_thresh for SP |
| `scripts/r78_thresh.py` | `r78_thresh_{SP1,SP0.75,S1_S0.75,L1}.log/.json` | per (norm, K_E, α, ε): Z₀*, the collar factor f*, single-constant thresholds, L_ℓg*, c_P*, θ_T/θ_g windows, F* — with a **g←P̃ column added** to 78's Z₀ list |
| `scripts/r78_main.py` | `r78_main_{290,340}.log`, `r78_main.json` | chosen norm: full entry list, ε*, the Z₂ breakdown, the Z₂ needed for F = 1e-12, and the F-thresholds |
| `scripts/r78_curve.py` | `r78_curve_{290,340}.log` | F*(f) as the collars → 0: the **zero-collar ceiling** |
| `scripts/r78_joint.py` | `r78_joint_290.log` | joint thresholds: collars × T-row Lip rows for F ≥ 1e-12 |

(`r78_diag.py` from an earlier pass had a syntax error and never ran; it has been deleted and replaced by `r78_thresh.py`.)

---

## 0. Bottom line

1. **Verdict under the chosen norm (SP1, α = 1): NK FAILS at every K_E ∈ {130, 200, 290, 340} and every ε ∈ {1e-3, 3e-4, 1e-5}** with the derived collar constants.
   - K_E = 130: no Ê form.
   - K_E = 200: ρ̂ ≥ 1.
   - K_E = 290 / 340: Z₀* = 7.5 / 5.1 / 2.4 (ε = 1e-3 / 3e-4 / 1e-5).
   - Z₀ < 1 needs **ε < ε* = 7.6e-7 (K_E 290) / 1.6e-6 (340)**, or 2.9e-7 / 1.1e-6 with A0's E_x.
   - Even then the best target is **F* ≈ 2e-18**, against the working 1e-12.
2. **Structural findings (PROVED):**
   - **(a) α = s is forced when g←P̃ is booked as a trace constant.** E_x < ∞ needs α ≥ s (REFEREE 79(b)). g←P̃ carries M_P = sup_{k≥K} k^α/W(k), which is finite iff α ≤ s. With Q_DD (option (a)) g←P̃ = 0 and only α ≥ s remains. A0's α = s = 1 satisfies both.
   - **(b) The T-row Lip rows in ℓ¹(1+|k|).** Booking them via the algebra constant costs ‖(1+k)‖²_{ℓ²(|k|<K)} ≈ 2K³/3. A Young-type bound (§5.2) cuts S_tt by 126× and S_gt by 6.4×.
   - **(c) The ceiling.** Even with C_TA = E_x = 0, F* ≤ **2.2e-14 (K_E 290) / 4.2e-14 (340)**. This is set by the Ê×T and Ê×Ê → T-row Lip rows (S_gt = 1.6e7, S_gg = 8.5e5) against a_SS ≈ A_core.
3. **Thresholds for the pending edge constants** (K_E = 290, P4 placeholders; exact forms in §8). Necessary for Z₀ < 1:

   | constant | condition | derived value |
   |---|---|---|
   | e←t collar | **C_TA < 1/(εA_t)**, i.e. 5.1e3 at ε = 1e-6 | 1.6e4 |
   | e←g collar | **E_x < 1/(εA_g)**, i.e. 1.3e3 at ε = 1e-6 | 1343 (A0: 5290) |
   | ℓ←g | **L_ℓg < 1/(Γ̂_E d G_ℓ) = 0.084** | — |
   | g←P̃ trace | **c_P < 1/(Γ̂_E d M_P E_x) = 1.2/E_x** | — |

   Reaching **F ≥ 1e-12** additionally needs **C_TA ≲ 15 and E_x ≲ 1.3**, *and* the T-row Lip rows (S_gt, S_gg, S_tt, …) cut by **≥ 100×**. For example, at T-row rows ×0.01: C_TA ≤ 5.5 and E_x ≤ 0.46.

---

## 1. What changes from 78 (conventions)

| item | 78 | 84 |
|---|---|---|
| exterior norm, v-slot | per-harmonic (the (1+\|k\|) weight not applied, 78 S7) | SPLIT s = 1: ℓ¹(1+\|k\|) below K_E, ℓ²(1+\|k\|) above |
| α | ½ | **1** (= s; §2). The Ê design is re-optimised at α = 1: λ = 5.9e-5, q = 0.624, Γ_E = 0.372, a₂ = 742, **c_∞ = 0.582** (78: 14.1) |
| C_TA (e←t) | max_k per harmonic, route (i) = 97.6 | **ℓ²_k(\|k\|<K) → ℓ¹(1+\|k\|) aggregate** of min(route (i), (ii)) at Λ_P = 6.025 with 79's Λ_R(k), Λ_c(k) = **1.609e4** (K 290), 1.90e4 (340); = A0's value (sharp, 79) |
| E_x (e←g) | single harmonic k = K | **sup_{k≥K}(1+k)·min(route (i), route (ii))(k)**, k ∈ [K, 1e6K] (log grid + growth test) = **1343** (290), 1281 (340); route (i) only: 4102 / 4039. A0's extn_scan: 5290 / 4628 (§4) |
| g←P̃ | 0 (Q_D; REFEREE: wrong) | 0 under Q_DD, or **Γ̂_E d M_P c_P θ_g/θ_e** (trace, option (b)); §2 |
| reverse edges z_ce, c_ΓΞ | — | × r_c = 1 (SPLIT; PROVED by A0). For the weighted-ℓ² norms: × √(Σ_{\|k\|<26}(1+\|k\|)^{2(1−s)}) (REFEREE 79(a)) |
| Lip_S core L₀ + L₁/σ_b | × 1 | × C_alg = 1.5 (A0: Lemma Q′ coefficient 1 → 3/2) |
| T-row Lip rows | per harmonic | aggregated in the norm (§5) |
| K_E values | 290 | 130, 200, 290, 340 |
| placeholders | P0–P7 | P4 of 78 (κ_Q^B = 4, ε_ℓ = 0, L_ℓg = 0.01, rest plug-ins; ε := Ep_X), plus a P5-type check (κ_ct = β = λ_tc = λ_gc = 0.3) |

---

## 2. g←P̃ (REFEREE 78–79 correction) and the α = s condition

**Option (a), Q_DD** (P̃ = 0 at r = 98 and 99). Then P̃ extended by zero lies in H¹(D), and ⟨∇P̃, Av⟩ = 0 for every Ê test, by 78 §5.1's argument (Av·n = 0 on ∂D, div Av = 0). This gives **g←P̃ = 0 [PROVED given Q_DD]**. Still OPEN (another agent, A4/A5): that 66's Lemma 3′ and P←t = 0 survive the second Dirichlet condition.

**Option (b), Q_D kept, trace booked.** Write 1_A∇P̃ = ∇q̃ + P̃(98,·)nδ₉₈. The Ê rows then see ⟨1_A∇P̃, Av⟩ = ∮₉₈ P̃ (Av)_r. Per harmonic this is bounded by c_P·n(P̃_k)·‖Av_k‖. The Ê datum carries w_k = |k|^α and the P̃ slot carries the exterior weight W(k). Hence:

  **g←P̃ = (θ_g/θ_e)·Γ̂_E·d·c_P·M_P,  M_P := sup_{k≥K_E} k^α/W(k)** [PROVED form],

and through the other rows of A_D:
- t←P̃ = θ_T g_T ℓ^Y d c_P M_P/θ_e;
- c←P̃ = d(κ_ct g_T ℓ^Y + κ_Q^B ℓ_cg Γ̂_E) c_P M_P/θ_e.

All three are added to 78's Z₀ list in `r78_thresh.py`.

**Lemma 84-α [PROVED].** Under SPLIT(s), W(k) = (1+K)^{1−s}(1+k)^s for k ≥ K, so M_P < ∞ iff α ≤ s. At α = s = 1, M_P = sup k/(1+k) = 1. Under L1, M_P < ∞ iff α ≤ 1. E_x < ∞ requires α ≥ s (REFEREE 79(b): per harmonic (1+k)^s k^{−½} k^{½−α} with Λ_R ∝ k^{−½}). **So option (b) forces α = s exactly; option (a) only requires α ≥ s.** In the SP¾ rows at α = 1, `c_P* = –` is this effect (M_P = ∞).

A per-mode energy model of the trace (`r78_param.log` [2]) gives c_tr(m) = √(E_disc/E_A) ≤ 1 (→ 1 as m → ∞; 0.10 at m = 1). It is **a model, not the operator constant**: c_P must be derived by the g←P̃ agent, in the units of §8.

---

## 3. The joint Schur block over T ⊕ Ê (78 §4) at α = 1

The algebra of 78 §4.1 is unchanged, and so are the Schur zeros: c←t, c←g, t←t, t←g, g←t and g←g are all 0 in Z₀ [PROVED, REFEREE ✓]. Values from `r78_main_{290,340}.log` (float, IND; the composites c_nn = 1, κ_P^B = 0.1 and λ_tc^B = 0.5 are 78's placeholders):

| entry | 78 (α = ½, K 290) | **SP1, α = 1, K 290** | K 340 |
|---|---|---|---|
| ρ̂ = m̂_gt ℓ^Y | 0.519 | **0.548** | 0.365 |
| d = 1/(1 − ρ̂) | 2.08 | **2.21** | 1.57 |
| Γ̂_E | 0.588 | 0.376 | 0.311 |
| m̂_gt | 50.2 | **889** (w⁺ ∝ K^α) | 851 |
| ℓ^Y | 0.0103 | 6.2e-4 | 4.3e-4 |
| ℓ_gc^X | 2.02 | 35.8 | 36.7 |
| A_c (κ_Q^B = 4) | 373 | 1771 | 885 |
| A_t | 183 | 195 | 138 |
| A_g | 63.9 | **770** | 435 |
| G_ℓ (lift → Ê) | 0.844 | **14.4** (w_K = K^α) | 17.2 |

ρ̂ is nearly α-invariant: m̂_gt grows like K^α and ℓ^Y falls like K^{−α}, as 91 S6 predicted.

**K_E dependence (all norms; ρ̂ is norm-free):**
- **K_E = 130:** no Ê design with q ≤ 0.9. The smallest admissible K is 134 / 140 / 143 at α = ½ / 1 / 1.5 (`r78_param.log` [3b]).
- **K_E = 200:** ρ̂ = 1.66 / 1.74 / 1.83 / 2.02 at α = ½ / ¾ / 1 / 1.5, so **the joint block is not invertible**.

A0's extn_scan "Perron" values at K 160 / 200 borrow the K = 290 amplifications. **At K ≤ 200 there is no joint block to amplify.**

---

## 4. The collar entries e←t and e←g in the chosen norm

- **e←t = θ_e C_TA/θ_T.** C_TA = ‖diag c(k)‖_{ℓ²(|k|<K)→ℓ¹(1+|k|)} = (Σ_{|k|<K}((1+|k|)c(k))²)^{½}. This is sharp: it is ℓ² duality with per-k extremisers (REFEREE 79 ✓). The per-harmonic c(k) is the min of 79's route (i) and route (ii) at Λ_P = 6.025, e.g. 39.8 at k = 0, 10.1 at k = 16, 3.2 at k = 256. **C_TA = 1.609e4 (K 290) / 1.899e4 (K 340)**, identical to A0's.
- **e←g = θ_e E_x/θ_g**, with E_x = sup_{k≥K}(1+k)·e(k) and e(k) = min(r₁(k), r₂(k)):
  - r₁ is 78's route (i): Λ_R(k)ρ_R(k) plus the single-layer term Λ_S ν τ_tr/w_k.
  - r₂ is route (ii) applied to Ê, new here: (Λ_H a₀ + Λ_R(k)(a₀(1 + ν/98 + G_A) + a₁(2ν + 2v̄)) + νΛ_c(k)(√2 + 1)a₁)/w_k + the layer term. It is 79 §1.2's identity with v ∈ Ê in place of u_t. This is valid because v = 0 on ∂D and p̃(100) = 0, so the same commutator terms appear. Its label is **IND**, like 79's route (ii).
  - Results: **E_x = 1343 (290) / 1281 (340)**; route (i) alone gives 4102 / 4039.
  - A0 quotes 5290 / 4628. Both are (1+K)× a single-harmonic value; the gap is the route (ii) min plus design differences. **§8 states every threshold as a condition on E_x itself, so the discrepancy does not affect the conclusions.**
- Both collars are **pending inputs** (collar agent). The Λ_R and Λ_S inside them are still IND (78 S6).

---

## 5. Lip rows in the chosen norm

### 5.1 Re-booking (78 §7 formulas; weight factors from `r78_main`)
Every T-row row (the 66 Lemma-3′ rows landing in the exterior Y slot) is aggregated in X_ext. At K 290:
- Mt0 = ‖(1+k)‖_{ℓ²(|k|<K)} = 4043;
- Mt = ‖(1+k)Λ_R(k)/Λ_R(0)‖ = 340;
- Mg0 = sup_{k≥K}(1+k)(K/k)^α = 291;
- Mg (screened) = 18.1;
- C_alg = 1.502.

| row | 78 (per harmonic) | SP1, α = 1, K 290 |
|---|---|---|
| E×E → T-row (S_gg) | 2.75e3 | **8.52e5**/θ_g² |
| E×core → T-row (S_gc) | 358 | 576/θ_g |
| E×T → T-row (S_gt) | 1.81e3 | **1.60e7**/(θ_gθ_T) (after §5.2; 1.02e8 before) |
| (t,t) → T-row (S_tt) | 336 | **2.72e6**/θ_T² (after §5.2; 3.42e8 before) |
| (J,t) → T-row (S_Jt) | 37.3 | 1.90e4/θ_T |
| (c,t) Ω-class (S_Om_t) | 429 | 7.66e4/θ_T |
| Ω×E → T-row (S_Om_g) | 89.5 | 1321/θ_g |
| core×core → Y_E (E_cc) | 763 | **1.84e4** (∝ (2K)^α) |
| Ξ_Ω; Z₂ extras g / t / S | 40.0; 191 / … | 32.6; 155 / 56.8 / 392 |

A0's own scaling of the (t,t) row (5.6e8/θ_T²) matches the pre-§5.2 value (3.4e8).

### 5.2 Sharper T×T and T×Ê bounds [PROVED, elementary]
Write a for the T component (|j| < K, ℓ²-normalised) and b for the Ê component (normalised ‖(l/K)^α b_l‖_{ℓ²} ≤ 1).
- **Weight splitting.** (1+|j+l|) ≤ (1+|j|) + (1+|l|). With Young's inequality this gives **X(a∗a) ≤ Σ_k(1+|k|)|(a∗a)_k| ≤ 2‖(1+j)a‖_{ℓ¹}‖a‖_{ℓ¹} ≤ 2·Mt0·√(2K)**, replacing C_alg·Mt0². The high range of the output is ℓ², and ℓ² ≤ ℓ¹ there. This is 126× smaller.
- **Mixed term.** **X(a∗b) ≤ (1 + √(2K))(Mt0·sup_l(K/l)^α + √(2K)·Mg0)**, using ‖(1+|k|)(a∗b)‖_{ℓ²} ≤ ‖(1+j)a‖_{ℓ¹}‖b‖_{ℓ²} + ‖a‖_{ℓ¹}‖(1+l)b‖_{ℓ²}, and ℓ¹(|k|<K) ≤ √(2K)·ℓ². This is 6.4× smaller.
- **Scope.** Both bounds are used for SPLIT s = 1, α ≥ 1 only: they need sup_l(1+l)(K/l)^α < ∞. S_gg keeps the algebra constant, since ‖b‖_{ℓ¹} = ∞ at α = 1.

---

## 6. Z₀ rows, the θ_T / θ_g windows, and ε (78 §8.1 redone)

Rows (θ_e free, 78's 1/θ_e² guard on the core Lip):

| row | Z₀ entries |
|---|---|
| c | εA_c + z_ce r_c/θ_e + c←ℓ/θ_ℓ + c←P̃ |
| t | θ_T(εA_t + g_Tℓ^Y d G_ℓ/θ_ℓ + g_Tℓ^Y d c_P M_P/θ_e) |
| g | θ_g(εA_g + Γ̂_E d G_ℓ/θ_ℓ + Γ̂_E d c_P M_P/θ_e) |
| e | θ_e(c_ΓΞ + z_ec + C_TA/θ_T + E_x/θ_g) |
| ℓ | θ_ℓ L_ℓg/θ_g + ε_ℓ |

**Window [PROVED form]:**

  θ_eC_TA/(1 − θ_e(c_ΓΞ+z_ec) − θ_eE_x/θ_g) < θ_T < 1/(εA_t + …),  and likewise for θ_g with E_x, A_g.

Eliminating the θ's gives the **θ-free necessary conditions**:

  **εA_tC_TA < 1, εA_gE_x < 1, Γ̂_E d G_ℓ L_ℓg < 1, Γ̂_E d M_P c_P E_x < 1** [PROVED as necessary; the slack is shared].

Numerically (SP1, α = 1, derived collars, P4; `r78_main_290.log`):

| K_E | ε* (Z₀ < 1) | 1/(A_tC_TA) | 1/(A_gE_x) | windows at ε = ε*/2 |
|---|---|---|---|---|
| 290 | **7.6e-7** (A0 E_x: 2.9e-7) | 3.2e-7 (θ_e < 1 relaxes it) | 9.7e-7 | θ_T ∈ [1.8e3, 1e4], θ_g ∈ [316, 1.8e3], θ_e = 0.1 |
| 340 | **1.6e-6** (1.1e-6) | 3.8e-7 | 1.8e-6 | θ_T ∈ [1.8e3, 1e4], θ_g ∈ [316, 1.8e3] |

At the requested ε (1e-3, 3e-4, 1e-5) the window is **EMPTY** at both K_E. Z₀* = 7.5 / 5.1 / 2.4 (K 290) and 7.3 / 5.1 / 2.3 (K 340). The binding rows are e and c.

---

## 7. NK verdict table (norm × K_E × ε; α = s unless noted; derived collars, P4, L_ℓg = 0.01, c_P = 0)

`Z0*` is the minimum over the scalings. `F*` is the best target (1 − Z₀)²/(2Z₂‖A‖) wherever Z₀ < 1 is reachable at the working collar factor f_w = f*/2 (`r78_thresh_*.log`). **PASS needs Z₀ < 1 AND F* ≥ ‖F(x̄)‖ (working 1e-12).**

| norm (α) | K_E = 130 | K_E = 200 | K_E = 290: ε = 1e-3 / 3e-4 / 1e-5 | K_E = 340: ε = 1e-3 / 3e-4 / 1e-5 |
|---|---|---|---|---|
| **SP1 (α = 1) — CHOSEN** | FAIL: no Ê form | FAIL: ρ̂ = 1.83 | **FAIL** Z₀* 7.48 / 5.12 / 2.37 | **FAIL** 7.29 / 5.08 / 2.31 |
| SP1 (α = 1.5) | no form | ρ̂ = 2.02 | FAIL 7.6 / 5.2 / 3.7; M_P = ∞; lift loop Γ̂dG_ℓ = 221 | FAIL 7.3 / 5.1 / 2.6 (loop 160) |
| SP¾ (α = ¾) | no form | ρ̂ = 1.74 | FAIL 6.84 / 5.12 / 2.17 | FAIL 6.98 / 5.08 / 2.22 |
| S1 (α = 1) | no form | ρ̂ = 1.83 | FAIL 13.7 / 7.34 / 3.57 (r_c = 7.1) | FAIL 9.14 / 5.15 / 2.98 |
| S¾ (α = ¾) | no form | ρ̂ = 1.74 | FAIL 7.1 / 6.83 / 1.94 | FAIL 6.99 / 6.8 / 1.59 |
| L1 (12 as is) | no form | ρ̂ = 1.83 | FAIL: E_x or S_gg = ∞ for α ≤ 1.5 | FAIL: same |

**Best F* anywhere** in the scan: 2.7e-14 (S¾ norm at α = 1, K 340, ε = 3e-4, collars scaled by 4e-3). **No cell reaches 1e-12.**

Chosen norm, ε → ε*/2 (Z₀ < 1 with the derived collars):
- K 290: Z₀ = 0.76, Z₂ = 2.7e10, ‖A‖ = 6.0e5, **F* = 1.8e-18**. The Z₂ needed for F = 1e-12 at that point is 4.9e4.
- K 340: F* = 2.5e-18.

---

## 8. Thresholds for the pending edge constants (what each agent must deliver)

The notation is that of §6. Numbers are at SP1, α = 1, P4, **K_E = 290 (K_E = 340 in parentheses)**.

### 8.1 Z₀ < 1 (necessary and, with the other constants at their stated values, sufficient on the scan grid)

| pending constant (agent) | exact condition | ε = 1e-3 | ε = 3e-4 | ε = 1e-5 | ε = 1e-7 |
|---|---|---|---|---|---|
| **C_TA** collar e←t, jointly with E_x (common factor f*) | θ-free: εA_tC_TA < 1 | C_TA < 1.09, E_x < 0.091 (46, 3.1) | < 67, < 5.6 (127, 8.6) | < 1.2e3, < 100 (4.5e3, 306) | derived values OK |
| **E_x** collar e←g | θ-free: εA_gE_x < 1 | (same row, joint) | | | |
| C_TA alone (E_x derived) | | impossible | impossible | impossible (1.5e3 at K 340) | OK |
| **L_ℓg** (ℓ←g trace) | **Γ̂_E d G_ℓ L_ℓg < 1 ⇒ L_ℓg < 0.084 (0.119)**; with shared slack at the working point **L_ℓg ≲ 0.03 (0.02–0.06)** | 0.031 (0.056) | 0.018 (0.031) | 0.031 (0.018) | — |
| **c_P** (g←P̃ trace, option (b); units: \|∮₉₈P̃(Av)_r\| ≤ c_P n(P̃_k)‖wAv_k‖) | **Γ̂_E d M_P c_P E_x < 1 ⇒ c_P < 1.2/E_x = 9e-4 (1.6e-3)** at the derived E_x; at the working points **c_P ≲ 4e-3–0.85** (it scales like 1/E_x) | 0.85 (0.014) | 0.025 (0.068) | 4.3e-3 (8.5e-5) | — |
| c_P, option (a) Q_DD | 0 | — | — | — | — |
| ε (core defect) | **ε < 7.6e-7 (1.6e-6)** at the derived collars | | | | |

### 8.2 Target F* ≥ 1e-12 (the residual actually certifiable)
From `r78_curve` and `r78_joint` (K 290; K 340 is similar, ceiling ×2):

| T-row Lip rows (S_gt, S_gg, S_tt, S_Jt, S_Om_t, S_Om_g, S_gc) scaled by h | F* at C_TA = E_x = 0 | collars needed for F* ≥ 1e-12 (ε = 1e-5 or 1e-7) |
|---|---|---|
| h = 1 (derived, §5) | **2.1e-14** (P5-type 2.5e-14; K 340: 4.2e-14) | unreachable |
| 0.1 | 2.0e-13 | unreachable |
| 0.03 | 6.5e-13 | unreachable |
| **0.01** | 1.8e-12 | **C_TA ≤ 5.5, E_x ≤ 0.46** |
| 1e-3 | 9e-12 | C_TA ≤ 15, E_x ≤ 1.2 |
| 0 | 2.2e-11 | **C_TA ≤ 15, E_x ≤ 1.3** |

So **full closure at F = 1e-12 needs all four:**
- (i) C_TA ≲ 5–15 (now 1.6e4: a factor of about 10³);
- (ii) E_x ≲ 0.5–1.3 (now 1.3e3: a factor of about 10³);
- (iii) the Ê×T / Ê×Ê / T×T → T-row Lip rows cut by ≥ 100×;
- (iv) ε ≲ 1e-5 (Z₀ is then slack).

These are **the precise forms of 78 §8.3 (2) in the chosen norm**. 78's "≲ 10" survives for C_TA. For E_x it tightens to about 1, because A_g and m̂_gt grow like K^α at α = 1.

Alternatively, ‖F(x̄)‖_Y ≲ 2e-18 with everything as derived. That is beyond the double-double plan (76).

---

## 9. Self-referee (adversarial)

- **S1. "SP1 E_x is 4× below A0's; which is right?"** Mine takes a per-harmonic min over route (i) and route (ii)-for-Ê. Route (ii) for Ê is new here and IND: the commutator identity needs v ∈ Ê with v = 0 on r = 100 and p̃(100) = 0, as for u_t, and the 79 kernels Λ_H, Λ_c are read, not rerun. A0 uses route (i) only (4102 vs 5290: design differences). **None of the conclusions depend on it.** Every threshold is stated on E_x itself, and closure needs E_x ≲ 1 either way.
- **S2. The §5.2 bounds.** Both are elementary (weight subadditivity plus Young's inequality). They need the T component ℓ²-normalised per harmonic, and the per-harmonic unit is taken as 78's (t,t) row divided by its own √(2K) factor (78 §7.1 formula). **Not independently re-checked against a direct aggregation (OPEN, cheap).**
- **S3. The ceiling (§8.2, h = 1) is set by placeholders too.** a_SS ≥ A_core = 3000 (OPEN), λ_tc = λ_gc = 1 (OPEN), κ_ct = 2. The P5-type row (0.3) moves the ceiling only from 2.1e-14 to 2.5e-14, so **the T-row Lip rows, not these placeholders, set it**. Lowering A_core does help, because Z₂_S ∝ a_SS·S_gt/(θ_gθ_T). The joint (h, A_core) scan was not run.
- **S4. Grid resolution.** θ grids use steps of 10^{¼} (θ_T, θ_g), 10 (θ_ℓ) and {1, 0.1, 0.01, 0.001} (θ_e). Thresholds are therefore accurate to about a factor 10^{¼} in f, and F* to about ×2. The **F ≥ 1e-12 "unreachable" verdicts at h ≥ 0.03 have ≥ 1.5× margin** (6.5e-13 vs 1e-12), which is borderline at h = 0.03 only.
- **S5. α > s.** It is excluded for option (b) (M_P = ∞). Under option (a) it is admissible, but G_ℓ ∝ K^α makes the lift loop Γ̂dG_ℓ = 221 at α = 1.5, which needs L_ℓg < 4.5e-3. **α = s = 1 is the right choice, and agrees with A0.**
- **S6. K_E ≤ 200 is dead for all norms** (no Ê form, or ρ̂ > 1). This contradicts A0's extn_scan Perron entries for K = 160 / 200, which borrow the K = 290 amplifications. **A0 should flag them.**
- **S7. The joint-block composites** (c_nn, κ_P^B, λ_tc^B) remain 78's placeholders, and 91's λ_tc^B norm-mismatch MUST-FIX still stands. ρ̂ = 0.548 is therefore not certified (78 S5 unchanged).
- **S8. θ_e < 1 uses 78's 1/θ_e² guard on L_S.** It relaxes ε* (row e scales with θ_e) but does not raise F*: F* is θ_e-invariant to leading order, F ∝ 1/(C_TA²(g_Td)²λ_tcL_S).
- **S9. Everything is float.** No arb certificate is produced here. The deliverable is the formulas, Lemma 84-α and §5.2 (PROVED), plus the thresholds (IND).

---

## 10. Status table

| item | status | evidence |
|---|---|---|
| 78 §4 joint block at α = 1 under SP1 (ρ̂, d, A_c/A_t/A_g) | REDUCED (algebra PROVED; values IND, composites placeholders) | §3, r78_main_290/340.log |
| K_E = 130 / 200 | CLOSED (negative): no Ê form / ρ̂ ≥ 1 for every norm | §3, r78_thresh_*.log |
| e←t (C_TA) in SP1 | REDUCED: 1.6e4 (sharp aggregate, IND per-k); threshold εA_tC_TA < 1, and ≲ 15 for F ≥ 1e-12 | §4, §8 |
| e←g (E_x) in SP1 | REDUCED: 1343 (A0 5290); threshold εA_gE_x < 1, and ≲ 1.3 | §4, §8 |
| g←P̃ | REDUCED: 0 under Q_DD (pending the 66 re-check), else Γ̂dM_Pc_P with c_P < 1.2/E_x; **Lemma 84-α (α = s forced) PROVED** | §2 |
| ℓ←g | OPEN; threshold **L_ℓg < 0.084** (θ-free), ≲ 0.03 working | §8.1 |
| T-row Lip rows in X_ext | REDUCED: §5.2 sharpening PROVED; the remaining rows must drop ≥ 100× for F ≥ 1e-12 | §5, §8.2 |
| θ_T / θ_g window | CLOSED (form); EMPTY for ε ≥ 1e-5, non-empty for ε < 7.6e-7 (K 290) | §6 |
| NK verdict (norm × K_E × ε) | **FAIL everywhere**; best F* 2.7e-14 (S¾), chosen norm 1.8e-18 | §7 |
| Minimal missing inputs for closure | C_TA ≲ 15, E_x ≲ 1.3, T-row Lip rows ×≤ 0.01, L_ℓg ≲ 0.03, c_P ≲ 1/E_x (or Q_DD), ε ≲ 1e-5, certified ρ̂ composites | §8 |
