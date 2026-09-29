# 78 — Time-tail coupling in the unified conventions (A4b): Stokes pairing, Schur gluing, Λ_P = 6.025, g←e, θ_T window, NK rerun

2026-09-28. Answers ledger v17 "A4 (69) … written in the superseded −Δ / parametrix conventions … g←e is not derived. Redo in the 72 + 75 conventions" (top priority 3), and REFEREE_LOG "68–70" items (i)–(vii) on 69, "71–73" (N71-3: ‖T‖ ≤ 73.1) and "74–76" (75: numbers stale / placeholder).

Inputs: 59, 62, 64, 66, 69, 71, 72, 75, and the scripts `ttail_KE.py`, `a7_pressure.py`, `a1_weak.py` (formulas), `z0z2_assemble.py`, `z0z2_inputs.json`, `b12_theta_window.py`.

**02_LEAF_LEDGER.md was NOT edited, and no other proof file was edited.** `z0z2_inputs.json` and `z0z2_inputs_a4.json` are untouched. All changes are in the new copy `scripts/z0z2_inputs_a4b.json`.

**Scripts** (all float, INDICATIVE; about 1.5 min in total on the 2-core box):

| script | log / output | content | time |
|---|---|---|---|
| `scripts/a4b_pressure_DA.py` | `a4b_pressure_DA.log` | γ_m², τ_m over 𝒱 (reproduces 72) and over D(A) (ω(R) free); the local ratio τ_loc(m; r₀) | 2 s |
| `scripts/a4b_ttail.py` | `a4b_ttail.log`, `a4b_ttail.json` | Ê form and K_E; Ê responses; Lemma 78-T; joint Schur entries; Λ_R(k), Λ_S; lift constants (g←e); e←g; Lip rows; α and K_E dependence; sensitivities | 35 s |
| `scripts/a4b_assemble.py` | `a4b_assemble.log`, **`z0z2_inputs_a4b.json`** | writes the JSON copy (every parameter tagged `kind` = DERIVED / PLACEHOLDER / SCALING); runs the stock 64 assembler on it; runs the exact 3×3-block assembly with a (θ_T, θ_g, θ_ℓ, σ_b) scan; ε thresholds; the θ_T window; what-if cases | 25–40 s |
| `scripts/a4b_schur_check.py` | `a4b_schur_check.log` | random finite-dimensional check of the §4 block identity and bounds (200 trials) | < 5 s |

Labels are those of 64/69: PROVED / COMPUTED / INDICATIVE (IND) / ASSUMED / OPEN.

---

## 0. Status

### 0.1 Entries (main row: G = 12, G_s = 12, C_U = 1.75, C_osc = 0.25, G_osc = 2, K_E = 290, α = ½)

| # | item | unified result | value | label |
|---|---|---|---|---|
| 1 | Conventions (§1) | A = −PΔ everywhere (72); **one Schur block over T̂ = T ⊕ Ê with the same C** (62/75, referee 69-(v)); global Λ_P = **6.025** (61 P4 with M = 603, 71 T1/T3); g_T = ‖T‖/(1 − 0.15) = 73.1/0.85 = **86.0** | — | DEFINED |
| 2 | **F1: the time-tail space** (§2.1) | E = 𝒱 at \|k\| ≥ K_E (59/69/72) with strong rows is **over-determined**. A: 𝒱 → H has codimension 1 per (k, m), so the claimed exact inverse L_gg⁻¹ does not exist. 72's level-0 tests w²v are not in A(𝒱). Fix: **Ê = {v ∈ H², div v = 0, v = 0 on ∂D}** (ψ″(R₁) free, which is 66's ℓ₂ lift absorbed into E) | — | PROVED |
| 3 | Ê coercivity (§2.3) | 72 §5 plus the outflow term ½∮U_n\|∂_nv\|² ≤ U⁺[C_B xy + 0.170y² + 0.0122yz], with **C_B = 1 + sup τ_loc = 1.7071** (localised D², §2.2). **K_E unchanged** (296 / 285 / 206 / 349). The level-2 weight is forced down to **λ ≈ 1e-4** (λ = 1e-3 gives q = 1.07) | Γ_E = 0.583, q = 0.744, c_∞ = **14.1** (69: 3.14) | form PROVED; C_B COMPUTED; values IND |
| 4 | Pressure over D(A) (§2.2) | c_Δ = 1/√(1 − γ₁²): 5.2568 (𝒱) → **5.6926** (D(A)); m ≥ 3 identical to 6 digits. τ_loc²(m; R/4) = m/(2m+2) for m ≥ 10 | Agmon factor 2.293 → **2.386** | COMPUTED (mpmath) |
| 5 | **Lemma 78-T** (§3.2): band outputs of Σ_tt⁻¹, A-pairing, band-recursive | Y_n² ≤ (g_T/(k_nΩ))(1 + C_U Y_{n+1} + G Z_{n+1} + κ_P^B g_T), Z ≤ Y/Λ_P | top band **Y₀ = 4.71** (one-shot pairing 6.98; crude 14.3) | PROVED given κ_P^B (PLACEHOLDER 0.1) |
| 6 | **Joint Schur invertibility** (§4.2) | ρ̂ = ‖Σ_gtΣ_tt⁻¹‖·‖Σ_tgΣ_gg⁻¹‖ = m̂_gt·ℓ^Y_tg < 1 | **ρ̂ = 0.519, d = 2.08** (69-style loop in these conventions: 1.50) | algebra PROVED (+ numerical check); value IND; **fails for κ_P^B ≥ 0.8, c_nn ≥ 2.5, λ_tc^B ≥ 1.8, or pessimistic sups (ρ̂ = 3.75)** |
| 7 | c←g, t←g, g←t, g←g, c←t, t←t (§4.3) | **exactly 0** in Z₀ (exact Schur block, same C) | 0 | PROVED |
| 8 | g←c (§4.3) | θ_g·ε·A_g, A_g = d Γ̂_E(m̂_gt β + ℓ_gc^X) | **A_g = 63.9** | PROVED formula; IND |
| 9 | t←c and c←c (§4.3) | θ_T ε A_t, A_t = d g_T(β + ℓ^Y_tg ℓ_gc^X); ε A_c, A_c = 1 + d(κ_ct g_Tβ + κ_ct g_T ℓ^Y_tg ℓ_gc^X + κ_cg Γ̂_E m̂_gt β + κ_cg Γ̂_E ℓ_gc^X) | **A_t = 183** (75: 86); **A_c = 2111** at κ_Q^B = 1e3, **373** at κ_Q^B = 4 (75: 173) | PROVED formula; IND |
| 10 | **g←e** (§5, NEW) | exterior → Ê rows **≡ 0**; A-block pressure P̃ → Ê rows **≡ 0** (Q_D Dirichlet at r = 99); lift ℓ₀, ℓ₁ at \|k\| ≥ K_E → Ê rows: **g←ℓ = (θ_g/θ_ℓ)Γ̂_E d G_ℓ**, G_ℓ = sup_m w_K(ν + (KΩ + G)c₀(m) + C_U c₁(m)) | **G_ℓ = 0.844** (δ = 0.018), so g←ℓ = **1.03 θ_g/θ_ℓ**; t←ℓ = 1.56 θ_T/θ_ℓ; c←ℓ = 31.3/θ_ℓ | zeros PROVED; G_ℓ COMPUTED (profiles exact, quadrature float); return edge ℓ←g OPEN |
| 11 | **e←g** (§6) | Lemma 3′ for Ê (volume term plus a single layer ν∂_nv on r = 100): E_x = Λ_R(K)ρ_R + Λ_S ν τ_tr | **E_x = 254/θ_g** (R part 190, layer part 65) | form PROVED; Λ_R(K) ≤ 26.8 (Plancherel, IND); Λ_S ≈ 344 (estimate) |
| 12 | e←t (66 C_TA^R at Λ_P = 6.025, screened Λ_R(k)) | max over k < K_E | **97.6** (66, k = 0 only: 83) | IND |
| 13 | Lip rows (§7) | 69's nine rows redone (×2.386 Agmon; Λ_P = 6.025; λ ≈ 1e-4), plus Lemma-3′ T-row rows for E, the **new Ω×T → Y_T row** (2K_E/Λ², missing from 64/75), and **F2: Ω×E is not of ‖A‖·Lip form** (block form, Ξ_Ω = 40.0) | table §7 | formulas PROVED; IND |
| 14 | α | α ≥ ½ is now required (e←g per harmonic ∝ \|k\|^{½−α}); ℓ¹-in-k summability needs α > 1 (F3). ε·A_g·E_x ≈ 1.6–1.8e4 for all α ∈ [½, 1], so α does not move the ε threshold | §7.4 | PROVED (scaling); IND |
| 15 | **θ_T window (75 redone)** (§8) | lower edge = e←t = C_TA (66's derived entry; 75 had a placeholder); upper edge = 1/(ε A_t + …). At ε = 0.1 and 1e-3: **EMPTY**. At ε = 1e-6: **[133, ≥1e3]**; target ≥ 1e-12 **nowhere** (max 3.1e-14) | §8 | IND |
| 16 | **NK rerun** (§8.2) | exact 3×3 assembly | **FAIL** at every placeholder set with the derived collar constants. Best: Z₀ = 0.52, Z₂ = 3.5e7, target **3.1e-14** (θ_e = 1), or 6.4e-14 (θ_e free). **PASS iff C_TA, E_x ≲ 10 and ε ≲ 3e-4** (target 3.5e-12–1.0e-11) | IND |

### 0.2 Placeholders vs derived values (as tagged in `z0z2_inputs_a4b.json`)

| kind | parameters (value used) |
|---|---|
| **PLACEHOLDER** (OPEN/ASSUMED; not derived here) | **ε = Ep_X + eps_round (0.1 + 1e-6)**; **β = ‖L_tc‖_{X_S→Y_T} (1)**; κ_ct (2); λ_tc (1); λ_gc (1, new); κ_Q^B (1e3); **κ_P^B (0.1, new)**; **c_nn (1)**; **λ_tc^B (0.5)**; (b)-loss (0.15); L_ℓg (0.1, new); ε_ℓ (0.1); C_hm(k) (45); z_ce, z_ec (0.05); c_ΓΞ (0.04); A_core (3000); A_ext (3880); C_∇ (10); F_S = F_T (1e-12) |
| **DERIVED here** (formula PROVED unless the §0.1 label says otherwise; float IND) | g_T, Γ_E, a₀, a₁, a₂, c_∞, q; the Ê responses x_A, y, z; ℓ_gc^X, ℓ_tg, ℓ^Y_tg, ℓ_cg; Y₀…Y₈; m_gt, m̂_gt; ρ̂, d, Γ̂_E; A_c, A_t, A_g and the nine A-blocks; G_ℓ; E_x; C_TA; the 17 Lip rows; Ξ_Ω and the three Z₂ extras |
| **DERIVED = 0** | c←t, c←g, t←t, t←g, g←t, g←g (exact Schur); g←e_ext, g←P̃; **F_E = 0** (x̄ has 25 harmonics, so F(x̄) has none at \|k\| ≥ 50 < K_E) |
| **SCALING** | θ_T, θ_g, θ_ℓ, σ_b (scanned); θ_e = 1 (main) |

**Bottom line.**
1. Every time-tail entry asked for is re-derived in one set of conventions. The six t↔g and c↔(t,g) entries of 69 are **structurally zero** under the unified Schur gluing (item 7). What remains are ε-amplifications (A_c, A_t, A_g), the joint-block invertibility ρ̂ < 1, the A-blocks and the Lip rows.
2. **g←e is derived** (item 10). Two of its three parts are PROVED zero. The lift part is an explicit computed constant. The only OPEN piece is the return edge ℓ←g (66's κ^{3/2} trace constant), and the lift loop needs Γ̂_E d G_ℓ L_ℓg < 1, i.e. **L_ℓg < 0.97**.
3. **Two structural corrections to 59/69/72.**
   - **F1:** the time-tail space must be Ê (ψ″(R₁) free). Otherwise the E inverse does not exist.
   - **F2:** the Ω×E Lipschitz term is unbounded in ‖A‖·Lip form and bounded (Ξ_Ω/Ω) only in block form.

   Plus two smaller ones: F3 (k-summability of E's collar rows) and F4 (69-T's N₀ pairing is not available for a Petrov–Galerkin tail).
4. **The NK rerun FAILS.** The new binding rows are the **collar rows e←t = C_TA/θ_T and e←g = E_x/θ_g** (66's Lemma 3′ constants with the exterior sup weight W ≈ 144). They force θ_T, θ_g ≳ 10² and so inflate ‖A‖ and Z₂. The precise closure conditions are listed in §8.3.

---

## 1. Unified conventions (what changed from 69)

| | 69 | 78 |
|---|---|---|
| pairing | −Δ (tests −HΔu, ‖wΔv‖ in the g-norm; "PROVED given D1-b") | **A = −PΔ** (72): tests Av, HAv; ‖wAv‖ in the g-norm; the pressure is exact |
| gluing | 47 parametrix / Gauss–Seidel, or joint (T⊕E) + GS core | **one Schur block over T̂ = T ⊕ Ê against the certified C, the same C in Σ̂** (62 §4, 75) |
| tail inverse | ‖T‖ = 46.4 | g_T = ‖Σ_tt⁻¹‖ ≤ 73.1/0.85 = 86.0 (71 N71-3 with 62's (b)-loss; 75's g at Q = 0.2157) |
| Λ_P | 4 (61 C61-1) | **6.025**: 61 P4 with the global M = 603 of 71 (T1/T3). The far element sets 603/100; 54's Λ_min. The Λ = 4 plug-in is retired |
| E space | V_E = 𝒱 (v = ∇v = 0 at R₁) | **Ê** (v = 0 on ∂D; ψ″(R₁) free; flux free); §2.1 |
| Agmon factor for E | c_E = 1 (π^{-½}) | π^{-½}·√c_Δ^{D(A)} = π^{-½}·**2.386** (72 U10 gave 2.293 over 𝒱) |
| interface | design I (Agmon, 10⁶) / design II (collar sup class; g←e undefined) | **66's structure**: Lemma 3′ T-row, Q_D P-slot, n_v core-only; the \|k\| ≥ K_E trace dofs ψ, ψ′ in the lift ℒ_E (ℓ₀, ℓ₁); ψ″ in Ê |
| cutoff constants | 69's cubic χ | 72's quintic χ (referee 69-(iv)); not needed in the NK rows, because Lemma 3′ replaces every sup of v on the collar |

---

## 2. The time tail Ê

### 2.1 F1: E = 𝒱 with strong rows is over-determined [PROVED]
- **The operator is not onto.** Per angular mode m ≠ 0, D(A) is {ψ : ψ = ψ′ = 0 at r = 1 and at R₁}, and A: D(A) → H is bijective (Stokes). 𝒱 adds ψ″(R₁) = 0, which is codimension 1 per (k, m). So A(𝒱) ⊊ H has codimension 1 per (k, m), and so does L(𝒱) for L = iΩk − νΔ + transport (a compact perturbation of A at fixed k). **L_gg: 𝒱 → H is injective with closed range, but not onto.**
- **What 59/69 actually proved.** Their "exact inverse, Galerkin + weak limit" is only an a priori bound. The level-2 estimate needs the test Av_N inside the Galerkin test space, which fails for finite subspaces of 𝒱. A weak limit then loses ∇v = 0 at R₁.
- **Why 72 §5's level 0 fails.** In the pure A-pairing, the E rows test against A(𝒱). The level-0 tests w²v and −w²Hv are not in A(𝒱), so "level 0 unchanged" is not available.
- **Fix: Ê := D(A)-type space at |k| ≥ K_E**, i.e. {v ∈ H²(D)², div v = 0, v = 0 on r = 1 and on r = R₁}, with ψ₀(R₁) (flux) and ψ″(R₁) free.
  - A: Ê → H is onto, so the rows are strong (P L v = P f in H) and Y_E = ‖wPf‖.
  - Existence: Galerkin on the Stokes eigenbasis, for which A V_N ⊂ V_N. Then the level-0 tests (w²v, −w²Hv) and the level-2 tests (w²Av, w²HAv) all lie in the test space.
  - This is exactly 66's lift ℓ₂ (the ψ″ trace dof) moved into E. At \|k\| ≥ K_E only ℓ₀ and ℓ₁ (the velocity trace) stay in the lift, and the T-row (2 per mode) makes the system square.
  - 66 item 11 rejected freeing ψ″ for T (the outflow term is 3.8× the viscous term at m = 603). At \|k\| ≥ K_E the Im part iΩk absorbs it (§2.3).

### 2.2 Pressure constants over D(A) [COMPUTED, `a4b_pressure_DA.log`]
The problem reduces to a 2×2 generalised eigenproblem on the null space of the two moment constraints, with basis {r^m, r^{-m}, r^{m+2}, r^{2−m}} (m = 1: {r, 1/r, r³, r log r}).

| m | 1 | 2 | 3 | 4 | 10 | 264 |
|---|---|---|---|---|---|---|
| γ_m² over 𝒱 (reproduces 72) | 0.963813 | 0.861476 | 0.599784 | 0.5 | 0.384615 | 0.335025 |
| γ_m² over D(A) | **0.969141** | 0.866243 | 0.599838 | 0.5 | 0.384615 | 0.335025 |
| τ_loc²(m; r₀ = 25) = sup ‖∇π_m‖²_{r>25}/‖Au_m‖² | 0.130 | 0.249 | 0.300 | — | 0.4167 | 0.4962 |

- **c_Δ^{D(A)} = 5.6926.** Check: τ_loc(m; 1) reproduces the global γ²/(1 − γ²) exactly for m = 1, 2, 3, 5, 10.
- **τ_loc² = m/(2m+2)** to 1e-12 for m ≥ 10 (20: 10/22; 264: 0.49624). Its sup is ½, which is the flat-wall b-driven value. Hence **C_B := 1 + 2^{-½} = 1.7071**.
- The sup over m is observed to be monotone, not proved; the same caveat as 72 S1.

### 2.3 The outflow term and the Ê form [form PROVED; K_E COMPUTED/IND]
For v ∈ Ê, the level-2 transport term −½∮_{R₁}U_n|∂_nv|² reappears. On R₁ the tangential derivatives vanish, so (U·∇)v = U_n∂_nv there, and 59 §2.2's boundary argument gives −∮U_n|∂_nv|² + ½∮U_n|∂_nv|². Take only the outflow part U⁺ := sup U_n⁺ = 1.25 (66's collar plug-in).

- **Trace on [R/2, R]:** ∮|g|²ds ≤ (4/R)‖g‖² + 2‖g‖‖∂_rg‖, with g = ∂_nv.
- **Localised D².** Let η be the quintic cutoff, 0 on r ≤ 25 and 1 on r ≥ 50, with sup|η′| = 0.075 and sup|Δη| ≤ 0.0122. Then ‖D²v‖_{[50,R]} ≤ ‖D²(ηv)‖ ≤ ‖Δ(ηv)‖. Grisvard on [25, R]: the outer circle is convex, so its term has sign −; ηv vanishes to second order at 25. Next, ‖ηΔv‖ ≤ ‖Av‖ + ‖∇π_v‖_{r>25} ≤ (1 + τ_loc)x.
- **Result:** **½∮U_n|∂_nv|² ≤ U⁺[C_B xy + (2/R + 2·0.075)y² + 0.0122 yz]**, with x = ‖wAv‖, y = ‖w∇v‖, z = ‖wv‖.

  Using the global c_Δ instead (5.69 in place of C_B) makes λ ≥ 1e-3 infeasible even at K = 1000 (q = 1.0).
- **K_E** (q ≤ ½, λ free): 296 / 285 / 206 / 349 for G12-mid / G11.22 / G10 wall-G_s / G12-pess. **This is identical to 72's form**, because level 0 sets K_E (the optimiser takes λ → 0).
- **But the level-2 weight is constrained** (main row, K = 290):

| λ | 1e-3 | 3e-4 | 1e-4 | 1e-5 |
|---|---|---|---|---|
| min q, 72 form | 0.626 | 0.562 | 0.528 | 0.511 |
| min q, Ê | **1.074** | 0.870 | 0.647 | 0.524 |

- **Design used.** Minimise Γ_E(E_x + 10·(c_∞a₁/w + ‖(w‖v‖_∞)‖Σ‖∇v_k‖)) over λ ∈ [1e-5, 1e-1] with q ≤ 0.9. This is the θ_g-free product of rows g/e in Z₀ and of a_GE·Lip_E in Z₂. Result: (λ, s₀, s₂) = (1.05e-4, 0.856, 0.789), q = 0.744, **Γ_E = 0.583**, a₀ = 0.098, a₁ = 5.70, **a₂ = (λν)^{-½} = 556**, **c_∞ = π^{-½}·2.386·2^{-½}(s₀λνΩ)^{-¼}(Σ|k|^{-3/2})^{½} = 14.1**.
- **Ê responses per unit ‖wf‖** (exact ellipsoid maxima, best over all admissible designs; these are operator constants): **x_A = 103, y = 0.775, z = 0.0194**. They are 72's y = 0.818 and z = 0.020 up to design.

---

## 3. Band ingredients

### 3.1 Unchanged (pairing-free)
- **Lemma 69-G:** κ₀^B = 8.52/(K−25), κ_∇^B = 8.52/√(K−25) + √(πM_e)/(K−25). These are core norms, so the pairing does not enter.
- **ℓ_gc^X := ‖wL_gc‖_{X_S→Y_E} ≤ w⁺(C⁺κ_∇^B + G⁺κ₀^B) = 2.02.** 69's β_gc = 1.38 was Γ_E·ℓ_gc^X.
- **ℓ_tg:** the Y_T data norm is the A-dual, which is ≤ the L² norm (72 §1.1).
  - In g-norm units: ℓ_tg^g = (C⁺a₁ + G⁺a₀)/w₋ = 0.0476.
  - On the Y side: **ℓ^Y_tg := ‖L_tgL_gg⁻¹‖_{Y_E→Y_T} ≤ (C⁺y + G⁺z)/w₋ = 0.00683**. Using the ellipsoid responses directly avoids the Γ_E·a₁ conversion loss (×7).
- ℓ_cg route (b) (IBP onto Aφ_i; boundary terms vanish because v = 0 on ∂D) = 0.0295 with Λ₃ = 30 (ASSUMED).

### 3.2 Lemma 78-T (band outputs of Σ_tt⁻¹, A-pairing) [PROVED given κ_P^B]
**Statement.** Let u = Σ_tt⁻¹f ∈ T, with Σ_tt = L_tt − P and P := L_tcCL_ct (75's Σ). Let X := ‖Δu‖ ≤ g_T‖f‖_{Y_T}. Let S_n be the top n + 1 bands of 25 harmonics below K_E, with k_n = K_E − 25(n+1), and put Y_n := ‖∇u‖_{S_n}, Z_n := ‖u‖_{S_n}. Then

  **k_nΩ Y_n² ≤ X(‖f‖ + C_U Y_{n+1} + G Z_{n+1} + κ_P^B X),  Z_n ≤ Y_n/Λ_P,**

where κ_P^B := sup ‖P_{S_n}Pu‖_{Y_T}/‖Δu‖ (a band composite, PLACEHOLDER 0.1).

*Proof.*
1. **The test is admissible.** Test the Petrov–Galerkin equation with y = HP_{S_n}u ∈ T. T is closed under H (a per-k multiplier) and under band projection, so the test lies in A(T).
2. **Time term:** ⟨∂_tu, AHP_Su⟩ = Σ_{k∈S}|k|Ω⟨u_k, Au_k⟩ = Σ|k|Ω‖∇u_k‖², using ⟨u, Au⟩ = ‖∇u‖² on D(A).
3. **Viscous term:** ν⟨Au, HAP_Su⟩ is purely imaginary, so it drops.
4. **Pressure:** ⟨∇p, A·⟩ = 0.
5. **Transport + reaction:** P_S((U·∇)u + (u·∇)U) depends only on u on S_{n+1}, because the coupling has range |j| ≤ 25. It is bounded by (C_U Y_{n+1} + G Z_{n+1})‖Au‖_S, and ‖Au‖_S ≤ X.
6. **Schur term:** |⟨Pu, AHP_Su⟩| ≤ κ_P^B X².
7. Z ≤ Y/Λ is 61 P4 applied per harmonic. Start the recursion at Y_8 = X/Λ_P. ∎

**Values** (per unit ‖f‖): Y₀…Y₃ = **4.71**, 5.11, 5.60, 6.24. For comparison, the single pairing gives 6.98 and the crude bound g_T/Λ_P gives 14.3. **m_gt := ‖wL_gtΣ_tt⁻¹‖ ≤ w⁺(C⁺Y₀ + G⁺Z₀) = 24.3.**

**F4 (correction to 69).** Lemma 69-T's N₀ pairing tests with Hu, i.e. with A⁻¹Hu ∉ T (in the −Δ pairing, (−Δ)⁻¹Hu ∉ T). That is not a legitimate test for a Petrov–Galerkin tail. Here N₀ is replaced by per-harmonic Poincaré, as above. 69's z^B values are unsupported, though only mildly smaller than Y/Λ.

---

## 4. The joint Schur block over T̂ = T ⊕ Ê

### 4.1 Algebra [PROVED; `a4b_schur_check.py` PASS on 200 random instances]
Let Σ̂ := L_{T̂T̂} − L_{T̂c}CL_{cT̂}, with the certified C, and R := I − CL_cc. Let A_D be the block inverse [[C + CL_{cT̂}Σ̂⁻¹L_{T̂c}C, −CL_{cT̂}Σ̂⁻¹], [−Σ̂⁻¹L_{T̂c}C, Σ̂⁻¹]]. Then

  **I − A_DL_D = [[R + CL_{cT̂}Σ̂⁻¹L_{T̂c}R, 0], [−Σ̂⁻¹L_{T̂c}R, 0]].**

So every column t and every column g of Z₀ is exactly zero. This is 75 §2 with T replaced by T̂; referee 69-(v) asked for exactly this re-gluing. The caveat is 75 R1: Σ̂ and its bound ĝ must be certified for the **same** C̃ that sits in A.

### 4.2 Invertibility and block bounds [PROVED algebra; values IND]
Write Σ̂ = [[Σ_tt, Σ_tg], [Σ_gt, Σ_gg]], with Σ_gg = L_gg − L_gcCL_cg, Σ_tg = L_tg − L_tcCL_cg and Σ_gt = L_gt − L_gcCL_ct.
- **Σ_gg:** Neumann on the Y side, s_gc := ‖L_gcCL_cgL_gg⁻¹‖_{Y_E}. Then ‖Σ_gg⁻¹‖_{Y_E→g} ≤ Γ̂_E := Γ_E/(1 − s_gc).
- **The loop:** ρ̂ := ‖Σ_gtΣ_tt⁻¹‖_{Y_T→Y_E}·‖Σ_tgΣ_gg⁻¹‖_{Y_E→Y_T} ≤ m̂_gt·ℓ^Y, where
  - m̂_gt = m_gt + κ_gct, with κ_gct := ‖wL_gcCL_ctΣ_tt⁻¹‖;
  - ℓ^Y = ℓ^Y_tg(1 + λ_tc^B)/(1 − s_gc), with λ_tc^B := ‖L_tcC‖_{band L²→Y_T}.
- **With d := 1/(1 − ρ̂):**
  - ‖(Σ̂⁻¹)_tt‖ ≤ g_T d
  - ‖(Σ̂⁻¹)_tg‖_{Y_E→T} ≤ g_T ℓ^Y d
  - ‖(Σ̂⁻¹)_gt‖_{Y_T→g} ≤ Γ̂_E m̂_gt d
  - ‖(Σ̂⁻¹)_gg‖ ≤ Γ̂_E d

  (All four are verified numerically, 200/200.)
- **Composites.** The heuristics c_nn/√(νk_BΩ) and c_nn/(k_BΩ) (69's c_nn, ASSUMED; they apply the band core response to the band L² data) give **κ_gct = 25.9** and **s_gc = 0.0093**. The rigorous norm-product fallbacks are 348 and 11.0, which **fail** (s_gc > 1).
- **Totals:** m̂_gt = 50.2, ℓ^Y = 0.0103, **ρ̂ = 0.519, d = 2.08**, Γ̂_E = 0.588.

**Sensitivity of ρ̂** (`a4b_ttail.log` [8]):

| change | κ_P^B 0 | κ_P^B 0.5 | κ_P^B 1 | c_nn 3 | c_nn 10 | λ_tc^B 0 | λ_tc^B 2 | Λ_P = 4 | g_T = 73.1 |
|---|---|---|---|---|---|---|---|---|---|
| ρ̂ | 0.384 | 0.828 | **1.08** | **1.08** | 3.2 | 0.346 | **1.04** | 0.761 | 0.443 |

The pessimistic sups (C_U 2.1, C_osc 0.5, G_osc 6) give **ρ̂ = 3.75, so the joint block is not certified.**

### 4.3 The requested entries, unified [PROVED formulas; IND values]

| entry (69 name) | 69 value (superseded) | unified entry | value |
|---|---|---|---|
| c ← g | κ_Q^Bℓ_cg/θ_g = 24/θ_g | **0** in Z₀. It enters A_c via κ_cg := ‖CL_cg‖ ≤ κ_Q^Bℓ_cg and a_SE | κ_cg = 27 (κ_Q^B = 1e3) |
| g ← c | θ_gβ_gc‖E^p‖ | **θ_g·ε·A_g**, A_g = dΓ̂_E(m̂_gtβ + ℓ_gc^X) | **A_g = 63.9** |
| g ← t | (θ_g/θ_T)(β_gcκ_ct^B + β_gt‖S‖) | **0** (it now sits inside ρ̂) | — |
| t ← g | (θ_T/θ_g)(‖T‖ℓ_tg + β_tcκ_cg) = 1.43θ_T/θ_g | **0** (it now sits inside ρ̂) | — |
| g ← g | S_g = 1.16 (Λ = 4) | **0**. The coercivity defect is 0 (exact Ê inverse); the Schur part is inside s_gc, ρ̂ | s_gc = 0.0093 |
| t ← c | θ_T ε β_tc (64) | **θ_T·ε·A_t**, A_t = d g_T(β + ℓ^Y ℓ_gc^X) | **A_t = 183** (75: 86) |
| c ← c | ε(1 + κ_ct gβ) (75) | **ε·A_c** (§0.1 item 9) | 2111 / 373 (κ_Q^B 1e3 / 4) |
| t ← t | ‖S‖ | **0** | — |

**A-blocks** (X = max of the scaled components, Y = Y_S + Y_T + Y_E, θ_Y = 1). Per unit, at the plug-ins:
- a_SS = max(A_core, θ_eA_ext, θ_ℓC_hm) + 2.07e3; a_ST = 2.04e3; a_SE = 37.1;
- a_TS = 181θ_T; a_TT = 179θ_T; a_TE = 1.85θ_T;
- a_GS = 62.6θ_g; a_GT = 61.4θ_g; a_GE = 1.22θ_g.

The formulas are in the JSON (`A_blocks3`).

---

## 5. g ← e: collar/exterior → time tail (NEW)

The e group under 66's structure (option (b) + Lemma 3′ + Q_D), extended to |k| ≥ K_E by F1:
- **e_ext**: exterior potentials (derived fields; transmission via the T-row).
- **P̃**: the A-block pressure on A = [98, 99] (Q_D, Dirichlet at 99).
- **ℒ_E**: lift dofs ψ(R₁), ψ′(R₁) at |k| ≥ K_E (all m; there is no core there), i.e. ℓ₀, ℓ₁ of 66 §4.2 on [100 − δ, 100].

### 5.1 The two zero parts [PROVED]
- **g ← e_ext = 0.** In design H the D momentum rows contain no exterior unknown. The exterior enters only through the T-row, which is an e row (18 §2 / 66 §1).
- **g ← P̃ = 0.** P̃ ∈ H¹(A) with P̃(99) = 0 (Q_D), extended by zero, lies in H¹(D). For any Ê test Av ∈ H: ⟨∇P̃, Av⟩ = ∮P̃ Av·n − ⟨P̃, div Av⟩ = 0, since Av·n = 0 on ∂D and div Av = 0. **This uses 66 R1's load-bearing Dirichlet choice; a Neumann Q_N would leave ∮_{99}P̃ Av·n ≠ 0.**

### 5.2 The lift part [PROVED formula; COMPUTED constant]
ℓ ∈ H³(D) (C² quintic, zero-extended), supported in [100 − δ, 100]. The Ê rows are strong, so the datum is P(Lℓ) with ‖wPLℓ‖ ≤ w_k‖L_kℓ‖_{L²}. Per mode m, on span{ℓ₀, ℓ₁}e^{imθ} (for m = 0 only ℓ₁, since ψ₀(R₁) is Ê's flux):

  ‖L_kℓ‖ ≤ ν‖Δℓ‖ + (|k|Ω + G)‖ℓ‖ + C_U‖∇ℓ‖ ≤ (ν + (|k|Ω + G)c₀(m) + C_U c₁(m))‖Δℓ‖,

where c₀ and c₁ are sup‖u‖/‖Δu‖ and sup‖∇u‖/‖Δu‖ (3×3 Gram generalised eigenvalues, 60-point Gauss quadrature, exact polar formulas, m ∈ [0, 1e5]). The lift norm is 66's ‖Δ·‖ times θ_ℓω_ℓ(k), with ω_ℓ(k) := G_ℓ(k)/G_ℓ(K_E) so that the entry is k-uniform. G_ℓ grows ≈ k^{0.67}, and the lift-row Y weights must carry the same ω_ℓ, whose commutator over |j| ≤ 25 is ≤ (1 + 25/K)^{3/2} − 1 = 0.13. Then

  **g←ℓ = (θ_g/θ_ℓ)·Γ̂_E d·G_ℓ,  G_ℓ := sup_m w_{K_E}(ν + (K_EΩ + G)c₀(m) + C_U c₁(m)).**

| δ | 0.018 (66) | 0.1 | 0.5 | 0.9 |
|---|---|---|---|---|
| G_ℓ(K_E = 290) | **0.844** (m ≈ 7900; floor νw_K = 0.524) | 5.54 | 107 | 339 |

The narrow lift of 66 is the right choice: its only unavoidable part is the viscous floor νw_K.

Through the other A_D rows:
- **t←ℓ** = θ_T g_T ℓ^Y d G_ℓ/θ_ℓ = **1.56θ_T/θ_ℓ**;
- **c←ℓ** = d(κ_ct g_T ℓ^Y + κ_cg Γ̂_E)G_ℓ/θ_ℓ = **31.3/θ_ℓ** (κ_Q^B = 1e3).

The lift at |k| < K_E (66's |m| > M_far) lies inside T̂ per 66 §4.3, so it has no Z₀ entry. Its band crossing to Ê is part of Σ_gt, which is negligible since c₀, c₁ ≲ 7e-3.

### 5.3 The lift loop [OPEN return edge]
ℓ←g is the lift rows (the T-row velocity trace at r = 100, in 66's κ^{3/2} slot) applied to Ê. By Lemma 3′ (§6) it is the trace of 𝔈_k∗(χR_g) − 𝒮_k[ν∂_nv] at r = 100. That is 66 §4.4(ii)'s OPEN constant; PLACEHOLDER L_ℓg = 0.1. The θ-free loop condition is **Γ̂_E d G_ℓ L_ℓg < 1, i.e. L_ℓg < 0.97**, with every other entry of rows g and ℓ sharing the slack.

---

## 6. e ← g: Lemma 3′ for Ê

**Lemma 78-3′ [PROVED; the same proof as 66 §3.1].** Let v ∈ Ê with v = 0 at r = 100 and ∂_nv ≠ 0 there, extended by zero; let p̃(100) = 0. Then w = χv has a normal-derivative jump across r = 100, and −νΔw carries the single layer ν(∂_nv)δ_{|x|=100}. On |x| ≥ 100:

  **T[v] = −𝔈_k∗(χR_g) ∓ 𝒮_k[ν∂_nv],  R_g = (I − Q_D)L_kv on A, and L_kv on [99, 100].**

Hence, at the worst single harmonic k = K_E, per unit ‖v‖_g:

  **e←g = [Λ_R(K)ρ_R + Λ_S ν τ_tr]/θ_g,**

with
- ρ_R = (Ω/s₀)^{½}K^{½−α} + (νc_Δa₂ + C_U a₁ + G a₀)/w_K = **7.07**, dominated by νc_Δa₂/w = 5.7;
- τ_tr = ((4/R)a₁² + 2a₁(C_B a₂ + 0.15a₁ + 0.0122a₀))^{½}/w_K = **6.11** (§2.3 trace).

| constant | value | how | label |
|---|---|---|---|
| Λ_R(k) | ≤ W(−101, 0)·‖𝔈_k‖_{L²(ℝ²)}. Plancherel: ‖𝔈_k‖² = (4π²)⁻¹∫dξ/(ν²\|ξ\|⁴ + (kΩ + ξ₁)²), which tends to (8νkΩ)⁻¹. Gives **26.8 at k = 290**, 47.4 at 100, 184 at 10 (capped by 66's 292.5 for small k) | the sup of W over 100 ≤ \|x\| ≤ 101 is 143.9. For \|x\| > 101 the screened kernel decays like e^{−30\|x−y\|} but **is not bounded here** | IND (answers 66's "Λ_R(k) OPEN" in part) |
| Λ_S(k) | ≈ W_max·√2·(2∫\|K₀(μs)\|²e^{s/ν}ds)^{½}/(2πν), μ = (1/(4ν²) + ikΩ/ν)^{½}; **344 at k = 290** | flat near-diagonal estimate; the tensor factor √2 is ASSUMED | estimate |
| **E_x** | **254** (Λ_R part 190, layer part 65) | | IND |
| C_TA^R (e←t, 66) at Λ_P = 6.025 | max_{k<K_E}Λ_R(k)(kΩ/Λ² + 1/Λ + ν + 2v̄/Λ + G_A/Λ²) = **97.6**, attained at k = 290 (66's k = 0 value: 83) | the screened Λ_R(k) removes 66's k-linear blow-up (889 at k = 100). **12's (1 + \|k\|) v-slot weight is still not applied (66 R3)** | IND |

**F3 (k-summability).** Per harmonic, |k|Ω‖v_k‖ ≤ (Ω/s₀)^{½}|k|^{½−α}‖v‖_g. So:
- e←g is bounded per harmonic iff α ≥ ½;
- it is ℓ¹-summable in k iff α > 1, using the screened Λ_R(k) ∝ k^{-½};
- with a k-uniform Λ_R it needs α > 3/2.

**Design requirement:** the exterior/T-row slots at |k| ≥ K_E must be sup- or ℓ²-in-k (not Wiener ℓ¹), or α must be raised. 69 R5 already excluded ρ^{|k|} > 1 weights there.

**Raising K_E helps slowly:** E_x = 254 / 215 / 165 at K = 290 / 330 / 400, as λ can grow (a4b_ttail [7b]).

---

## 7. Lip rows (A-pairing, Λ_P = 6.025, Ê constants) [formulas PROVED; α = ½; main-row values]

### 7.1 Rows
DF(x) − DF(x̄) = 2B(x − x̄, ·). Every entry includes both orderings. The θ factors are shown.

| row | formula | value | 69 (superseded) |
|---|---|---|---|
| E×E → Y_T | 2c_∞a₁/w₋ · θ_g⁻² | 9.41 | 1.30 |
| E×core → Y_T | 2(C_u^Ja₁ + a₀C_∇/√2)/w₋ · θ_g⁻¹ | 1.22 | 0.775 |
| E×T → Y_T | 2(c_∞/Λ + π^{-½}√(2K)a₁/(Λw₋)) · (θ_gθ_T)⁻¹ | 6.17 | 2.97 |
| **Ω×T → Y_T (NEW)** | 2K_E/Λ² · θ_T⁻¹ (ik h_Ω u_t, \|k\| < K_E) | 16.0 | — (missing from 64/75) |
| core×core → Y_E | 2(2K)^αI_WC_∇ | 763 | 763 |
| E×core → Y_E | 4(C_∇a₀/√2 + C_u^Ja₁) · θ_g⁻¹ | 41.7 | 26.4 |
| E×E → Y_E | 2·2^α(c_∞a₁ + ‖(w‖v‖_∞)‖Σ‖∇v_k‖) · θ_g⁻² | 506 | 53.3 |
| E×T → Y_E | 4(‖(w‖v‖_∞)‖√(2K)/Λ + π^{-½}√(2K)a₁/Λ) · (θ_gθ_T)⁻¹ | 164 | 85.5 |
| T×T → Y_E | 2(2K)^απ^{-½}√(2K)/Λ² · θ_T⁻² | 18.0 | 40.9 |
| core×T → Y_E | 2(2K)^α(C_u^J/Λ + C_∇/(√2Λ²)) · θ_T⁻¹ | 23.0 | 41.8 |
| (J,t) → T-row (66, Λ = 6.025) | 2Λ_R[(1/Λ + C_∇/Λ²) + (1/Λ + 1/Λ²)]/√99 · θ_T⁻¹ | 37.3 | (70 at Λ = 4) |
| (c,t) Ω-class → T-row (66) | 2 max_k(Λ_R(k)k)/Λ² · θ_T⁻¹ (screened) | 429 | (3.66e3, k = 0 kernel) |
| (t,t) → T-row (66) | 2√(2K)Λ_R2^{-½}Λ^{-2}(1 + 3/Λ)^{½} · θ_T⁻² | 336 | (484) |
| E×E → T-row | 2Λ_R c_∞a₁/w₋ · θ_g⁻² | 2.75e3 | (1.28e5/θ_g Agmon, design I) |
| E×core → T-row | 2Λ_R(C_u^Ja₁ + a₀C_∇/√2)/w₋ · θ_g⁻¹ | 358 | — |
| E×T → T-row | 2Λ_R(c_∞/Λ + π^{-½}√(2K)a₁/(Λw₋)) · (θ_gθ_T)⁻¹ | 1.81e3 | — |
| Ω×E → T-row | 2Λ_R(K)(s₀Ω)^{-½}K^{½−α} · θ_g⁻¹ (per harmonic; F3) | 89.5 | — |

The Y_T and Y_E rows are now placed in their own columns: A_{·T} multiplies Lip_T and A_{·E} multiplies Lip_E, in the exact 3×3 form. 69 R6's "Y_E in Lip_S" over-count is removed.

### 7.2 Lip_S core rows
L_S = L₀ + L₁/σ_b (27), unchanged. **The κ_R² Agmon bridge row is deleted** (66 A1-Z); its content is in the T-row rows above.

### 7.3 F2: Ω × E is not of ‖A‖·Lip form [PROVED]
∂_Ω∂_vF = ik on the Ê component, and ‖w k v‖ is not bounded by ‖v‖_g, since the g-norm has only w²|k|‖v‖². So Lip = ∞ in the product form. In block form it is bounded:

  (Σ̂⁻¹)_gg(ikv) = Ω⁻¹[v − (Σ̂⁻¹)_gg(Σ̂^eff_gg − ikΩ)v],

with ‖(Σ̂^eff_gg − ikΩ)v‖_{Y_E} ≤ (νa₂ + C_Ua₁ + Ga₀ + (m̂_gt(1 + λ_tc^B) + band_c)ℓ_tg^g)‖v‖_g. This gives:
- **Ξ_Ω = 40.0**;
- **Z₂ extras:** row g 2Ξ_Ω/Ω = **191** (θ-free); row t 1.17e3·θ_T/θ_g; row S 7.55e3/θ_g (κ_Q^B = 1e3; 2.36/θ_g at κ_Q^B = 4).

These assume the X_S Ω slot is normed by |δΩ| (weight 1, ASSUMED). The NK Z₂ must be stated as ‖A(DF(x) − DF(x̄))‖ ≤ Z₂‖x − x̄‖ directly, not as ‖A‖·Lip.

### 7.4 α
| α | 0.3 | **0.5** | 0.75 | 1.0 |
|---|---|---|---|---|
| c_∞ | 98.5 | 14.1 | 2.42 | 0.48 |
| A_g | 18.8 | 63.9 | 278 | 1.2e3 |
| E_x | 806 (and unbounded per harmonic) | 254 | 61.8 | 15.1 |
| A_g·E_x | — | **1.6e4** | 1.7e4 | 1.8e4 |
| E_cc | 214 | 763 | 3.7e3 | 1.8e4 |

**α = ½ is kept.** α < ½ is now excluded (F3). α does not change the ε threshold, which is set by A_g·E_x.

---

## 8. The θ_T window (75 redone) and the NK rerun

### 8.1 Hard window (Z₀ < 1), unified [PROVED form]
Take θ_e = 1, as in 64/75. Z₀ rows:

| row | entries |
|---|---|
| c | ε A_c + z_ce + c←ℓ/θ_ℓ |
| t | θ_T(ε A_t + 1.56/θ_ℓ) |
| g | θ_g(ε A_g + 1.03/θ_ℓ) |
| e | c_ΓΞ + z_ec + C_TA/θ_T + E_x/θ_g |
| ℓ | θ_ℓ L_ℓg/θ_g + ε_ℓ |

So **C_TA/(1 − …) < θ_T < 1/(εA_t + …)** and **E_x/(1 − …) < θ_g < 1/(εA_g + …)**.
- **Non-empty iff (roughly) ε < 1/(A_t C_TA) = 5.6e-5 and ε < 1/(A_g E_x) = 6.2e-5**, once the slack is shared.
- **75's edges are replaced.**
  - The lower edge c_gt/(1 − z_gc − z_gg) came from 64 placeholders; the lower edge is now **66's C_TA**. C_TA is not a time-tail entry: 75 had it at 0, 66 at 83 (k = 0).
  - The upper edge 1/(gβε + c_tg) becomes 1/(εA_t), with A_t = 183 against 75's gβ = 82.

`a4b_assemble.log` [8], minimising Z₀ over (θ_g, θ_ℓ) at each θ_T:

| placeholders | Z₀ < 1 window | target ≥ 1e-12 | best target |
|---|---|---|---|
| P0 plug-ins, **ε = 0.1** | **EMPTY** (min Z₀ = 211) | none | — |
| P2 **ε = 1e-6** | [133, ≥1e3 (grid edge)] | **none** | 3.1e-14 |
| P4, ε = 1e-5 | [178, 422] | none | 3.5e-15 |
| P5 + C_TA = E_x = 10, ε = 3e-4 | [13.3, 56.2] | **[17.8, 23.7]** | 3.5e-12 |
| P5 + C_TA = E_x = 10, ε = 1e-6 | [13.3, ≥1e3] | [17.8, 100] | 1.0e-11 |

### 8.2 NK rerun (`a4b_assemble.py`, exact 3×3; θ_T, θ_g, θ_ℓ, σ_b scanned; θ_e = 1)

| case | Z₀ [c / t / g / e / ℓ] | Z₂ | ‖A‖ | target | verdict |
|---|---|---|---|---|---|
| P0 plug-ins (ε 0.1, κ_Q^B 1e3, κ_ct 2, β 1) | 211 [211/10/202/182/178] | 6.4e9 | 2.5e6 | — | FAIL |
| P1 ε = 1e-3 | 6.41 (row g) | 1.3e8 | 2.6e5 | — | FAIL |
| P2 ε = 1e-6 | **0.518** [0.07/0.47/0.50/0.52/0.34] | 3.5e7 | 1.1e5 | **3.1e-14** | FAIL (margin 0.017 at F = 1e-12) |
| P3 = P2 + κ_Q^B = 4 | 0.518 | 3.5e7 | 1.1e5 | 3.1e-14 | FAIL |
| P4 = P3 + exact lift (ε_ℓ 0, L_ℓg 0.01) | 0.518 | 3.5e7 | 1.1e5 | 3.1e-14 | FAIL |
| P5 = P4 + κ_ct = β = λ_tc = λ_gc = 0.3 | 0.661 | 1.8e7 | 7.5e4 | 4.2e-14 | FAIL |
| P6 = P4, κ_P^B = 1 | ρ̂ = 1.08 | — | — | — | FAIL (no joint block) |
| P7 = P4, c_nn = 3 | ρ̂ = 1.08 | — | — | — | FAIL |
| pessimistic sups | ρ̂ = 3.75 | — | — | — | FAIL |
| P3/P4/P5, θ_e free (optimistic; L_S × 1/θ_e² guard) | 0.585 / 0.585 / 0.582 | 2.3e8 / 2.3e8 / 1.8e8 | 7.6e3 | 4.9e-14 / 4.9e-14 / 6.4e-14 | FAIL |
| **P5 + C_TA = E_x = 10**, ε = 1e-6 | 0.584 | 1.5e6 | 5.7e3 | **1.0e-11** | **PASS** (margin 7.9) |
| P5 + C_TA = E_x = 1 | 0.246 | 1.6e6 | 3.9e3 | 4.7e-11 | PASS |
| P5 + C_TA = 10 only / E_x = 10 only | 0.592 / 0.681 | 1.4e7 / 5.8e6 | — | 1.3e-13 / 2.7e-13 | FAIL |

**ε thresholds.**
- With the derived collar constants (P4): Z₀ < 1 needs **ε ≤ 1e-5** (Z₀ = 1.12 at 3e-5, binding row g), and the target is then ≤ 3e-14.
- With C_TA = E_x = 10 (P5): **ε ≤ 3e-4** (Z₀ = 0.78, target 3.5e-12). ε = 1e-3 fails (Z₀ = 1.03, row t).

The **stock 64 assembler** on `z0z2_inputs_a4b.json --indicative` (folded conservative 2×2, θ_g = θ_ℓ = θ_e = 1 fixed) gives Z₀ = 264 (row e), FAIL. That is expected at θ_g = 1; the scan in `a4b_assemble.py` is the result to quote.

**What binds at P2–P5.**
- **Z₂^T ≈ a_TS·Lip_S ≈ θ_T d g_T λ_tc L_S**, i.e. 75's "A_TS × Lip_S" row, with θ_T ≈ 400–560 forced by C_TA/θ_T in row e.
- **‖A‖ ≈ a_TT = θ_T g_T d.**
- The target therefore scales as (C_TA·g_T d)^{-2}. Neither ε nor κ_Q^B moves it once ε ≲ 1e-5.

### 8.3 Precise conditions for closure (all IND, main row)
1. **Joint block:** ρ̂ = m̂_gt·ℓ^Y < 1 (now 0.52). Needs **κ_P^B ≲ 0.8, c_nn ≲ 2.5, λ_tc^B ≲ 1.8** (each alone), and the mid sups (not the pessimistic ones). κ_P^B, κ_gct, s_gc and λ_tc^B must be computed as **certinv band composites** (D1-c). Their norm-product fallbacks fail.
2. **Collar constants:** **C_TA ≲ 10 and E_x ≲ 10** (now 97.6 and 254). Each alone is insufficient (targets 1.3e-13 / 2.7e-13).
   - Routes: the true 𝔈_k near-field weight in Λ_R(k), since W_max = 144 is the upstream worst case; a collar-weighted level-2 term in the g-norm, which removes the νc_Δa₂ domination of ρ_R; raising K_E (E_x 165 at K = 400); and the (1 + |k|) v-slot weight of 66 R3, which could instead worsen C_TA.
3. **Core defect:** ε ≤ 3e-4 given (2); ε ≤ 1e-5 otherwise. Compare 75's 3e-3, which is now superseded by rows t, g and e. With κ_Q^B = 1e3, row c alone needs ε < 1/A_c = 4.7e-4.
4. **Lift:** L_ℓg ≲ 0.97 (the ℓ←g trace constant, 66 §4.4(ii)), and the ω_ℓ-commutator (0.13) plus the lift defect must stay < 1 − (row ℓ).
5. **Residual:** with (1)–(3), target 3.5e-12 (ε = 3e-4) to 1.0e-11 (ε ≤ 1e-6), against the 1e-12 working target. Otherwise ‖F(x̄)‖_Y ≲ 3e-14 is required, beyond the double-double + Galerkin plan of 76 (7.2e-9 design).
6. **Structural:** Ê instead of 𝒱 (F1); the Ω×E Z₂ term in block form (F2); the exterior T-row slot at |k| ≥ K_E sup- or ℓ²-in-k, or α > 1 (F3); α ≥ ½.

---

## 9. Self-referee (adversarial)

- **S1. F1 is a strong claim; is it right?** The codimension count is elementary: D(A) is 4 boundary conditions per mode, 𝒱 is 5, and A: D(A) → H is bijective. The consequence (no exact E inverse onto 𝒱) follows by Fredholm index at fixed k. What could rescue 𝒱: E rows that are only Petrov–Galerkin on A(𝒱), with the complement tested by 66's c-row −PΔℓ₂. But then the level-0 pairings are not available, and a level-2-only form puts 72's pressure–transport term into first order (2σ̃xy with σ̃ ≈ 11). My estimate is K ≳ 3e3, not run. **Ê is the economical fix. The main cost is λ ≈ 1e-4 (c_∞ ×4.5).** A referee should check whether 72's own level-0 claim ("unchanged, it was already exact") was meant in 59's L²-test sense; if so, 72 and 59 need the same Ê correction.
- **S2. The outflow term uses U⁺ = 1.25 and C_B = 1 + sup τ_loc.** τ_loc is COMPUTED (mpmath, 10 m values plus the exact fit m/(2m+2)). The sup is observed, not proved (72 S1 has the same caveat). The localisation needs ηv ∈ H² with η vanishing to second order at 25, which holds for the quintic η. The D² inequality uses Grisvard on [25, 100]: outer circle convex, inner term 0. **Survives.**
- **S3. K_E "unchanged" is an optimiser statement,** as in 72 S7: level 0 sets K_E, and λ → 0 is admissible for K_E but not for the NK constants. The operative K is 290 < K_E(½) = 296 at G = 12, which is fine since q = 0.744 < 1 is all that is needed.
- **S4. Lemma 78-T's κ_P^B.** The Schur correction P = L_tcCL_ct enters the band pairing through its band-restricted norm. At κ_P^B = 1 the joint block fails. **This is the most sensitive new input.** It must come from certinv, restricted to the top bands, and must be computed in the same C as Σ (75 R1).
- **S5. The heuristic composites (c_nn) carry the closure.** With the rigorous norm products, s_gc = 11 and there is no joint block, as in 69 §2.7. The label is therefore "PROVED given certinv band composites", not better. 69 R4's warning stands in a sharper form: **κ_gct, s_gc, κ_P^B and λ_tc^B are required D1-c outputs**, along with κ_ct, β, λ_tc and λ_gc.
- **S6. E_x is IND in two places.**
  - (i) Λ_R(K) ≤ W_max‖𝔈_K‖_{L²(ℝ²)} bounds the sup only over 100 ≤ |x| ≤ 101. Beyond that, the claim that the screened kernel is negligible is not a bound.
  - (ii) Λ_S is a flat, scalar, near-diagonal estimate with an ASSUMED tensor factor √2.

  Both are on the binding row, so their C-R versions (66 §3.4's branch-and-bound, now with 𝔈_k) are the first computations to do.
- **S7. C_TA's (1 + |k|) weight** (66 R3) is still not applied. If 12's v-slot weight is (1 + |k|), C_TA grows by up to ×K_E and closure becomes impossible. **This must be settled from 12 before any number here is used.**
- **S8. θ_e.** The main runs keep θ_e = 1, which is conservative. The θ_e-free variant multiplies all of L_S by 1/θ_e², as a guard for 66 R6. That guard is conservative only if every exterior-column Lip term is inside L_S. It does not help anyway (4.9e-14).
- **S9. F2's Ω-slot weight.** The block-form bound needs |δΩ| ≤ ‖x − x̄‖_X, i.e. an Ω slot of weight ≥ 1 in X_S (ASSUMED; check 15 §2.1). With the weight h_Ω the row-g extra is 2Ξ_Ω/(Ωh_Ω).
- **S10. The ω_ℓ weights of the lift.** Making g←ℓ k-uniform moves the growth into the lift rows' Y weights. It then enters Y₀ (the lift residual, ≈ 1e-49 content, harmless) and Lip products landing in the lift rows. Those were not assembled here; they are bounded by the T-row rows of §7.1 up to ω_ℓ ≤ (k/K_E)^{0.67}, but **this is not written out**.
- **S11. The stock-JSON fold** (Y_T ⊕ Y_E summed, X-rows t and g maxed) is conservative, and the Ω extras are encoded there as pseudo-Lip rows divided by the relevant A-block. The authoritative numbers come from `a4b_assemble.py`'s exact 3×3 evaluation. The two agree on the entries, as checked by printing both.
- **S12. Everything is float.** The sups G, C_U, C_osc, G_osc, U⁺, v̄ and G_A are ASSUMED (37/59/60/66); c_nn, κ_P^B, λ_tc^B and L_ℓg are placeholders. **The formulas and the structural statements (F1–F4, the zero entries, Lemma 78-T, g←e = 0 + lift) are the deliverable; the numbers are INDICATIVE.**

---

## 10. Ledger lines proposed (for 02; NOT applied)
- **A4 (time-tail coupling): RE-DERIVED in unified conventions (78).**
  - A-pairing + one Schur block over T ⊕ Ê + Λ_P = 6.025.
  - c←g, t←g, g←t, g←g ≡ 0 in Z₀ (exact Schur).
  - The time tail enters through the ε-amplifications A_c / A_t / A_g = 2111 (373 at κ_Q^B = 4) / 183 / 63.9, and the joint-block loop ρ̂ = 0.52 (fails for κ_P^B ≳ 0.8, c_nn ≳ 2.5, or pessimistic sups).
- **g←e DERIVED:** exterior → Ê = 0; P̃ → Ê = 0 (Q_D Dirichlet); lift ℓ₀, ℓ₁ → Ê = 1.03θ_g/θ_ℓ (δ = 0.018). The return edge ℓ←g (66 §4.4(ii)) is OPEN; the loop needs it < 0.97.
- **NEW structural correction F1:** the time-tail space must be Ê (ψ″(R₁) free). 𝒱 with strong rows has no inverse (codimension 1 per (k, m)); 59/69/72's "exact E inverse" is corrected. The price is the outflow term (C_B = 1.707), which forces λ ≈ 1e-4 and gives c_∞ = 14.1. K_E is unchanged.
- **F2:** the Ω×E Lipschitz term only in block form (Ξ_Ω = 40; Z₂ row g +191). **New Ω×T → Y_T Lip row** (2K_E/Λ²) is missing from 64/75.
- **F3:** α ≥ ½ is required, and the exterior T-row slot at |k| ≥ K_E must not be ℓ¹-in-k at α = ½. **F4:** 69-T's N₀ pairing is withdrawn; Lemma 78-T (band-recursive, top band 4.71) replaces 69-T.
- **75's θ_T window SUPERSEDED.** Its lower edge is now 66's C_TA (97.6 at Λ = 6.025, screened), its upper edge 1/(εA_t). At ε = 0.1 or 1e-3 it is EMPTY. At ε = 1e-6 it is [133, ≥1e3], with best target 3.1e-14.
- **NK (plug-in): FAIL.** The binding rows are the collar rows e←t, e←g (Lemma 3′ constants with W ≈ 144). **Closure needs C_TA, E_x ≲ 10, ε ≲ 3e-4, ρ̂ < 1 (certinv band composites), L_ℓg ≲ 1** (target 3.5e-12–1e-11). Otherwise ε ≤ 1e-5 and ‖F(x̄)‖ ≲ 3e-14.
- **D1-c gains:** κ_P^B, κ_gct, s_gc, λ_tc^B, λ_gc, plus β (75). **A1 gains:** Λ_R(k) C-R with 𝔈_k (Plancherel bound 26.8 at k = 290, IND), Λ_S, and the ℓ←g trace constant. **12:** fix the v-slot k-weight (S7) first.
