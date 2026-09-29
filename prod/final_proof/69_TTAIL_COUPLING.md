# 69 — Time-tail (GP-E) coupling entries for Z₀ and Z₂ (BLOCKER A4)

2026-09-28. Answers ledger v16 BLOCKER 4 ("time-tail coupling entries not derived"), 64 R8 (entries 7, 8, 9, 13, 14 were placeholders), and the REFEREE_LOG "58, 59, 61" notes on 59 (α > ¼; E→interface cutoff constant; the m = 0 pressure caveat). Inputs: 59 (GP-E, `ttail_KE.py`), 63 (Lemma M, blocks), 64 (Z₀/Z₂ algebra, JSON), 47 (T, bridge), 54 (‖T‖, C1(b)), 58 (c_E = 1), 60 (G_W ≈ 10–12), 61 (global Λ), 62 (Schur gluing), 15 §2.1 (slot definitions), 37 (ASSUMED local sups).

**02_LEAF_LEDGER.md was NOT edited. No other proof file was edited.** `scripts/z0z2_inputs.json` is untouched; all changes are in the copy `scripts/z0z2_inputs_a4.json`.

**Scripts** (float, INDICATIVE):
- `scripts/ttail_coupling.py` → `ttail_coupling.log`, `ttail_coupling.json` (≈ 25 s). Every per-unit entry of §§1–6 at the scenario sups, plus sensitivities in κ_Q^B, α, Λ_P, c_nn.
- `scripts/z0z2_assemble.py scripts/z0z2_inputs_a4.json [--indicative]` → `z0z2_a4.log` (the 64 assembler, unchanged, rerun on the copy).
- `scripts/z0z2_a4_scan.py` → `z0z2_a4_scan.log` (≈ 3 min). The assembler scans only θ_T and σ_b, so this scans the new free scaling θ_g as well, over the sensitivity cases of §7.

Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / ASSUMED / OPEN, as in 64.

## 0. Status

| # | entry (row ← col) | definition | bound (formula) | value at the main row (G = 12, K_E = 290) | label |
|---|---|---|---|---|---|
| 1 | g-norm and E inverse (§1) | ‖v‖²_g = s₀N₀² + ν‖w∇v‖² + λ(s₂N₁² + ν‖wΔv‖²), w_k = \|k\|^α | ‖L_gg⁻¹‖_{Y_E→g} ≤ **Γ_E = √(ρ₀²/(s₀ΩK_E) + λρ₂²/ν)/(1−q)** | Γ_E = 0.68 (0.59–0.81 over the grid) | PROVED given D1-b (m ≠ 0 only, §1.5); value IND |
| 2 | Σ_k‖v_k‖_∞ (§1.4) | ℓ¹-in-time sup of E | **c_∞ = π^{-½}2^{-½}(s₀λνΩ)^{-¼}(Σ_{\|k\|≥K_E}\|k\|^{-2α-½})^{½}**; finite **iff α > ¼** | 3.14 (α = ½) | PROVED (c_E = 1 by 58) |
| 3 | core band norms (§2.1) | κ₀^B, κ_∇^B: ℓ²L²(D) norms of u_c, ∇u_c on the band K_E−25 ≤ \|k\| < K_E per unit ‖x_c‖_{X_S} | **κ₀^B ≤ 8.52/(K_E−25)**; **κ_∇^B ≤ 8.52/√(K_E−25) + √(πM_e)/(K_E−25)** (Lemma 69-G) | 0.032; **0.66** (59 used C_∇-type 85) | PROVED (given J no-slip, M_e, 15's slots) |
| 4 | **c ← g** (time tail → core) | κ_cg/θ_g, κ_cg := ‖CL_cg‖_{g→X_S} | κ_cg ≤ κ_Q^B·ℓ_cg, **ℓ_cg = K_E^{-α}min(C⁺a₁ + G⁺a₀, (C⁺Λ₃ + G⁺)a₀)** | ℓ_cg = 0.024; κ_cg = 24 at κ_Q^B = 10³ (plug-in), 0.10 at κ_Q^B = 4 | formula PROVED; κ_Q^B OPEN |
| 5 | **g ← c** (core → time tail) | Gauss–Seidel: θ_g·‖L_gg⁻¹L_gc E^p‖ | **θ_gβ_gc‖E^p‖_X**, β_gc ≤ Γ_E·w⁺(C⁺κ_∇^B + G⁺κ₀^B) | β_gc = 1.38 (1.1–3.7) | PROVED; Ep OPEN (D2) |
| 6 | **g ← t** (T → time tail) | (θ_g/θ_T)‖L_gg⁻¹L_{g,ct}(I − A_ctL)\|_T‖ | **(θ_g/θ_T)(β_gcκ_ct^B + β_gt‖S‖)**, β_gt ≤ Γ_Ew⁺(C⁺/Λ_P + G⁺/Λ_P²) | β_gt = 1.14 (Λ_P = 4), 0.27 (Λ_P = 10) | PROVED; κ_ct^B, ‖S‖ OPEN |
| 7 | **t ← g** (time tail → T) | (θ_T/θ_g)‖L_tt⁻¹(L_tg − L_tcCL_cg)‖ | **(θ_T/θ_g)(‖T‖ℓ_tg + β_tcκ_cg)**, ℓ_tg = K_E^{-α}(C⁺a₁ + G⁺a₀) | ‖T‖ℓ_tg = 1.43 | PROVED given D1-b |
| 8 | **g ← g** (time-tail self) | coercivity defect = **0** (exact Lax–Milgram); Schur S_g = L_gg⁻¹L_{g,ct}A_ctL_{ct,g} | ‖S_g‖ ≤ core path + T path (§2.5), T path via the **kΩ-aware T band lemma (Lemma 69-T)** | **1.16 at Λ_P = 4 (> 1)**; 0.68 / 0.38 at Λ_P = 6 / 10 | formula PROVED; value IND |
| 9 | (T⊕E) joint block (§3) | exact inverse of [[L_tt, L_tg], [L_gt, L_gg]], then GS with the core | needs **ρ_TE = Γ_E m_gt ℓ_tg < 1**; all t↔g Z₀ entries vanish, B norms × 1/(1−ρ) | ρ = 0.75 / 0.43 / 0.23 at Λ_P = 4 / 6 / 10 | PROVED algebra; value IND |
| 10 | **e ← g** (time tail → interface) | design I (E up to R₁ = 100): z_eI·κ_R·c_∞/θ_g on the velocity rows; **GAP** on the ω/∇ω/P̃ slots | cutoff constant: ‖Δ(χv)‖ ≤ ‖Δv‖ + **0.0625**‖∇v‖ + **0.00323**‖v‖ (§4.2); **not needed**: 58's global Agmon gives c_∞ directly | 1.2e6/θ_g (design I; z_eI = 2.6e3 ASSUMED) | formula PROVED; unusable |
| 11 | e ← g, g ← e, design II (**recommended**) | E supported in 1 < r < 98; [98, 100] carried by the collar/exterior class at \|k\| ≥ K_E | e←g ≤ c_Γ(K_E)Ξ/θ_g; g←e = θ_g z_ge | 0.013 / 0.04θ_g (plug-ins) | e←g inherited (19 §2); **g←e NOT derived (IFACE-REG / 54 N1)** |
| 12 | Lip rows with E (§6) | nine rows (E×E, E×core, E×T into Y_T and Y_E; E→interface) | explicit, α > ¼ (§6 table) | E×E→Y_T 1.30/θ_g², E×T→Y_T 2.97/(θ_gθ_T), →Y_E 763 + … | PROVED formulas; C_∇ = 10 ASSUMED where it enters |
| 13 | m = 0 pressure (C59-1) | ⟨∇π, Δv⟩ at angular mode 0 | **≡ 0** for v ∈ V_E (and T): m = 0 fields are azimuthal, ∇π₀ is radial (§1.5) | — | PROVED |
| 14 | **NK rerun (§7)** | 64 assembler on `z0z2_inputs_a4.json` | — | **FAIL**: plug-ins Z₀ ≈ 12 (GS) / 72 (joint); best optimistic case Z₀ = 0.98, target 4.6e-17 | IND/ASSUMED |

**Bottom line.**
1. Every time-tail coupling entry of 63/64 now has a definition, a proof of its bound, and a float value. There are no placeholders left in the copy JSON. The one exception is **g ← e** (collar/exterior → E), which is the same object as 54 N1 / IFACE-REG and is not derived here.
2. **The entries do not close with the current plug-ins.** The binding pieces are:
   - (a) **‖S_g‖ ≈ 1.16 at the global Λ_P = 4** that 61 C61-1 forces. The T↔E loop runs through T's crude Poincaré bounds. It drops below ½ only for Λ_P ≳ 9, i.e. once the element-local (weighted) level-2 sizing of D1-b is proved.
   - (b) **The composites κ_cg and κ_ct^B.** With 64's plug-ins (κ_Q = 10³, κ_ct = 2) they are ×10–10³ too large. Closing needs κ_Q^B ≲ 30 and κ_ct^B ≲ 0.1 (certinv band composites).
   - (c) ‖S‖ ≲ 0.3 and ‖E^p‖ ≲ 0.01.
   With all of (a)–(c) granted, Z₀ ≈ 0.98–1.03. That is still marginal, because z_ge and the 1/(1−ρ) inflation remain.
3. **Two structural findings:**
   - (i) With E running up to r = 100, the E→interface entry is ~10⁶/θ_g, and the derivative slots are a GAP. **E must be kept off [98, 100]** (design II), exactly like 64's "tail-free last element" for T.
   - (ii) **59's C_∇-type κ_∇ ≈ 85 is replaced by a PROVED 0.66** (Lemma 69-G). The core→E feed was never the problem. The problem is the X_S-vs-L² mismatch on the *return* path (κ_Q^B), which is why the Gauss–Seidel (or joint) form is required and block-Jacobi is hopeless (§2.7).

---

## 1. The E component: norm, inverse, sup constants

Setting as in 59: B_E = {|k| ≥ K_E}, K_E > 12.5 (no crossing), and V_E = {v ∈ H²(D_E)², div v = 0, v = 0 on r = 1, v = ∇v = 0 on the outer circle}. D_E = {1 < r < R_E}, with R_E = 100 (design I, as in 59) or R_E = 98 (design II, §4). The weight is w_k = |k|^α.

One-sided coupling sums (59 §4.1): **C⁺ = C_osc/2**, **G⁺ = G_osc/2**, **w⁺ = (K_E + 24)^α**, **w₋ = K_E^α**. The band below is B₋ = {K_E − 25 ≤ |k| < K_E}; the band above is B₊ = {K_E ≤ |k| < K_E + 25}.

### 1.1 Named inputs (orbit sups ASSUMED; `ttail_coupling.py` SCEN)

| input | meaning | main row | grid | source |
|---|---|---|---|---|
| G | sup_{x,t}\|∇U\| (G_full) | 12 | 10, 12 | 60: G_W ≈ 10–12 used as a conservative stand-in (60 itself says G_A ≈ 7–8 < G_W) |
| G_s | sup\|sym∇U\| | G | G, G/2 (wall) | 59 |
| C_U | sup\|U\| | 1.75 | 1.75, 2.1 | 59 / 60 (C_W ≈ 2–3 is a Wiener sum ≥ C_U) |
| C_osc | Σ_{j≠0}sup\|U_j\| | 0.25 | 0.25, 0.5 | 59, 37 |
| G_osc | Σ_{j≠0}sup\|∇U_j\| | 2 | 2, G/2 = 6 | 60 §4 (wall 0.69 + interior O(1)); 59 used G/2 (pessimistic) |
| Λ_P | global tail Poincaré (61 C61-1) | 4 | 4, 6.03, 10, 34.5 | 64 JSON / 54 Λ_min / element-local (D1-b pending) |
| q₂, ‖T‖ | T coercivity | 0.3, 46.4 | — | 64 JSON |
| M_e | core angular band limit at r ≈ 100 | 390 | — | 63 A13 |
| κ_Q^B | ‖C‖_{ℓ²L²(B₋)→X_S} | 10³ (plug-in) | 4, 30, 10², 10³, 1.2e4 | 64 κ_Q; 1.2e4 = a high-k heuristic (§2.7) |
| κ_ct^B, κ_cg | band composites | 2, κ_Q^B·ℓ_cg | — | new; certinv |
| Λ₃ | sup‖∇Δt‖/‖Δt‖ on J_band | 30 | — | ASSUMED |
| c_nn | core non-normality in the band H¹/L² response | 1 | 1–30 | 62 §1.3-type heuristic |

### 1.2 The g-norm [DEFINED]
For the design parameters (λ, s₀, s₂) of 59 §2.4:

  ‖v‖²_g := s₀N₀² + ν‖w∇v‖² + λ(s₂N₁² + ν‖wΔv‖²),  N_ℓ² = Σ w_k²|k|Ω‖∇^ℓ v_k‖².

This is exactly the "good" diagonal of 59's quadratic form, so no constant is lost converting it. It gives three conversions:

  ‖wv‖ ≤ a₀‖v‖_g, a₀ = (s₀ΩK_E)^{-½};  ‖w∇v‖ ≤ a₁‖v‖_g, a₁ = min(ν^{-½}, (λs₂ΩK_E)^{-½});  ‖wΔv‖ ≤ a₂‖v‖_g, a₂ = (λν)^{-½}.

### 1.3 Inverse bound [PROVED given 59 §2 and D1-b]
59's form satisfies bad(x, y, z) ≤ q·good_D(x, y, z), with good_D ≤ ‖v‖²_g (since N_ℓ² ≥ ΩK_E‖w∇^ℓ v‖²). Hence ‖v‖²_g − bad ≥ (1 − q)‖v‖²_g. The right-hand side is ‖wf‖(ρ₀‖wv‖ + λρ₂‖wΔv‖) ≤ ‖wf‖(ρ₀²/(s₀ΩK_E) + λρ₂²/ν)^{½}‖v‖_g by Cauchy–Schwarz against s₀ΩK_E‖wv‖² + λν‖wΔv‖² ≤ ‖v‖²_g. Therefore

  **‖L_gg⁻¹f‖_g ≤ Γ_E‖wf‖,  Γ_E = (ρ₀²/(s₀ΩK_E) + λρ₂²/ν)^{½}/(1 − q),  ρ_i = √(1 + s_i²).**

The g←g coercivity defect is therefore **0**: A_g = L_gg⁻¹ is exact, as in 59 item 5. This is conditional on the level-2 pressure term (D1-b, §1.5), exactly like K_E.

**Design choice.** 59's min-q design takes λ → 10⁻³ at the floor. An unconstrained loop minimisation drives λ → 0, which kills level 2 and sends c_∞ and Z₂ to ∞ (first run, not kept). `ttail_coupling.py` therefore restricts λ ∈ [10⁻³, 10⁻¹] and minimises ‖S_g‖ + β_gcℓ_cg + 10⁻³c_∞ ("glue" design). Result at the main row: (λ, s₀, s₂) = (10⁻³, 1.11, 0.666) and q = 0.63 (it is not a K_E design: K_E = 290 is the task's fixed value and q < 1 is all that is required).

### 1.4 The ℓ¹-in-time sup constant (answers C59 "α > ¼") [PROVED]
By 58, ‖u‖_∞ ≤ π^{-½}‖u‖^{½}‖Δu‖^{½} holds for u ∈ H¹₀(D_E) with Δu ∈ L². V_E ⊂ H¹₀, so c_E = 1 and **no wall extension is needed**. Write A_k = ‖v_k‖ and B_k = ‖Δv_k‖, with a_k² = s₀|k|Ωw_k²A_k² and b_k² = λνw_k²B_k², so that Σ(a_k² + b_k²) ≤ ‖v‖²_g. Then

  Σ_k‖v_k‖_∞ ≤ π^{-½}Σ_k (a_kb_k)^{½}/(w_k(s₀λν|k|Ω)^{¼}) ≤ **π^{-½}2^{-½}(s₀λνΩ)^{-¼}(Σ_{|k|≥K_E}|k|^{-2α-½})^{½}·‖v‖_g =: c_∞‖v‖_g.**

The sum is finite **iff α > ¼**, as the referee said. 59's "only α = ½" is corrected. Two auxiliary sums, both PROVED the same way, are used in §6:
- ‖(w_k‖v_k‖_∞)‖_{ℓ²} ≤ π^{-½}2^{-½}K_E^{-¼}(s₀Ωλν)^{-¼}‖v‖_g (any α);
- Σ_k‖∇v_k‖ ≤ (Σ|k|^{-2α-1})^{½}(λs₂Ω)^{-½}‖v‖_g (α > 0).

Side remark (not used): the ℝ² Fourier split gives the Agmon constant **½** instead of π^{-½} = 0.564. With t = ‖f‖²/‖Δf‖², ‖f‖_∞ ≤ (2π)^{-2}∫|f̂| ≤ (2π)^{-1}(π/√2)·√(2‖f‖‖Δf‖) = ½‖f‖^{½}‖Δf‖^{½}. For H¹₀(D) functions 58's heat-kernel route is the one that is proved, so π^{-½} stays.

α trade-off (`ttail_coupling.log` [3], main row):

| α | 0.3 | **0.5** | 0.75 | 1.0 |
|---|---|---|---|---|
| c_∞ | 21.8 | 3.14 | 0.54 | 0.11 |
| β_gc (∝ w⁺) | 0.44 | 1.38 | 5.9 | 24.9 |
| Lip E×core×core → Y_E (∝ (2K_E)^α) | 214 | 763 | 3.7e3 | 1.8e4 |

**α = ½ is kept.** The feed into E grows like K_E^α, and c_∞ shrinks like K_E^{¼−α}.

### 1.5 Pressure at level 2: the m = 0 mode is harmless [PROVED]
C59-1 said the identity ‖Δv‖² = ‖Av‖² + ‖∇h‖² fails at m = 0 on the annulus. What the energy estimate actually needs is the pairing ⟨∇π, Δv⟩ (and ⟨∇π, HΔv⟩), and that pairing splits over angular modes by Parseval in θ. At m = 0, div v = 0 gives (rv_r)′ = 0. Since v_r(1) = 0, this forces v_r ≡ 0, so v₀ = v_θ(r)e_θ and Δv₀ = (v_θ″ + v_θ′/r − v_θ/r²)e_θ is azimuthal. Meanwhile ∇π₀ = π₀′(r)e_r is radial. **So ⟨∇π₀, Δv₀⟩ = 0 pointwise.** The same holds for T fields (u_t = 0 at r = 1).

For m ≠ 0 the annulus factor (1 + R^{−2|m|})/(1 − R^{−2|m|}) is ≤ 1.0002 at R = 98–100. D1-b is therefore now purely the m ≠ 0 trace bound. The K_E values stay conditional on it (59 R4).

## 2. Core ↔ E and T ↔ E entries

### 2.1 Lemma 69-G (core band norms) [PROVED]
Let x_c ∈ J, where J satisfies no-slip at r = 1 (47 §1 / 34 basis), has angular band limit |m| ≤ M_e, and carries 15 §2.1's slots. For the band B₋ (|k| ≥ K_E − 25):
- (a) κ₀^B := sup ‖(‖u_{c,k}‖_{L²(D)})_{k∈B₋}‖_{ℓ²}/‖x_c‖ ≤ ‖W⁻¹‖_{L²(D)}/(K_E − 25) = **8.52/(K_E − 25)**.
- (b) κ_∇^B := sup ‖(‖∇u_{c,k}‖_{L²(D)})‖_{ℓ²}/‖x_c‖ ≤ **8.52/√(K_E − 25) + √(πM_e)/(K_E − 25)**. (W_min = √2 is used on the ring r = R₁.)

*Proof.*
- (a) ‖u_k‖_{L²} ≤ ‖W⁻¹‖_{L²}sup W|u_k|. By the e-slot, Σ_{k≠0}ρ^{|k|}|k|·sup W|u_k| ≤ ‖x‖, with ρ ≥ 1. Then ℓ² ≤ ℓ¹, and |k| ≥ K_E − 25 on B₋.
- (b) For div-free u, ∫_D(|∇u|² − |ω|²) = ∮_{∂D}n·(u·∇)u ds, because |∇u|² − ω² − (div u)² is a null Lagrangian. The wall term vanishes (u = 0). At r = R₁, div u = 0 turns the radial derivative into tangential ones: R₁∫e_r·(u·∇)u dθ = ∫[−|u|² + u_θ∂_θu_r − u_r∂_θu_θ]dθ. The two cross terms are ≤ M_e∫|u|²dθ ≤ 2πM_e sup|u|². Hence ‖∇u_k‖² ≤ ‖ω_k‖² + 2πM_e sup_{R₁}|u_k|². Now bound the pieces with the slots: ‖ω_k‖ ≤ 8.52·sup W|ω_k|, the d½ slot gives Σ|k|^{½}sup W|ω_k| ≤ ‖x‖, the e slot gives Σ sup|u_k| ≤ ‖x‖/(√2(K_E − 25)), and ℓ² ≤ ℓ¹. For complex harmonics the identity holds for Re of the conjugate pairing and the bounds are unchanged. ∎

Value: **κ_∇^B = 0.66 (K_E = 290), 0.59 (340)**, against 59's implicit 8.52·C_∇ = 85 (C_∇ = 10 ASSUMED). This removes the only C_∇ dependence of the core → E feed.

### 2.2 c ← g [formula PROVED; κ_Q^B OPEN]
Under both the Gauss–Seidel and the joint design (§3), A's core block applied to L x_g gives the entry **κ_cg/θ_g** with κ_cg := ‖CL_cg‖_{g→X_S}. L_cg v lives on B₋ (k − j < K_E needs j of one sign). By Young's inequality in k, with the one-sided sums:
- **route (a)**, L² data: ‖L_cg v‖_{ℓ²L²} ≤ w₋⁻¹(C⁺‖w∇v‖ + G⁺‖wv‖) ≤ w₋⁻¹(C⁺a₁ + G⁺a₀)‖v‖_g;
- **route (b)**, IBP onto the core test functions, then Riesz. The core rows are q_i = ⟨L_cg v, −Δt_i⟩ = ⟨v, M_j*t_i⟩, where M_j*t = (U_j·∇)Δt + (∇U_j)ᵀΔt. The boundary terms vanish because v = 0 on ∂D_E. So |q_i| ≤ ‖v‖(C⁺Λ₃ + G⁺)‖Δt_i‖, and by Riesz on span{−Δt_i} there is an L² datum g with the same rows and ‖g‖ ≤ (C⁺Λ₃ + G⁺)w₋⁻¹a₀‖v‖_g.

So **κ_cg ≤ κ_Q^B·ℓ_cg**, ℓ_cg = min(a, b). The value is **ℓ_cg = 0.024** (0.020–0.058 over the grid; route (b) wins at Λ₃ = 30). κ_cg itself should be computed as a composite (the band rows of C applied to the columns L_cg), in the same pass as κ_ct.

### 2.3 g ← c [PROVED; ‖E^p‖ OPEN]
Gauss–Seidel with the core first (59 §4.2; 64 §2.2 pattern): on J, (I − AL)x_c has g-component −L_gg⁻¹L_gcE^px_c. Hence **g←c = θ_gβ_gc‖E^p‖_X**, with

  β_gc := ‖L_gg⁻¹L_gc‖_{X_S→g} ≤ Γ_E·‖wL_gcx_c‖/‖x_c‖ ≤ Γ_E·w⁺(C⁺κ_∇^B + G⁺κ₀^B)  (w_k ≤ w⁺ on B₊; Young in k).

Values: **β_gc = 1.38** (1.13–1.25 at the mid rows; 2.9–3.7 at the pessimistic G_osc = 6 rows).

### 2.4 g ← t [PROVED; κ_ct^B, ‖S‖ OPEN]
On the T column, (I − A_ctL)u_t = (−CL_ctu_t, Su_t) (47 §5.1). Its g-component under GS is −L_gg⁻¹(L_gc(−CL_ctu_t) + L_gtSu_t). L_gc reads only the B₋ harmonics of the core field, so

  **g←t ≤ (θ_g/θ_T)(β_gcκ_ct^B + β_gt‖S‖)**, where κ_ct^B := ‖P_{B₋}CL_ct‖_{T→X_S} and β_gt := Γ_E·w⁺(C⁺/Λ_P + G⁺/Λ_P²).

The β_gt bound uses ‖∇u_t‖ ≤ ‖u_t‖_T/Λ_P and ‖u_t‖ ≤ ‖u_t‖_T/Λ_P² (global Λ, 61 C61-1). Values: **β_gt = 1.14 (Λ_P = 4), 0.59 (6.03), 0.27 (10)**. κ_ct^B is the band block of the κ_ct composite, so it is free once κ_ct is computed. The plug-in is κ_ct = 2, i.e. no band gain.

### 2.5 g ← g: the Schur term S_g [formula PROVED; value IND]
The column-g self entry is S_g := L_gg⁻¹L_{g,ct}A_ctL_{ct,g}. It is scale-free, like 47's S. It has two paths:
- **core path:** ‖L_gg⁻¹L_gcCL_cgv‖ ≤ Γ_Ew⁺(C⁺κ_{Q1}^{BB} + G⁺κ_{Q0}^{BB})·ℓ_cg^{(a)}. Here κ_{Qℓ}^{BB} is the band → band H^ℓ response of the core. The heuristic c_nn/√(ν(K_E−25)Ω) and c_nn/((K_E−25)Ω) is ASSUMED (it is iΩk-dominated). Value **0.029 (c_nn = 1), 0.29 (c_nn = 10)**. It is not binding for c_nn ≲ 10.
- **T path:** L_gg⁻¹L_gtT(L_tg − L_tcCL_cg). The crude route ‖T‖/Λ_P and ‖T‖/Λ_P² loses the iΩk damping. The next lemma recovers part of it.

**Lemma 69-T (kΩ-aware band outputs of T) [PROVED given D1-b].** Let u = L_tt⁻¹f with X := ‖Δu‖ ≤ ‖T‖‖f‖. Pair with −HΔu (H = −i·sgn k, H(0) = 0, a contraction commuting with Δ). The boundary terms vanish: U = 0 at r = 1 and ∇u_t = 0 at r = 100 (54 C1(b)). With 59's ‖D²u‖ ≤ ‖Δu‖ + 2‖∇u‖ for H¹₀ fields:

  N₁² := Σ|k|Ω‖∇u_k‖² ≤ ‖f‖X + (2G/Λ_P² + C_U(1 + 2/Λ_P)/Λ_P)X².

Pairing with Hu, which lies in V, so the pressure drops:

  N₀² := Σ|k|Ω‖u_k‖² ≤ (X/Λ_P²)(‖f‖ + C_UX/Λ_P + GX/Λ_P²).

Hence on B₋ we get **y^B := ‖∇u‖_{B₋} ≤ N₁/√((K_E−25)Ω)** and **z^B ≤ N₀/√((K_E−25)Ω)**. The pressure term in the first pairing is the same D1-b object as in the Re estimate. ∎

Values at K_E = 290, per unit ‖f‖: y^B/z^B = **6.49/1.21** (Λ_P = 4) against crude 11.6/2.90; 4.55/0.59 (6.03); 3.02/0.25 (10).

  **‖S_g‖ ≤ Γ_Ew⁺(C⁺y^B + G⁺z^B)(ℓ_tg + κ_tcQℓ_cg^{(a)}) + core path**, with κ_tcQ = 0.5 (54, OPEN).

**Values (main row): 1.16 at Λ_P = 4**, 0.68 at 6.03, 0.38 at 10, 0.14 at 34.5 (59's element-local Λ). Pessimistic G_osc = 6 gives 5.8–8.7 at Λ_P = 4.

### 2.6 t ← g [PROVED given D1-b]
A's t-row applied to L_{·,g}: −θ_TL_tt⁻¹(L_tg − L_tcCL_cg)v/θ_g. This gives **t←g ≤ (θ_T/θ_g)(‖T‖ℓ_tg + β_tcκ_cg)**, with ℓ_tg = ℓ_cg^{(a)}. Route (b) is not available here, because ∇Δt ∉ L² for t ∈ T. Value: **‖T‖ℓ_tg = 1.43** (1.19 at K_E = 340; 2.8–3.4 pessimistic).

### 2.7 Why block-Jacobi is hopeless, and what κ_Q^B is
With A_g = L_gg⁻¹ alone, the entries are c←g = κ_cg/θ_g and g←c = θ_gβ_gc. Their product β_gcκ_cg is scale-free and must be < 1. **It is 33 at κ_Q^B = 10³ and 0.13 at κ_Q^B = 4** (`log` [2]; with 59's κ_∇ = 85 the first pass gave 1.4e3). GS replaces g←c by θ_gβ_gc‖E^p‖, so the product becomes κ_cgβ_gc‖E^p‖. That is the same window structure as 64's κ_ctβ_tc‖E^p‖.

The size of κ_Q^B at |k| ≈ 270 is a norm mismatch, not physics. The pure-L² loop is ~C_osc²/(4νΩK_E) ≈ 4e-3. A high-k heuristic for the e-slot, |k|·κ_R·0.564·(|k|Ων)^{-½}, gives κ_Q^B ~ 1.2e4 (INDICATIVE). That matches 63 R3's warning. **κ_Q^B, κ_cg and κ_ct^B must be computed as band composites by certinv (D1-c)**, never as norm products.

## 3. The joint (T⊕E) block (recommended gluing)

### 3.1 Algebra [PROVED]
Let B := [[L_tt, L_tg], [L_gt, L_gg]]⁻¹, and take A = C + B(I − LC) (47 §5.1 with T replaced by T⊕E). As in 47, I − AL = (I − BL)(I − CL). On T⊕E, (I − BL)y = 0 for y ∈ T⊕E, so **every t↔g entry disappears from Z₀**. What remains:
- c ← (t, g): κ_ct/θ_T and κ_cg/θ_g;
- (t, g) ← c: ‖BL_{tg,c}‖‖E^p‖;
- (t, g) ← (t, g): the joint Schur BL_{tg,c}CL_{c,tg}.

B exists iff the Schur complement Σ_g = L_gg − L_gtL_tt⁻¹L_tg is invertible. That is guaranteed if

  **ρ_TE := ‖L_gg⁻¹L_gtL_tt⁻¹L_tg‖_g ≤ Γ_E·m_gt·ℓ_tg < 1**, with m_gt := w⁺(C⁺y^B + G⁺z^B) (Lemma 69-T).

Put d := 1/(1 − ρ_TE). Then ‖B_gg‖ ≤ Γ_Ed, ‖B_gt‖ ≤ Γ_Em_gtd, ‖B_tg‖ ≤ ‖T‖ℓ_tgΓ_Ed and ‖B_tt‖ ≤ ‖T‖d.

**Values: ρ_TE = 0.755 / 0.431 / 0.234 at Λ_P = 4 / 6.03 / 10** (d = 4.1 / 1.8 / 1.3).

### 3.2 Entries (joint) [PROVED given the ingredients]
| entry | bound |
|---|---|
| t ← c | θ_T‖E^p‖·d(β_tc + ‖T‖ℓ_tgβ_gc) |
| g ← c | θ_g‖E^p‖·d(β_gc + Γ_Em_gt·‖L_tc‖), where ‖L_tc‖ = β_tcν(1−q₂) |
| t ← t | d(‖S‖ + ‖T‖ℓ_tgβ_gcκ_ct^B) |
| g ← g | d(core path + T-chain path Γ_Em_gtκ_tcQℓ_cg^{(a)}) |
| t ← g | (θ_T/θ_g)·d(β_tc + ‖T‖ℓ_tgβ_gc)κ_cg |
| g ← t | (θ_g/θ_T)·d(β_gcκ_ct^B + ρ_TE‖S‖/(‖T‖ℓ_tg)) |
| g ← e | θ_g·d·z_ge |

The A-blocks become A_TS = θ_T(‖T‖ℓ_tgΓ_Ed + β_t^JA_core) and A_gS = θ_g(Γ_Ed + β_g^JA_core), etc. They are in the JSON, with switch `joint`.

**Joint vs GS.** Joint removes the direct ‖T‖ℓ_tg = 1.43 term from t←g, which is what kills GS (§7 case C0 vs C1). The price is the factor d, and that factor is benign only once Λ_P ≳ 6. **The t→c→g→t loop ‖T‖ℓ_tgβ_gcκ_ct^B ≈ 2κ_ct^B survives in any ordering**, and it sets the requirement κ_ct^B ≲ 0.1.

## 4. Time tail → interface / exterior

### 4.1 Design I (E up to R₁ = 100, as 59 wrote it)
The interface rows (n_v, the velocity part of the T-row, P̃ on [98, 100]) read sup W|v|, with W ≤ κ_R = 142.48. Summed over |k| ≥ K_E (ρ = 1 is required on those slots, since Σρ^{2|k|}|k|^{-…} diverges for ρ > 1; see R5):

  **e←g ≤ z_eI·κ_R·c_∞/θ_g**, with z_eI := ‖A_{e←interface}‖ per unit interface sup datum (ASSUMED 2.6e3 = 63 A11's C_P chain).

Value: **1.2e6/θ_g**. The T-row's ω, ∇ω and P̃ slots on A = [98, 99] are **not bounded at level 2** (no sup of ∇v). That is the same GAP as 64 §2.4's C_TA. Design I is unusable (§7 case H1: Z₀ ≈ 10³).

### 4.2 The cutoff constant (answers the referee) [PROVED]
Take χ(r) = η((r − 50)/48), η(s) = 3s² − 2s³ on [0, 1], with χ = 0 for r ≤ 50 and 1 for r ≥ 98. Then χ ∈ W^{2,∞}, and:
- ‖∇χ‖_∞ = 1.5/48 = **0.03125**;
- ‖Δχ‖_∞ ≤ 6/48² + 1.5/(48·50) = **0.003229**;
- ‖Δ(χv)‖ ≤ ‖Δv‖ + **0.0625**‖∇v‖ + **0.003229**‖v‖;
- χv ∈ H²(ℝ²) after zero extension (v = ∇v = 0 at R_E; supp χv ⊂ {r ≥ 50}).

With Agmon on ℝ², the per-harmonic terms are summed as in §1.4:

  Σ_k‖χv_k‖_∞ ≤ π^{-½}[2^{-½}(s₀λνΩ)^{-¼}S_a^{½} + (2·0.03125)^{½}2^{-½}(s₀Ων)^{-¼}S_a^{½} + 0.003229^{½}(s₀Ω)^{-½}S_b^{½}]‖v‖_g =: c_χ‖v‖_g,

where S_a = Σ|k|^{-2α-½} and S_b = Σ|k|^{-2α-1}. Value c_χ = 3.29 against c_∞ = 3.14. **The cutoff is unnecessary:** 58's global bound (c_E = 1 on H¹₀) already gives c_∞ without touching the wall, and it is 5% sharper. 59's "no c_E" claim is correct either way.

### 4.3 Design II (recommended): E off the collar
Take R_E = 98, so V_E has v = ∇v = 0 at r = 98. The coercivity proof (59 §2, §1.3 here) is unchanged, because it only uses the outer boundary conditions. K_E is unchanged too: the sups are over a subset.
- **E→interface rows ≡ 0 and the derivative-slot GAP ≡ 0** (PROVED: E vanishes on [98, 100]).
- The collar [98, 100] at |k| ≥ K_E is carried by the exterior/collar sup class of 19 §2, extended inward to r ≥ 98 − δ. The e↔g coupling is then its partition-of-unity commutator, i.e. **19 §2's c_Γ(K)Ξ at K = K_E**: e←g ≤ c_Γ(K_E)Ξ/θ_g. c_Γ ∝ K^{-½} gives ≈ 4e-3 at K_E = 290 (IND); Ξ is OPEN.
- **g ← e** (the collar field's commutator residual in the E rows) needs a gradient bound on the collar-class field, which the sup class does not carry. That is 54 N1 / IFACE-REG. **It is not derived here.** Plug-in z_ge = 0.04 (= c_ΓΞ), status OPEN.
- 59's Schwarz decay rate β_E ≈ 8–14 applies to data-localised responses. It does **not** bound a Z₀ column norm over the unit ball, so it is not used.

## 5. Constants used for products (PROVED)
- C_u^J := sup Σ_k sup_D|u_{c,k}|/‖x_c‖ ≤ 1 + 1/√2 = **1.707** (a₀ slot at k = 0, e slot with W ≥ √2 at k ≠ 0).
- Σ_k sup|∇u_{c,k}| ≤ C_∇/√2, with C_∇ as in 47 §4.1 (OPEN, ASSUMED 10). It enters only the Lip rows, never Z₀.
- On T: Σ_{|k|<K_E}‖u_{t,k}‖_∞ ≤ π^{-½}√(2K_E)‖u_t‖_T/Λ_P (58's global Agmon, ℓ¹ ≤ √(#k)ℓ²).

## 6. Lip rows involving E [formulas PROVED; α = ½; values at the main row]
DF(x) − DF(x̄) = 2B(x − x̄, ·). Every entry below includes both orderings. Norm factors are per unit of the unscaled component norms; the θ's are applied in the JSON.

| row | formula | value |
|---|---|---|
| E×E → Y_T | 2c_∞a₁/w₋ · θ_g⁻² | 1.30 |
| E×core → Y_T | 2(C_u^Ja₁ + a₀C_∇/√2)/w₋ · θ_g⁻¹ | 0.775 |
| E×T → Y_T | 2(c_∞/Λ_P + π^{-½}√(2K_E)a₁/(Λ_Pw₋)) · (θ_gθ_T)⁻¹ | 2.97 |
| core×core → Y_E | 2(2K_E)^αI_WC_∇ (47's C_uW convention) | 763 |
| E×core → Y_E | 4(C_∇a₀/√2 + C_u^Ja₁) · θ_g⁻¹ (w_k ≤ 2w_{k_v}) | 26.4 |
| E×E → Y_E | 2·2^α(c_∞a₁ + ‖(w‖v‖_∞)‖_{ℓ²}·Σ‖∇v_k‖) · θ_g⁻² (split on the larger harmonic: w_k ≤ 2^αmax(w_{k₁}, w_{k₂}); no L⁴ needed) | 53.3 |
| E×T → Y_E | 4(‖(w‖v‖_∞)‖_{ℓ²}√(2K_E)/Λ_P + π^{-½}√(2K_E)a₁/Λ_P) · (θ_gθ_T)⁻¹ | 85.5 |
| T×T → Y_E | 2(2K_E)^απ^{-½}√(2K_E)/Λ_P² · θ_T⁻² | 40.9 |
| core×T → Y_E | 2(2K_E)^α(C_u^J/Λ_P + C_∇/(√2Λ_P²)) · θ_T⁻¹ | 41.8 |
| E → interface sup (design I only) | 2κ_R²c_∞ · θ_g⁻¹ | 1.28e5 (0 in design II) |

In the JSON the Y_E rows are added to Lip_S. That is conservative: only A_g reads Y_E, but the script multiplies Lip_S by A_SS, which is ≥ θ_gΓ_E. Even so they add ≤ 10% to Lip_S. **The binding Z₂ stays the 64 bridge/b-wall row × A_SS.** The GS/joint chain now makes A_SS = θ_gβ_g^JA_core the largest block (7.4e4 at θ_g = 3.16). That is the analogue of 64's A_TS observation.

## 7. NK rerun (`z0z2_inputs_a4.json`)

**Changes vs 64's JSON:**
- The placeholders z_cg, z_gc, z_gg, c_tg, c_gt and A_g are removed, and §2–§4 are entered as expressions.
- New parameters: θ_g, Γ_E, β_gc, β_gt, ℓ_cg, κ_Q^B, κ_ct^B, ‖T‖ℓ_tg, S_g, ρ, μ_gt, the S_g paths, the design switches `joint` and `E_collar_free`, z_eI, c_∞, z_ge, and the ten Lip values.
- K_T = 290. c_E = 1 (PROVED, 58). use_supGP = 0 (D1-e decided).
- A_SS/A_ST/A_TS/A_TT include the GS/joint chains.

Strict run: INCOMPLETE (every new per-unit value is IND or OPEN). `--indicative` (θ_g = 3.16): **FAIL, Z₀ = 74 (row g)** under the joint design with the plug-ins.

θ_g scan (`z0z2_a4_scan.log`; θ_T, σ_b, θ_g optimised):

| case | Z₀ [rows c / t / g] | verdict |
|---|---|---|
| A1 joint, 64 plug-ins (κ_Q^B = 10³, κ_ct^B = 2, Λ_P = 4) | 71.6 [63 / 70 / 72] | FAIL (ρ = 0.75, d = 4.1) |
| A0 GS, same | 12.6 [9.7 / 8.6 / 12.6] | FAIL |
| B1 joint, κ_Q^B = 4, Λ_P = 10 | 6.4 | FAIL (κ_ct^B = 2) |
| C1 joint, Λ_P = 10, κ_Q^B = 4, κ_ct^B = 0.1, ‖E^p‖ = 0.01 | 1.22 [1.22 / 1.19 / 0.93] | FAIL |
| C0 GS, same | 1.38 | FAIL (direct ‖T‖ℓ_tg) |
| D1 = C1 + ‖S‖ = 0.3 | 1.03 [0.71 / 0.98 / 1.03] | FAIL, marginal |
| E1 = D1 + z_ge = 0 | **0.98**, target **4.6e-17** | FAIL at any usable residual |
| F1 = D1 at Λ_P = 6.03 | 1.46 | FAIL |
| G1 = D1 with κ_Q^B = 30 | 1.60 | FAIL |
| H1 = D1, design I | 1.2e3 (row e) | FAIL |

**Reading.** The time-tail rows are now fully specified, and they are **the binding Z₀ rows**. That replaces 64's 0.88 (row c, plug-in placeholders). Even the most favourable ingredient set leaves no NK margin. The requirements, in order:
1. **Λ_P ≳ 10 globally** (ρ_TE, S_g), i.e. the weighted level-2 identity of D1-b (61 C61-1 is now on the time-tail path as well);
2. **κ_ct^B ≲ 0.1** (the t→c→g→t loop);
3. **‖S‖ ≲ 0.3 and ‖E^p‖ ≲ 0.01** (window);
4. **κ_Q^B ≲ 10** or a direct κ_cg ≲ 0.1;
5. **z_ge** derived and ≲ 0.01.

Missing any one of these keeps Z₀ ≥ 1.

## 8. Self-referee (adversarial)
- **R1. Lemma 69-G's hypotheses.** It needs (i) J to satisfy no-slip at r = 1 exactly, (ii) a hard angular band limit M_e at r = R₁, and (iii) 15 §2.1's e and d½ slots with ρ ≥ 1. If 34's basis enforces no-slip only weakly, the wall boundary term returns. It has the same form, with M_e(r = 1), and is bounded the same way. W_min = √2 on r = 100 is very conservative (W there is ≫ 1), so the second term is an overestimate. **Survives.**
- **R2. Lemma 69-T and H at k = 0.** H(0) = 0, so it is a contraction, not an isometry, and every bound used only |⟨a, Hb⟩| ≤ ‖a‖‖b‖. Crossing near k = 0 does not matter, because no commutation of H with transport is used; this also shows 59 R2's "no crossing" is needed only for the *level-0 E skewness bookkeeping*, not for the bounds. The HΔu pairing carries the same D1-b pressure term as T's Re estimate. **Label: PROVED given D1-b.**
- **R3. Is ‖S_g‖ > 1 at Λ_P = 4 real, or an artefact?** It is a bound: Lemma 69-T still passes through X = ‖T‖‖f‖ = 46.4‖f‖, which ignores the damping of the band harmonics in X itself. A band-weighted T estimate (pair with |k|^β-weighted Hilbert terms) might gain ×3–10. That is not attempted. The honest statement: **with the PROVED tools, Λ_P ≥ ~9 is needed.**
- **R4. The κ_Q^B plug-in dominates.** Yes. At 10³ (64's κ_Q) every design fails by ×10–70. The claim "the composites must be computed" rests on §2.7's scale argument (a pure-L² loop of 4e-3 against a norm-product loop of 33). That argument is INDICATIVE. κ_Q^B could genuinely be large, in which case the energy route needs the band core measured in an L²/energy slot as well. **Flag for D1-c/63 A1.**
- **R5. ρ ≤ 1.01 weights.** E feeds only |k|^α-weighted rows. Any ρ^{|k|} > 1 slot fed by E at all |k| ≥ K_E (design I interface/exterior) diverges, and design II avoids this. On the band, X_S's ρ^{|k|} ≥ 1 only helps κ₀^B and κ_∇^B, but it multiplies κ_Q^B by up to ρ^{K_E} ≤ 18. That factor is inside κ_Q^B's definition. **59 R7's "×30 at the worst row" applies to κ_Q^B, not to the E entries.**
- **R6. Lip_S placement of the Y_E rows.** Conservative, by A_SS/(θ_gΓ_E) (≈ 10⁴). It does not bind, because the bridge row is larger. If the bridge row is removed (tail-free collar, 64), Lip_{Y_E} × A_SS could bind. The blockwise form (63 §1.4, only A_g reads Y_E) must then be implemented in the assembler.
- **R7. Sups.** G = G_W = 10–12 overstates sup|∇U| (60: G_A ≈ 7–8), and G_osc = 2 is a guess between 60's wall value 0.69 and 59's G/2. The pessimistic G_osc = 6 rows are ×2–3 worse in β and ×5–8 in S_g. **Every value is INDICATIVE; the formulas are the deliverable.**
- **R8. Joint block existence.** ρ_TE < 1 bounds the Schur complement in the g-norm, and B's four blocks follow by standard block-inverse algebra. B is an infinite-dimensional exact inverse, just as L_gg⁻¹ was. It is never applied numerically, only bounded, and that is legitimate for Z₀ and Z₂ as in 59.
- **R9. What is not done.** g←e (IFACE-REG / 54 N1); the D1-b m ≠ 0 trace bound (on which K_E, Γ_E and Lemma 69-T all rest); computing κ_cg, κ_ct^B and κ_Q^{BB} (certinv); interval versions of every float.

## 9. Ledger lines proposed (for 02; NOT applied)
- **BLOCKER 4 (time-tail coupling): DERIVED (69).** Entries c←g, g←c, g←t, t←g, g←g (0 defect + Schur S_g), e←g (design I/II) and the nine Lip rows. Formulas PROVED given D1-b; values INDICATIVE. g←e is NOT derived (= 54 N1 / IFACE-REG).
- **New PROVED:**
  - Lemma 69-G: κ_∇^B ≤ 8.52/√(K−25) + √(πM_e)/(K−25) = 0.66, replacing 59's C_∇-type 85;
  - Lemma 69-T: kΩ-aware band outputs of T;
  - Γ_E in the g-norm;
  - c_∞ with α > ¼;
  - the m = 0 level-2 pressure pairing ≡ 0 (C59-1 reduced to m ≠ 0);
  - the E→interface cutoff constant (0.0625, 0.00323), shown unnecessary given 58.
- **Design:** E must be kept off [98, 100] (R_E = 98, design II). Use the joint (T⊕E) exact block plus core Gauss–Seidel; block-Jacobi is excluded.
- **NK (plug-in):** FAIL. The time-tail rows bind. Closing needs global Λ_P ≳ 10 (D1-b weighted identity), κ_ct^B ≲ 0.1, κ_Q^B ≲ 10 (or κ_cg ≲ 0.1), ‖S‖ ≲ 0.3, ‖E^p‖ ≲ 0.01 and z_ge ≲ 0.01. D1-c gains the band composites κ_cg, κ_ct^B and κ_Q^{BB}.
