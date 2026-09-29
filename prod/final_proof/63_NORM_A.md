# 63 — Assembly of the certified ‖A‖ on the ENERGY route (Option E, 47)

2026-09-28. This file is bookkeeping and definitions. It needs no x̄. **02_LEAF_LEDGER.md was not edited**, and neither was any other proof file.
**Amended by 82 (2026-09-28):** block-table rows A6′ and A13 and §3.1's E-ii sentence now carry the E(ii) replacement terms derived in 82 §1 (REFEREE 71–73 gap). Nothing else changed.
Inputs: 02 (v8, v10–v15), 01, 12, 15 §3, 18 §2 and §5, 19, 20, 22, 23, 24, 30 (§5–§7, esp. §6.2), 31, 36, 38, 39, 41, 43, 45, 47 (with the RC-28 box), 48, REFEREE_LOG.
New script: `scripts/Aw_Bw.py`. The `consts` and `crude` modes run now (float, under 1 s). The `aw`, `bw` and `band` modes are a skeleton with hook functions; they need the orbit and the band certinv factors (§4).
Parameters: ν = 2/65, Ω ∈ [0.42, 0.52] (worst case 0.42), α = ¾, θ* = 0.0893, L₀ = 299.667, L₁ = 286.963, κ_R = 142.48.
Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN, as in 15/37/42/47.

---

## 0. Verdict

| # | item | result | status |
|---|---|---|---|
| 1 | Composition rule (§1) | X = scaled max of seminorms and Y = scaled sum of rows, so **‖A‖ = max_{i,j}(s_i/t_j)‖A_ij‖, with equality**. A_ij must be the *composed* block, which includes the gluing chain −L_tt⁻¹L_tcC (RC-28 C8). Within a block, harmonic-diagonal operators give sup_k; k-coupled ones give weighted column sums (ℓ¹) or row sums (ℓ^∞); ℓ²_k → ℓ¹_k costs √(#k). The sharper closing uses **Z₂ ≤ max_i s_i Σ_j‖A_ij‖Lip_j** and **Y₀ = ‖AF(x̄)‖** evaluated blockwise, not ‖A‖·Lip and ‖A‖·‖F‖ | PROVED |
| 2 | Block list (§2) | 14 blocks (A0–A13), each with definition, source, value, status and input | table |
| 3 | 𝔄_w, 𝔅_w (§3) | Precise definitions for the energy route. Three results: (a) **only the band K_GP − K_x̄ ≤ \|k\| < K_GP matters**, because x̄ is a trigonometric polynomial of degree K_x̄ in t; (b) the layer part of a core field is defined intrinsically by its **wall trace**; (c) under E the tail flux enters as L² data, which gives the crude bound 𝔄_w ≤ 8.0e-3·κ_band at K_GP = 287. That factor was **~23 in the sup route (30 §6.2)**. The price: **𝔅_w needs a level-3 tail** (a Wiener trace of ω_t in θ), or an L² variant. Both crude bounds are **too weak to close** (Z_ct ≈ 8.8, and Z_tc ≈ 8e-3·κ_band·Γ_t), so the sharp computations of §4 decide | definitions PROVED; the crude factors C-R-able; values OPEN |
| 4 | Procedure and script (§4) | 𝔄_w is a *dual* computation on the band harmonics; it reuses certinv's transposed solves. 𝔅_w is a wall-trace equivalence constant on J. `scripts/Aw_Bw.py` | skeleton; `consts`/`crude` run |
| 5 | **Inconsistency found in 43 / v12** | 43's "non-wall ‖A‖ ≈ 1.56e3, target 4.1e-10" **omits the exterior flux block 3.88e3** (12/22). 24 counted it ("exceeds the core figure 3.88e3"), and 39 did not need to (E was 4.68e3 then). The correct non-wall figures are **‖A‖ ≥ 3.88e3 and target ≤ 8.7e-11**. The script reproduces 43's 4.06e-10 only when E = 1.56e3 | arithmetic PROVED |
| 6 | **Current best estimate** (§5) | **Variant E-i** (energy spatial tail + sup-GP time tail + wall layer loop): ‖A‖ = **3.88e3** is the known max block (**binding: exterior flux class, A8**). The product L₀E² + L₁BE is dominated by the **wall b-row, m slot (A6, 7.6e4)** via σ*. Target **5.5e-12**. **Variant E-ii** (GP-E time tail): the D-interior wall and time-tail sup blocks leave A, so ‖A‖ ≥ 3.88e3 and the target is ≤ 1.1e-10 **before** the core b-slot is known. **Neither is a certified upper bound.** A0, A1, A2, A10 and A11 are OPEN and may exceed 3.88e3 | INDICATIVE |
| 7 | Deciding numbers | κ_band and the core per-harmonic κ_Q (A1); the border Schur (A0; B3 σ_min 1.84e-7); **𝔅_w ≲ 0.45 at ‖τ‖_A = 11.2, or ≲ 2 at ‖τ‖_A = 2.5** (for Z_ct ≤ 0.2, §3.4); λ_tc; tightening Lemma C (A8 would drop 3.88e3 → ≈ 4e2 at the float value) | OPEN |

**Bottom line.** On the energy route, ‖A‖ is **max over (output seminorm, input row) of the composed blocks**. Of the blocks known today, the binding one is the **exterior flux class, 3.88e3**. It is not a wall or core block, and it is 24× loose through Lemma C. The residual target is set by the **wall b-row m slot** under E-i, or by the still-OPEN **core b-slot** under E-ii. The honest target stays at the working value 1e-12. The certified ‖A‖ cannot be stated until A0–A2 are computed on the rdeal orbit.

---

## 1. Norms and the exact composition rule

### 1.1 The product spaces (energy route, 47 §1, 18 §2)
**X_E.** ‖x‖ = max_i s_i‖x_i‖_i. The components i are:
- **S-slots on the core span J** (|k| < K_c): a₀, e₀, e, d½, b, n_v, p̂. The b slot carries s_b = σ_b (24 §3); e carries the internal θ_H.
- **S-slots on the collar/interface** [98, 100].
- **S-slots on the exterior** r > 100 (12's N(u_k), 07 at k = 0).
- **S-slots on the sup time tail** |k| ≥ K_GP in D (variant E-i only).
- **T:** s_T = θ_T, ‖u_t‖_T = (Σ_{|k|<K_c}‖Δu_{t,k}‖²_{L²(D)})^{1/2}.
- **Border** (D, Ω, Re): weight 1.

Here K_c = K_GP under E-i and K_c = K_E under E-ii.

**Y_E.** ‖y‖ = Σ_j t_j‖y_j‖_j. The rows j are:
- **Y_T** (t = θ_Y): the velocity-form D-interior residual for |k| < K_c, in ℓ²_kL²(D). Under E this is *all* D-interior data at |k| < K_c. The Galerkin rows of the core are Q = I − P_T applied to it: the test functions are −Δv_i, v_i ∈ J, and ‖row‖ ≤ ‖f‖_{L²}.
- the collar/interface rows (T-row, n_v, P̃ on A = [98, 99]);
- the exterior rows (Y_ext: flux S + θ_H·H, Ω-class m, pointwise f);
- the time-tail rows (Y1 G/m/f slots, |k| ≥ K_GP, E-i);
- the 3 border rows (drag, phase, Re).

### 1.2 Lemma M (max-out / sum-in) [PROVED]
Let A = (A_ij) be the block operator Y_E → X_E. Then

  **‖A‖ = max_{i,j} (s_i/t_j)·‖A_ij‖_{Y_j→X_i}.**

*Proof.* ‖Ay‖ = max_i s_i‖Σ_jA_ijy_j‖ ≤ max_i Σ_j (s_i/t_j)‖A_ij‖·t_j‖y_j‖ ≤ max_{i,j}(s_i/t_j)‖A_ij‖·‖y‖. For equality, put y on the single block j attaining the max. ∎

**What A_ij must contain.** A_ij is the composed map from input row j to output slot i. Under 47 §5, A = C + T(I − LC) with C = J(QLJ)⁻¹Q and T = L_tt⁻¹P_T, so
- **A_{T,j} = θ_T·L_tt⁻¹(P_T,j − L_tcC_{·,j})** (RC-28 C8);
- **A_{S,j} = C_{S,j}**;
- block-diagonal pieces (exterior, time tail) enter as themselves.

15 S8's caveat ("chained blocks can multiply") is therefore handled by *definition*, not by an inequality.

### 1.3 Inside a block: the harmonic direction [PROVED]
Each slot is a weighted sequence space in k: ℓ¹_{w} (e.g. e = Σρ^{|k|}|k|(…)), ℓ^∞ (d½ as a sup over k), or ℓ² (T, Y_T).
- **Harmonic-diagonal A_ij**, same space in and out: ‖A_ij‖ = sup_k ‖A_ij,k‖, with the weight ratio w_k^out/w_k^in inside.
- **k-coupled A_ij** (a coarse/deflation correction, the coupled low-k core, a DtN with x̄ coupling):
  - ℓ¹_w → ℓ¹_w: sup_{k′}Σ_k (w_k/w_{k′})‖A_{kk′}‖ (weighted **column** sums);
  - ℓ^∞ → ℓ^∞: row sums;
  - ℓ² → ℓ²: ≤ (max col sum · max row sum)^{1/2} (Schur test).
- **ℓ²_k → ℓ¹_w** (the Y_T data into core S-slots): ≤ (Σ_{|k|<K_c} w_k²/w̃_k²)^{1/2}·sup_k‖·‖. With the |k| factor carried by the block, this is **√(2K_c − 1) = 23.9 at K_c = 287**, or 14.1 at K_E = 100 (47 §4.1). This factor is part of κ_Q (A1).
- **ℓ¹_w → ℓ²** (sup-type data into T): ≤ sup_k‖·‖ (w ≥ 1).

### 1.4 The closing quantities [PROVED]
The scalar route of 15/18/24 is Y₀ ≤ ‖A‖‖F(x̄)‖ and Z₂ = ‖A‖·Lip. It overcounts, because the largest block multiplies every row's Lip. The sharp form under the same norms:
- **Y₀ = ‖AF(x̄)‖ ≤ max_i s_iΣ_j‖A_ij‖·‖F_j(x̄)‖_j** (blockwise; each F_j(x̄) is certified separately);
- **Z₂ ≤ max_i s_iΣ_j‖A_ij‖·Lip_j**, where Lip_j := sup‖D²F_j[h,h′]‖_j over ‖h‖, ‖h′‖ ≤ 1 in scaled X_E. Then Lip = Σ_jt_jLip_j recovers the scalar form.
- Closing (exact-quadratic, 15 §6): 2Z₂Y₀ < (1 − Z₀)².

The σ_b algebra of 24 §3 is the special case with two slots:
- ‖A‖ = max(E, σB) and Lip = L₀ + L₁/σ;
- σ* = E/B gives the product **L₀E² + L₁BE** and the target 1/(2(L₀E² + L₁BE)).

§5 uses it for comparability with 24/31/39/43. The blockwise form is the one to certify.

---

## 2. The blocks of A (energy route)

"Output ← input" names the slot pair. "Input" lists what the block needs: **orbit** (the rdeal x̄), **certinv** (structured certinv of 38 on the rdeal SE blocks), **arb** (an interval run of an existing float script), **none**.

| id | block (output ← input) | definition | provided by | current value | status | needs |
|---|---|---|---|---|---|---|
| **A0** | border (D, Ω, Re) ← 3 border rows, and its coupling to field slots | 3×3 Schur complement S_b = C_b − V·A_c·U of the bordered core (spec_core_se.PcHarmSE); blocks S_b⁻¹, A_cU S_b⁻¹, S_b⁻¹VA_c | 01 §N5.0, 36 §1, ledger B3 | **unknown.** B3: σ_min ≈ 1.84e-7 was measured on an old state; if it persists, S_b⁻¹ ~ 5e6 dominates everything | **OPEN** (B3, Landau conditioning, List II #12) | orbit, certinv (3 extra columns) |
| **A1** | core S-slots ← Y_T, per harmonic, k_c ≤ \|k\| < K_c | κ_{Q,k} := ‖C_k‖_{L²(D)→X_S,k} with C_k = J(QL_kJ)⁻¹Q. Bound: κ_{Q,k} ≤ Φ_k·α_k/(1 − δ_k)·Q_k, where α_k, δ_k come from certinv (weighted coefficient norm), Φ_k = ‖coefficients → X_S‖ (Lebesgue/derivative constants of the SE basis) and Q_k = max_i‖−Δv_i‖_{L²}/w_i. Enters ‖A‖ as √(2K_c − 1)·sup_kκ_{Q,k}/θ_Y (§1.3) | 38, 47 §3 item 3 (κ_Q), D1-c | **unknown.** The only datum, 38 selftest spec k = 1 at N24, ‖L⁻¹‖_w = 4.35e5 in a random coefficient weight, is not comparable. The b-slot part carries an inverse-inequality factor ~Λ_P²/ν (§6 R3) | **OPEN** | orbit, certinv (structured), Φ/Q script |
| **A2** | core S-slots ← Y_T, coupled low k (\|k\| ≤ 3) | A_low := the certified approximate inverse of the **k-coupled** block-tridiagonal Jacobian on \|k\| ≤ 3 (36: the principal subsystem \|k\| ≥ 4 contracts, ρ 0.2–0.48). Norm by the weighted column sums of §1.3. **It must NOT be bounded through the DEF polynomial** A_p = Σ_{i<p}E^iM⁻¹: ‖E^i‖_X reaches 1e3–2e5 (48 §1), so that route gives ‖A_low‖ ~ p·1e5·‖M⁻¹‖ | 36, 48, 38 (block_tridiag) | unknown | **OPEN** (D2; 7 × n_k ~ 5e6 unknowns is beyond the 71 GB cap for dense) | orbit, certinv on the coupled block |
| **A3** | T ← Y_T | θ_T/θ_Y·‖L_tt⁻¹‖·(1 + λ_tc), where ‖L_tt⁻¹‖ ≤ 1/(ν(1 − q₂)) = **46.4** at q₂ = 0.3 and λ_tc := ‖L_tcC‖_{ℓ²L²→ℓ²L²} | 47 §2 and §5 | 46.4(1 + λ_tc)·θ_T/θ_Y | coercivity PROVED in the model; **wall and r = 100 boundary terms OPEN** (D1-b, RC-28 C1); q₂ INDICATIVE (C2: G_full, ×1.5); λ_tc OPEN | orbit (G_full per element), certinv (λ_tc band) |
| **A4** | T ← S-rows (collar/interface data that reach the core) | −θ_T·L_tt⁻¹L_tcC_{·,S}; ≤ θ_T·λ_tc^S/(ν(1 − q₂)) | 47 §5 (C8) | unknown | OPEN | certinv |
| **A5** | time-tail S-slots ← time-tail rows, \|k\| ≥ K_GP (E-i only) | GP inverse L₁⁻¹ (19 §3) ⊕ the interior model entries: ‖L₁⁻¹‖^ϖ ≤ max(D_pt, D_fl, 1.05Γ_col)/(1 − q̂) (24 §1.5); e-block (43, velocity route with the CZ floor), d½ interior, b interior | 19, 24, 31, 41, 43 | e-block **1.56e3** (at \|k\| ≥ K_GP the crossover k ≈ 1e3–2e3 is in range, so the k → ∞ floor 1.49e3 binds); d½ interior 32; b interior **B = 1.12e3** (Ω = 0.45; not rescaled to 0.42) | formulas PROVED; numbers INDICATIVE; K_GP depends on G_W (45: 287 needs G_W ≲ 3.8) | orbit (G_W, C₀, C_osc), arb (P1 tail table) |
| **A6** | tail wall layer 𝓛(I − 𝒯)⁻¹𝔰 (E-i only) → d½, b | 30 §6.1 A_t; bounds of 39 Theorem S at θ* = 0.0893 | 30 §7, 39 | d½ ≤ **501 (G) / 2142 (m) / 65 (f)**; b row **1.81e4 (G) / 7.6e4 (m)**; ¾ of the m-slot b is the Piola shell, crude E^m_α = 19.5 | INDICATIVE (float); k-uniformity OPEN beyond 3000; arb OPEN (the "50" run) | arb |
| **A6′** | energy time tail GP-E (E-ii only), attached block-Gauss–Seidel to 75's Schur-glued D (82 §1): A_EE = L_EE⁻¹; A_{E←S} = −L_EE⁻¹L_Ec(A_D)_{c,·} − L_EE⁻¹L_Et(A_D)_{t,·}; A_{S←E} = A_{T←E} = 0 | graph norm ‖x_E‖ := θ_E‖L_EEx_E‖_{Y_E} (so ‖A_EE‖ = θ_E); **A_{E←S} ≤ θ_E(f_c a_SS + f_t g λ_tc), A_{E←T} ≤ θ_E(f_c κ_ct g + f_t g)** (82 §1.3) | 59 §2–§4, 75, 82 | L_EE⁻¹ exact (59); θ_E* ≈ 1e3–4e3 at f_c ≤ 1e-3 (`a13_eii.py`) | **INDICATIVE**; D1-b pressure term OPEN (inherited); f_c OPEN | orbit (C₀, G_tot), certinv (κ_∇, κ₀) |
| **A7** | collar e-Hölder and e-sup ← collar data | velocity-level path lemma (31 §2.2) with 𝓜¹ | 31, 41, 43 | E_H = **1.36e3** (k = 26), ≤ **2.28e3** (k = 100); the e-block above folds it in | INDICATIVE; arb OPEN (the "51" run) | arb |
| **A8** | exterior k ≠ 0: N(u_k) ← (flux S, Ω-class m) | 12 §5–§6: max(C_flux, sup μ̄_k); C_flux = c_M·266.5 + 6·2πc₀_M/ν | 12, 22, 23 | **3.88e3** (C_flux, k-uniform); μ̄ ≤ **2.27e3** (Ω ∈ [0.42, 0.52]) | formula PROVED; μ̄ C-R (23); c_M 13.60 / c₀_M 0.21 C-R pending P2/P3; **Lemma C (266.5) is PROVED but 24× loose (float ≈ 11)** | arb (P2, P3); x̄-free |
| **A9** | exterior k = 0: sup W\|v₀\| ← sup W²\|F₀\| | 07 whole-plane convolution | 07 §8–§9 | **2.49e3** | **PROVED / C-R**; the exterior Dirichlet/interface correction (EXT-BDRY) is MISSING | x̄-free |
| **A10** | far wake / annulus 100 < r < 200 / DtN (k = 0 wake-corrected, odd-k flux) | A-far (03, AGP, AR4); ANNULUS; DtN-k0; DtN-odd | ledger | A-far C-R (R₀ ≥ 200); **the rest unknown** | MISSING (ledger: highest risk) | orbit |
| **A11** | interface/transmission (design H): P̃, T-row, n_v blocks | 18 §5 (a)–(d): the ϖ-local Schauder constant, n_v at k = 0, the T_k k-gain, and C_P, c_M0, 08 in arb | 18 | the C_P chain 132·19.5 ≈ **2.6e3** (INDICATIVE, 18 §1); the others unknown | **OPEN** (the four named constants) | arb; (a) needs orbit |
| **A12** | exterior time tail (TAIL-EXT) and the exterior-side collar | 19 §2 (c_Γ ≈ 4e-3, datum Ξ), 12 R TAIL-EXT | 12, 19 | unknown | OPEN (x̄-free in structure) | none / arb |
| **A13** | wall class 𝔄_w, 𝔅_w (Z₀ entries Z_tc, Z_ct; **not** ‖A‖ blocks) — **E-i only**. Under **E-ii** replaced by the core↔GP-E band terms of **82 §1** (Z₀ entries, not ‖A‖ blocks): z_{c←E} = [e_c(1+κ_ctgβ) + κ_ctg e_t]/θ_E; z_{t←E} = (θ_T/θ_E)g(βe_c + e_t); z_{E←c} = θ_Eε[f_c(1+κ_ctgβ) + f_tgβ]; z_{E←t} = 0; **loop z_{E←E} = f_c[e_c(1+κ_ctgβ) + κ_ctg e_t] + f_t g(βe_c + e_t)** | §3 (E-i); 82 §1 (E-ii) | 30 §6.2, this file, 59 §4, 82 | E-i: unknown; crude 𝔄_w ≤ 8.0e-3·κ_band; crude 𝔅_w^J ≈ 20 (too weak, §3.4). E-ii: e_t = 0.16–0.31, e_c = (0.019–0.037)κ′_c (59); **T↔E loop g·τ_T·e_t = 0.03–0.09 (kΩ route) / 0.05–0.22 (element-local Λ) / ≥ 0.96 (global Λ_P = 6.025: FAILS)**; target loss ≤ 7% for f_c ≤ 1e-4, ×4.5 at f_c = 1e-2, no window at f_c ≥ 0.1 | E-i: values OPEN. E-ii: algebra PROVED (82 §1.2); numbers INDICATIVE; **f_c = ‖L_Ec‖_{X_S→Y_E} (the 𝔅_w analogue) and τ_T OPEN** | orbit, certinv (band: κ_∇, κ₀, κ′_c) |

**Blocks that are NOT in A** (they go to Z₀, as decided in 20 §1 and 47 §5):
- the wall and collar commutators of the parametrices;
- 30 §6.1's second-order drift term (40/45);
- κ_ct = ‖CL_ct‖;
- S = L_tt⁻¹L_tcCL_ct;
- the core–time-tail couplings Z_tc, Z_ct.

---

## 3. The wall-class numbers 𝔄_w and 𝔅_w (energy route)

### 3.1 Setting and the band lemma [PROVED]
The split is A_c (|k| < K_GP: core J ⊕ energy tail T) ⊕ A_t (|k| ≥ K_GP: the sup-GP time tail with the Neumann-summed wall-layer loop, 30 §6.1). This is variant E-i. Under E-ii there is no Bessel layer loop in D, and 𝔄_w, 𝔅_w are replaced by the time-direction core↔GP-E band terms of 47 §6 / 59 §4, now derived in the 75 Schur gluing in **82 §1** (e_c, e_t ↔ 𝔄_w; f_c ↔ 𝔅_w; see the A13 row).

x̄ is a trigonometric polynomial of degree K_x̄ in t: 47 §6 uses K_x̄ = 25, and the orbit files have K = 8 now, with 22–29 planned. So the drift B_w = ∇·(U·) near the wall shifts harmonics by |j| ≤ K_x̄.

**Band lemma.** A tail layer at |k′| ≥ K_GP feeds only core rows k with K_GP − K_x̄ ≤ |k| < K_GP. Conversely, a core field at |k′| < K_GP − K_x̄ feeds no tail row.

**Proof.** k = k′ + j with |j| ≤ K_x̄. ∎

**Consequences:**
1. 𝔄_w and 𝔅_w are sups over the **band** 𝒦 := {K_GP − K_x̄ ≤ |k| < K_GP}, which is 2K_x̄ harmonics, or K_x̄ up to conjugation.
2. The ρ^{|j|} weights of 30 §6.2 are no longer needed for smallness. The source factor 1/(|k′|Ω) is at most 1/((K_GP − K_x̄)Ω), which is **9.1e-3** at K_GP = 287, K_x̄ = 25, Ω = 0.42. 30's remark that the block "is not small by k_w" is superseded.

### 3.2 𝔄_w: the core inverse on the tail-layer flux class
**Tail-layer flux class.** From 30 §1 and W5, a unit tail layer at |k′| ≥ K_GP generates the flux F = Uω_L. Its modes obey |F̂_{k,n}(y)| ≤ Σ_{p=1}^{3}φ^{(p)}_{k,n}y^pe^{−by}, with b := b′_{K_GP} = (√2/3)s_{K_GP}. The three terms are:
- p = 1: τy·ω_L;
- p = 2: the u_r part |m|τy²/2, and ½c2y²;
- p = 3: |m|c2y³/6.

Define

  ‖F‖_{𝔉} := Σ_{k∈𝒦}Σ_n ρ^{|k|} Σ_p (μ_p/μ_1)φ^{(p)}_{k,n},  μ_p := (2π∫_0^{99}y^{2p}e^{−2by}(1+y)dy)^{1/2}.

The velocity-form datum is F^⊥ = (−F₂, F₁) (curl F^⊥ = ∇·F, 43 §1). Since ‖F_k^⊥‖_{L²(D)} ≤ μ_1·Σ_{n,p}(μ_p/μ_1)φ^{(p)}_{k,n}, we get **‖F^⊥‖_{ℓ²L²} ≤ μ_1‖F‖_𝔉**.

**Definition.**

  **𝔄_w := sup{‖A_c F^⊥‖_{X_E} : ‖F‖_𝔉 ≤ 1},**

where A_c = C + T(I − LC) is restricted to band data. Split it as 𝔄_w = max(𝔄_w^S, 𝔄_w^T), with
- 𝔄_w^S := sup‖CF^⊥‖_{X_S};
- 𝔄_w^T := θ_T·sup‖L_tt⁻¹(P_T − L_tcC)F^⊥‖_T.

**Crude bound [PROVED given A1, A3].**

  𝔄_w ≤ μ_1·max(κ_band, θ_T(1 + λ_tc)/(ν(1 − q₂))),  κ_band := sup_{k∈𝒦}κ_{Q,k}.

μ_1 = **8.0e-3** (K_GP = 287), 1.8e-2 (K = 100), 4.0e-3 (K = 728) (`Aw_Bw.py consts`). The layer is thin (ℓ ≈ 0.016), so its L² mass is tiny.

**Contrast with 30.** In the sup route, the same data measured in Y cost [W²F]_α ~ ℓ^{−α}·sup, i.e. **≈ 23‖τ‖** at K = 287, and 30 concluded "𝔄_w must be computed, not bounded through ‖A_c‖_Y". Under E the L² route is available and gains ×~3e3. The **sharp** 𝔄_w (§4.1) is still the dual computation, because κ_band itself may be large (A1, §6 R3).

**Entry [30 §6.2 (1), restated].**

  **Z_tc ≤ 𝔄_w·(‖τ‖_A + (c_r/s)‖∂_θτ‖_A + …)·|K_GP|^{−1/2}·(1 − q)⁻¹·Γ_t.**

Here the 𝔖 weight |k′|^{1/2} gives the K_GP^{−1/2}, and Γ_t is the tail wall trace ratio (39 d½ wall block per unit tail datum). With the envelope class, 30's factor 0.7805·ℓ/√6 is absorbed into μ_p.

### 3.3 𝔅_w: the layer part of the core wall field
**Definition of the layer part (new, intrinsic).** For a core field ω_c (J ⊕ T) at harmonic k′ ∈ 𝒦, set

  ω_{L,k′} := Σ_{n′} ω̂_{c;k′,n′}(1)·g_{k′,n′}(r),  g_{k′,n′} = K_{|n′|}(κ₀r)/K_{|n′|}(κ₀),

i.e. the Bessel layer carrying the core's **wall vorticity trace**. The remainder ω_c − ω_L vanishes at r = 1, so its drift flux is O(y²)|∇ω_c| near the wall. It enters as the standard interior coupling (20 §3.5 / 14 R8), as 30 §6.2 (2) prescribes for the "non-layer near-wall field".

Since |g_{k′,n′}(r)| ≤ e^{−b′y} and ≤ r^{−|n′|} (30 W2, 21 §3.4), 30's weighted sup reduces **exactly** to the trace:

  **𝔅_w := sup_{‖x‖_{X_E}≤1} Σ_{k′∈𝒦}Σ_{n′}ρ^{|k′|}|k′|^{1/2}|ω̂_{c;k′,n′}(1)|**

This is the Wiener norm in the physical angle θ of the band part of the wall vorticity, per unit X_E. It is a norm-equivalence constant on a finite-dimensional space for J, and a trace constant for T.

**Parts:**
- **J part.** d½ controls |k′|^{1/2}sup_θ|ω(1,θ)| ≤ d½/√2, since W(1,θ)² = 2(2 − cos θ) ≥ 2. A band-limited J (|n′| ≤ M_e) then gives the crude bound **𝔅_w^J ≤ √(2M_e+1)/√2** [PROVED], which is **19.8 at M_e = 390**. It uses Cauchy–Schwarz in n′ and ignores the smoothness of core fields. The sharp value is the computation of §4.2.
- **T part.** At level 2 (47), ω_t ∈ H¹(D), so its trace is in H^{1/2}(S¹), and the Wiener norm in θ needs H^{1/2+ε}. **𝔅_w^T is unbounded at level 2, by a log.** Two exits:
  - (i) a level-3 tail (47 §6 (i), already required under E-i for the GP b-row): **𝔅_w^T ≤ c_tr·√(Σ_{n′}(1+|n′|)^{−1−2ε})·‖ω_t‖_{H^{1+ε+½}}**, with c_tr an H³ trace constant (OPEN);
  - (ii) an L² variant of Prop A (30 §2). Replace the sup_y input by ‖F̂‖_{L²(y)}; the trace term uses ‖𝒢_k‖_{L²} = O((νs)^{−1}) in place of ‖∇G_λ‖₁. This is formula-level, and the constant is OPEN.

**Entry [30 §6.2 (2), restated with the band].**

  **Z_ct ≤ c*·‖τ‖_A/((K_GP − K_x̄)Ω)·𝔅_w,**

with c* = sup c(s, s′) = 4.357 (30 §3; INDICATIVE, arb-certifiable), plus the ∂_θτ and C₂ corrections of 30 §4.

### 3.4 Closing requirement (INDICATIVE)
At ‖τ‖_A = 11.22 (N96, still contaminated by the wall mode; FreeFEM suggests smaller), K_GP = 287, K_x̄ = 25 and Ω = 0.42, the Z_ct coefficient is 4.357·11.22·9.1e-3 = **0.445 per unit 𝔅_w**.
- The crude 𝔅_w^J = 19.8 gives Z_ct ≈ 8.8, which **fails**.
- Z_ct ≤ 0.2 needs **𝔅_w ≲ 0.45** (or ≲ 2 at ‖τ‖_A = 2.5).

For a single smooth mode, 𝔅_w ≈ 1/√2. So closure depends on the core's wall traces being Wiener-concentrated in n′, which is plausible for x̄-adapted J (street phase, 35) but unproved. **𝔅_w is a deciding number of variant E-i.**

For 𝔄_w, the crude level gives Z_tc ≈ μ_1‖τ‖_AK_GP^{−1/2}(1−q)⁻¹·κ_band·Γ_t = **8.1e-3·κ_band·Γ_t** (`Aw_Bw.py crude`, q = 0.344).
- Z_tc ≤ 0.2 therefore needs κ_band·Γ_t ≲ 25.
- If κ_band is O(10³) (plausible, R3), the crude bound fails, and the sharp dual 𝔄_w of §4.1 is needed. That calculation integrates the adjoint kernel against the envelope, with no L²/sup norm loss.
- At K_GP = 100 (the E-ii-like band), the Z_ct coefficient rises to 1.55 per unit 𝔅_w (`consts 100`).

---

## 4. Procedure (once the rdeal orbit exists) and `scripts/Aw_Bw.py`

### 4.1 𝔄_w (dual computation; reuses certinv's transposed solves)
For each k ∈ 𝒦 (by conjugation symmetry, K_x̄ harmonics; Fix(S) halves again):
1. **Block.** Assemble the band block M_k = (QL_kJ) restricted to harmonic k, with its enclosure radius Lrad_k (38 RC-28: exact block including the unscaled interface rows). If the adopted A_c couples k (DEF coarse correction), carry the coarse term separately as a rank-m correction Z_k(…)Z_kᵀ and add its column sums (§1.3).
2. **Rows of A_c = rows of M_k⁻¹.** certinv already computes y_i = M_k⁻ᵀe_i (38 §1). For nodal SE unknowns, row i of M_k⁻¹ is the response at node i. For every output functional ℓ_x (a slot value at node x: u, ω, ∇ω through the differentiation matrices), form z_x = D_slotᵀ-weighted rows.
3. **Adjoint kernel.** The core rows of a flux datum are q_i(F) = ∫F^⊥·(−Δv_i)dx. So ℓ_x(A_cF^⊥) = ∫κ_x·F^⊥, with κ_x := Σ_i z_{x,i}(−Δv_i). Evaluate κ_x on a wall quadrature y ∈ [0, y_max] (y_max = 40/b), per physical angular mode n (Fourier in θ; mind the φ-map, 30 §5.3).
4. **Sup over the class.** sup over |F̂_{k,n}(y)| ≤ y^pe^{−by} of |ℓ_x| is ∫|κ̂_{x,n}(y)|y^pe^{−by}(1+y)dy. Then 𝔄_{w,k}^S = max_x max_n Σ_p(μ_1/μ_p)(that integral)·(slot weight at x). Add a tail bound for |n| > N_c (monotone kernel tails, 39 §3).
5. **Between nodes.** Multiply by the Lebesgue constants (Chebyshev per element ≤ (2/π)ln(N_e+1) + 1; Fourier ≤ (4/π²)ln Np + 3).
6. **Rigour.**
   - M_k⁻ᵀ is applied in float; certinv's δ_k gives |z − z̃| ≤ ‖z̃‖δ_k/(1 − δ_k) in the w-norm, so inflate by 1/(1 − δ_k).
   - Integrals: Gauss–Legendre with a derivative-bound remainder, or arb on the final 1-D sums.
   - The T part: 𝔄_w^T ≤ θ_T(1 + λ_tc)μ_1/(ν(1 − q₂)). λ_tc comes from the same band solves: L_tc is a band of top core × bottom tail modes (47 §5.1).
7. **Cost.** It is the certinv cost of the band harmonics only (K_x̄ ≈ 25 blocks), not all K_GP. Run it **in the same pass** as their certinv, with no extra factorisation.

### 4.2 𝔅_w (wall-trace equivalence constant)
For each k′ ∈ 𝒦:
- The functional 𝔗(x) := |k′|^{1/2}Σ_{n′}|ω̂(1)_{n′}| is a seminorm on J_{k′}.
- 𝔅_w^J = sup{𝔗(x) : ‖x‖_{X_S} ≤ 1} is a norm-equivalence constant. **It is not exactly computable**: the sup of an ℓ¹-type norm over an ℓ^∞-type ball is an LP over the whole unit ball.
- Rigorous upper bound by duality: 𝔗(x) = max_{|ε_{n′}|=1}Re Σ ε_{n′}ω̂_{n′}(1). Each fixed ε gives a linear functional, whose X_S-dual norm is bounded by the **Y-side** representation. For x = A_c y with ‖y‖ ≤ 1 (the only x that occur in Z_ct after the NK step), 𝔗(A_cy) is linear per ε, and the sup over y is a row-norm of the matrix (wall-trace Fourier rows) × M_k⁻¹, computed exactly like §4.1 with ℓ_x replaced by the wall-trace Fourier functional. The ε-max is handled by bounding Σ_{n′}|row_{n′}·y| ≤ Σ_{n′}‖row_{n′}‖·‖y‖.
- This gives **𝔅_w^{(Y)} := sup_{‖y‖≤1}𝔗(A_cy)**. It is the right number when Z_ct is written as ‖A_tB_wA_c‖ (the Z₀ = ‖I − ADF‖ entry composed with A through DF·A_c ≈ I on the core span). The composition must be justified in the Z₀ bookkeeping; see §6 R5.
- The T part is OPEN until level 3 (§3.3).

### 4.3 Script
`scripts/Aw_Bw.py` modes:
- `consts [K_GP] [K_xbar] [Ω]`: band, s, b, μ_p, the Z_ct coefficient, and the crude 𝔅_w^J. **Runs now.**
- `crude --kappa-band X --lam-tc Y --thetaT --q2 --tau --Me`: the crude 𝔄_w, 𝔅_w, Z_tc/Z_ct coefficients. **Runs now.**
- `band ORBIT.npy spec-args`: builds the band blocks (hook: `band_blocks`).
- `aw ORBIT.npy … --cols a:b --workers P`: §4.1. The hooks are `test_functions_on_wall`, `slot_rows` and `certinv_rows`. Output is part-JSON, combined like certinv.
- `bw ORBIT.npy …`: §4.2.

The hooks raise NotImplementedError, with the exact contract in their docstrings.

**Pod command** (after the rdeal orbit exists and certinv has run on the band):
```
cd /workspace/fp && python3 -u scripts/Aw_Bw.py aw /workspace/rdeal/orbit_rdeal_SE.npy --K-GP 287 --K-xbar 25 --workers 16 --out aw_part.json
```
Memory: that of one band certinv job (≤ 65 GB cap).

---

## 5. Current best estimate

### 5.1 The known blocks (Ω = 0.42, θ* = 0.0893; INDICATIVE unless stated)

| slot group | block | value | status |
|---|---|---|---|
| exterior flux (A8) | C_flux | **3.88e3** | formula PROVED, Lemma C 24× loose |
| exterior k = 0 (A9) | whole-plane convolution | 2.49e3 | PROVED / C-R (EXT-BDRY missing) |
| exterior Ω-class (A8) | sup μ̄ | 2.27e3 | C-R |
| interface (A11) | C_P chain | ≈2.6e3 | INDICATIVE |
| wall d½, m slot (A6, E-i) | 39 | 2.14e3 (k ≤ 3000) | INDICATIVE |
| time-tail e-block (A5, E-i) | 43 | 1.56e3 | INDICATIVE |
| collar (A7) | 41 | ≤ 2.28e3 at k = 100, folded into the e-block | INDICATIVE |
| b row, interior (A5) | 24 | B_int = 1.12e3 | INDICATIVE |
| b row, wall (A6, E-i) | 39 | 1.81e4 (G) / **7.6e4 (m)** | INDICATIVE |
| core, border, low-k, far/DtN (A0–A2, A10) | — | unknown | OPEN |
| tail (A3), gluing (A4) | — | 46.4(1+λ_tc)θ_T/θ_Y, tunable | OPEN |

### 5.2 Assembly (σ_b algebra of §1.4)

| variant | E (max non-b block) | B (b row) | σ* | L₀E² + L₁BE | target 1/(2·…) | binding |
|---|---|---|---|---|---|---|
| E-i, m slot binding (39 RC-28) | 3.88e3 (A8) | 1.12e3 + 7.6e4 | 0.050 | 9.05e10 | **5.5e-12** | ‖A‖: A8; product: A6 b-row m slot |
| E-i, G slot only (NOT a bound, 39 RC-28 #2) | 3.88e3 | 1.12e3 + 1.81e4 | 0.20 | 2.6e10 | 1.9e-11 | — |
| E-ii, core b unknown (upper limit) | 3.88e3 | B_core (OPEN) | — | ≥ 4.5e9 | **≤ 1.1e-10** | A8 |
| 43 as stated (omits A8) | 1.56e3 | 1.12e3 | 1.39 | 1.23e9 | 4.1e-10 | **invalid** |
| 39 as stated (E = 4.68e3, old e-block) | 4.68e3 | 7.71e4 | 0.061 | 1.1e11 | 4.5e-12 | superseded by 43's e-block |

- The L₀/L₁ are 27's sup-route values. Under E, Lip gains 47 §4.1's four T-rows (with c_E OPEN, O(5–30), RC-28 C3). They are θ-scalable and do not move the target at leading order if θ_T ≲ 10³/C_∇ (47 §4.1; INDICATIVE).
- **Best current statement:** ‖A‖_known = 3.88e3 (binding A8). E-i target 5.5e-12, E-ii ≤ 1.1e-10. **Working target stays 1e-12.** Margin under E-i is ×5.5, on INDICATIVE inputs and with A0–A2 unknown.

### 5.3 Levers, in order of value per effort
1. **Lemma C (A8).** A sharper far-field lemma toward the float ≈ 11 (from 266.5) would bring C_flux to ≈ 4.1e2. The next binding block is then A11/A9 at ≈ 2.5e3. x̄-free.
2. **The m-slot Piola shell (A6).** E^m_α = 19.5 is crude; the outer part alone is ≈ 2.1e4–2.4e4 (39 #11). Worth ×3 on B, i.e. about ×3 on the E-i target.
3. **E-ii** (GP-E) removes A5/A6 from D. It is still INDICATIVE (C9).
4. **Use the blockwise Z₂ (§1.4).** The b-row block multiplies only the Lip of the rows it reads. The scalar L₁BE overcounts by up to the ratio Lip/Lip_{b-input rows}. This is not quantified here: it needs 27's per-row Lip table.

---

## 6. Adversarial self-referee

- **R1. Is Lemma M really an equality, and is "max" correct rather than "sum"?** Yes, for X = max and Y = sum (15 §3 convention; 15 §4.2 records the other choice as not adopted). The trap is to quote per-slot constants of *un*composed pieces. §1.2 requires composed blocks, including the gluing chain C8. This is also why A2 must not be bounded by the DEF polynomial.
- **R2. The 43 inconsistency (§0 #5).** I checked it by reproducing 43's 4.06e-10 with E = 1.56e3, and 5.5e-12 / 8.7e-11 with E = 3.88e3. Could A8 legitimately be absent from the product? Only if the exterior N(u_k) slot and the D slots had separate σ scalings. They do not: 24 §3 uses a single σ_b. So yes, it is an omission. **Proposed ledger note**, not applied.
- **R3. Is κ_Q (A1) finite and of reasonable size?** It is finite: J is finite-dimensional. But its b-slot component (sup ϖ²W|∇ω| from L² data) carries inverse-inequality growth, roughly Λ_P²·(1/ν)·κ_R ~ 35²·32·142 ≈ 5e6 at the far end (crude, INDICATIVE). With θ_Y and σ_b free this is a scaling question, but Y₀ = θ_Y‖F_D(x̄)‖ then demands a tiny L² residual. **This is the largest unquantified risk of the energy route and is not visible in 47.** It is flagged as A1's note. The blockwise Y₀ of §1.4 is the right tool: the product κ_Q·‖F_D(x̄)‖_{L²} is what matters.
- **R4. The band lemma assumes x̄ is exactly a trigonometric polynomial.** It is, by construction (K harmonics stored). But the proof's X-ball contains non-polynomial x. Z₀ is about DF(x̄), and DF(x̄) contains only x̄'s harmonics, so the lemma holds. Z₂ (DF(x) − DF(x̄)) is not band-limited. It does not involve 𝔄_w or 𝔅_w, and is covered by Lip. ✓
- **R5. 𝔅_w^{(Y)} vs 𝔅_w.** 30 defines 𝔅_w over the X unit ball. The Y-side variant is smaller and computable, but using it requires writing Z_ct through A_c, i.e. bounding A_tB_w restricted to Range(A_c). That is legitimate for ‖(I − ADF)‖ only if the core component of a general x is first replaced by A_cDF x_c (= x_c − E_cx_c), which adds Z_ct·‖E_c‖. Stated, not proved here. **Label: OPEN.**
- **R6. Crude 𝔄_w: are the μ_p integrals the right L² bound?** ‖F_k‖²_{L²(r dr dθ)} = 2πΣ_n∫|F̂_n|²r dr, and r = 1 + y, so ∫y^{2p}e^{−2by}(1+y)dy. Then Cauchy–Schwarz gives ‖F_k‖ ≤ Σ_n(…)^{1/2}, the ℓ² ≤ ℓ¹ step. ✓ The class envelope is W5 (|g| ≤ e^{−b′y}) with b′ ≥ b for |k′| ≥ K_GP. ✓ The data are in Y_T (velocity form), so the core sees them only through Q (weak rows). **This needs the weak-row implementation** (ledger IFACE-ROWS); with strong collocation rows, 𝔄_w is unbounded on this class.
- **R7. Are the values in §5 comparable?** No. They mix Ω = 0.45 (B_int) with 0.42, and θ* = 0.0893 with 43's 0.087 (+2% on the wall Hölder entries). Under E the e-slot may stop at K_max, which lowers θ and *raises* the wall entries by 0.089/θ (43 #9). All §5 numbers are INDICATIVE, and the table says so.
- **R8. "Binding block".** It is binding among *known* blocks. A0 (σ_min 1.84e-7) alone could exceed everything by 10³. The ledger's B3 must be re-measured on the rdeal orbit before any ‖A‖ figure is quoted as a bound.
- **R9. 𝔅_w^T at level 2.** The log divergence is the same mechanism as 47 §3's b-row gap (∇K ∉ L²), now on the trace side. It confirms that E-i requires level 3. That is consistent with 47 §6, not new.
- **R10. Scope.** Nothing here is C-R except what the cited documents already certified (A8 μ̄, A9). The script's `consts`/`crude` outputs are float.

## 7. Proposed ledger lines (for 02; NOT applied)
- **N5.1 (‖A‖):** the assembly rule is 63 §1 (Lemma M; blockwise Y₀/Z₂). Blocks A0–A13 are in 63 §2. Known max is 3.88e3 (A8, exterior flux). Targets: E-i 5.5e-12, E-ii ≤ 1.1e-10. INDICATIVE.
- **Correction to v12 row 43:** "non-wall ‖A‖ ~1.56e3, target 4.1e-10" → **"≥ 3.88e3 (A8), ≤ 8.7e-11"**.
- **New OPEN:** A1's b-slot inverse-inequality size (63 R3); 𝔅_w on the rdeal core (deciding for E-i; needs ≲ 0.45 at ‖τ‖_A = 11.2); weak core rows (R6); the 𝔅_w^{(Y)} justification (R5).
- **List P:** `Aw_Bw.py aw/bw` on the band harmonics, in the same pass as their certinv.
